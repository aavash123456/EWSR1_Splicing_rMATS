#!/usr/bin/env python3
"""Optional matched, strand-aware SE k-mer screen; actual reference FASTA required.
Run separately for each group and direction. Not a causal motif test.
"""
import argparse,itertools
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
from scipy.stats import binomtest
from pyfaidx import Fasta
from analyze import bh
p=argparse.ArgumentParser()
p.add_argument('--events',required=True,help='harmonized_all_events.tsv')
p.add_argument('--group',required=True,choices=['non_ewing','ewing'])
p.add_argument('--direction',required=True,choices=['inclusion','exclusion'])
p.add_argument('--fasta',required=True,help='Indexed, exact matching reference FASTA')
p.add_argument('--out',required=True);p.add_argument('--min-models',type=int,default=2)
p.add_argument('--flank',type=int,default=100);p.add_argument('--k',type=int,default=6)
a=p.parse_args()
if not 4<=a.k<=8:raise ValueError('Use k between 4 and 8')
out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
df=pd.read_csv(a.events,sep='\t',low_memory=False,dtype={'chr':str,'coords':str})
df=df[(df['group']==a.group)&(df.event_type=='SE')&df.tested]
g=df.groupby('event_key').agg(gene_id=('gene_id','first'),chr=('chr','first'),strand=('strand','first'),coords=('coords','first'),n_tested=('perturb_id','nunique'),positive=('positive','sum'),negative=('negative','sum'),small=('small','sum'),psi=('psi_ctrl','median')).reset_index()
g=g[g.n_tested>=a.min_models]
pos='positive' if a.direction=='inclusion' else 'negative'
opp='negative' if pos=='positive' else 'positive'
fg=g[(g[pos]>=a.min_models)&g[opp].eq(0)].sort_values([pos,'event_key'],ascending=[False,True]).drop_duplicates('gene_id')
bg=g[(g.small==g.n_tested)&g.positive.eq(0)&g.negative.eq(0)].sort_values('event_key')
bg=bg[~bg.gene_id.isin(fg.gene_id)].drop_duplicates('gene_id')
fa=Fasta(a.fasta,as_raw=True,sequence_always_upper=True)
trans=str.maketrans('ACGTN','TGCAN')
def regions(r):
    s,e,us,ue,ds,de=map(int,r.coords.split(':'))
    # rMATS exon start 0-based and end exclusive; adjacent intronic windows
    c=str(r.chr); c=c if c in fa else 'chr'+c
    if c not in fa:return None
    if not (0<=us<=ue<=s<e<=ds<=de<=len(fa[c])):return None
    windows=[(max(ue,s-a.flank),s),(s,e),(e,min(ds,e+a.flank))]
    seq=[str(fa[c][l:h]) for l,h in windows]
    if r.strand=='-':seq=[z.translate(trans)[::-1] for z in seq[::-1]]
    if any(len(z)<a.k or set(z)-set('ACGT') for z in seq):return None
    return seq
def gc(s):return (s.count('G')+s.count('C'))/len(s)
def info(tab):
    records=[]
    for r in tab.itertuples(index=False):
        z=regions(r)
        if z is not None:
            records.append({'event_key':r.event_key,'gene_id':r.gene_id,'psi':r.psi,'n_tested':r.n_tested,'seq':z,'length':len(z[1]),'gc':gc(z[1])})
    return records
F=info(fg);B=info(bg)
# match exon length within 20%, GC within 5 percentage points, control PSI within .1,
# same number of tested models; one foreground/background per gene. Deterministic
# nearest match without replacement. Only SE; report unmatched.
used=set();pairs=[]
for f in F:
    cand=[b for b in B if b['gene_id'] not in used and b['n_tested']==f['n_tested'] and abs(np.log(b['length']/f['length']))<=np.log(1.2) and abs(b['gc']-f['gc'])<=.05 and abs(b['psi']-f['psi'])<=.10 and all(abs(np.log(len(x)/len(y)))<=np.log(1.2) and abs(gc(x)-gc(y))<=.05 for x,y in zip(f['seq'],b['seq']))]
    if not cand:continue
    b=min(cand,key=lambda z:abs(np.log(z['length']/f['length']))+abs(z['gc']-f['gc'])+abs(z['psi']-f['psi']))
    used.add(b['gene_id']);pairs.append((f,b))
pd.DataFrame([{'foreground':f['event_key'],'background':b['event_key'],'fg_psi':f['psi'],'bg_psi':b['psi'],'fg_gc':f['gc'],'bg_gc':b['gc'],'fg_exon_length':f['length'],'bg_exon_length':b['length']} for f,b in pairs]).to_csv(out/'matched_pairs.tsv',sep='\t',index=False)
(out/'matching_summary.txt').write_text(f'Eligible foreground events: {len(fg)}\nUsable foreground sequences: {len(F)}\nMatched pairs: {len(pairs)}\n')
if not pairs:raise SystemExit('No matched pairs; inspect matching_summary.txt.')
def kmers(s):return {s[i:i+a.k] for i in range(len(s)-a.k+1)}
rows=[]
for j,region in enumerate(['upstream_intron','cassette_exon','downstream_intron']):
    c1=Counter();c2=Counter()
    with (out/f'{region}_foreground.fa').open('w') as ff,(out/f'{region}_background.fa').open('w') as bf:
        for i,(f,b) in enumerate(pairs):
            x,y=f['seq'][j],b['seq'][j]
            ff.write(f'>pair{i}_fg\n{x}\n');bf.write(f'>pair{i}_bg\n{y}\n')
            X,Y=kmers(x),kmers(y);c1.update(X-Y);c2.update(Y-X)
    for chars in itertools.product('ACGT',repeat=a.k):
        k=''.join(chars);u,v=c1[k],c2[k]
        if u+v:rows.append((region,k,u,v,binomtest(u,u+v,p=.5,alternative='greater').pvalue))
r=pd.DataFrame(rows,columns=['region','kmer','foreground_only_pairs','background_only_pairs','pvalue'])
r['fdr']=bh(r.pvalue);r.sort_values('fdr').to_csv(out/'matched_kmers.tsv',sep='\t',index=False)
