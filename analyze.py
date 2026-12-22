#!/usr/bin/env python3
"""Cross-dataset event analysis for PerturbAtlas and standard rMATS exports.
Bulk archive schema is not yet verified against actual downloads. Fail explicitly
on missing columns or datasets; don't substitute zeros for missing events.
"""
import argparse, itertools, json, re, sys, hashlib, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, fisher_exact
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import squareform
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
TYPES=['SE','RI','MXE','A3SS','A5SS']
GROUPS=['non_ewing','ewing']
COORDS={
 'SE': [('exonStart_0base','exonStart','riExonStart_0base'),('exonEnd','riExonEnd'),('upstreamES',),('upstreamEE',),('downstreamES',),('downstreamEE',)],
 'RI': [('riExonStart_0base','exonStart_0base','exonStart'),('riExonEnd','exonEnd'),('upstreamES',),('upstreamEE',),('downstreamES',),('downstreamEE',)],
 'MXE': [('1stExonStart_0base','firstExonStart'),('1stExonEnd','firstExonEnd'),('2ndExonStart_0base','secondExonStart'),('2ndExonEnd','secondExonEnd'),('upstreamES',),('upstreamEE',),('downstreamES',),('downstreamEE',)],
 'A3SS': [('longExonStart_0base','longExonStart'),('longExonEnd',),('shortES','shortExonStart'),('shortEE','shortExonEnd'),('flankingES','flankingExonStart'),('flankingEE','flankingExonEnd')],
}
COORDS['A5SS']=COORDS['A3SS']
def norm(x): return re.sub(r'[^a-z0-9]','',str(x).lower())
def resolve(df,*names,required=True):
    key={norm(c):c for c in df.columns}
    for n in names:
        if norm(n) in key: return key[norm(n)]
    if required: raise ValueError(f'Missing column {names}; available: {list(df.columns)}')
    return None
def series(df,*names,required=True):
    c=resolve(df,*names,required=required)
    return df[c] if c else pd.Series('',index=df.index)
def ens(x): return x.astype(str).str.strip().str.strip('"').str.split('.').str[0]
def nvec(x):
    v=pd.to_numeric(pd.Series(str(x).strip('[]').split(',')),errors='coerce').dropna()
    return (len(v),float(v.mean())) if len(v) else (0,np.nan)
def bh(p):
    p=np.asarray(p,dtype=float)
    if not len(p): return p
    i=np.argsort(p); q=np.empty(len(p)); q[i]=np.minimum.accumulate((p[i]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1].clip(0,1); return q
def gene_positions(gtf):
    if not gtf: return {}
    out={}
    import gzip
    op=gzip.open if str(gtf).endswith('.gz') else open
    with op(gtf,'rt') as f:
        for line in f:
            if line.startswith('#'): continue
            a=line.rstrip('\n').split('\t')
            if len(a)!=9 or a[2]!='gene': continue
            m=re.search(r'gene_id "([^"]+)"',a[8])
            if not m: continue
            k=m.group(1).split('.')[0]
            val=(a[0].removeprefix('chr'),a[6])
            if k in out and out[k]!=val: out[k]=None
            else: out[k]=val
    return out
def open_reader(path):
    with path.open('rb') as f: signature=f.read(6)
    compr='xz' if signature.startswith(b'\xfd7zXZ') else 'gzip' if signature[:2]==b'\x1f\x8b' else None
    if signature.startswith(b'PK') or signature.startswith(b'BZh'):
        raise ValueError(f'Extract archive first: {path}')
    import lzma,gzip
    op=lzma.open if compr=='xz' else gzip.open if compr=='gzip' else open
    with op(path,'rt',encoding='utf-8-sig') as f: h=f.readline()
    if h.lstrip().startswith(('<','{','[')): raise ValueError(f'Non-table response: {path}')
    sep='\t' if h.count('\t')>h.count(',') else ','
    return pd.read_csv(path,sep=sep,compression=compr,dtype=str,chunksize=100_000,keep_default_na=False)
def get_type(df,path):
    c=resolve(df,'as_type','event_type','AS_Type',required=False)
    if c: return df[c].str.upper().str.strip()
    m=re.search(r'(?:^|[_.-])(SE|RI|MXE|A3SS|A5SS)(?:[_.-]|$)',path.name,re.I)
    if m: return pd.Series(m.group(1).upper(),index=df.index)
    raise ValueError('Missing event type column and cannot infer from filename')
def get_id(df,path):
    c=resolve(df,'perturb_id','PerturbID',required=False)
    if c: return df[c]
    m=re.search(r'Perturb_\d+',str(path))
    if m:return pd.Series(m.group(),index=df.index)
    raise ValueError('Missing perturb ID and cannot infer from path')
def normalize(d,t,positions):
    out=pd.DataFrame(index=d.index)
    out['perturb_id']=d['_pid'];out['event_type']=t
    out['gene_id']=ens(series(d,'GeneID','gene_id','ensembl_gene_id','gene'))
    out['gene_symbol']=series(d,'geneSymbol','gene_symbol',required=False)
    chrom=series(d,'chr','chromosome','chrom',required=False).str.removeprefix('chr')
    strand=series(d,'strand',required=False)
    if positions:
        mapped=out.gene_id.map(positions)
        chrom=chrom.where(chrom.ne(''),mapped.map(lambda v:v[0] if isinstance(v,tuple) else ''))
        strand=strand.where(strand.ne(''),mapped.map(lambda v:v[1] if isinstance(v,tuple) else ''))
    if chrom.eq('').any() or (~strand.isin(['+','-'])).any():
        raise ValueError('Missing chr/strand; supply exact matching reference --gtf to map unique Ensembl gene IDs.')
    out['chr']=chrom;out['strand']=strand
    coords=[]
    for aliases in COORDS[t]:
        v=pd.to_numeric(series(d,*aliases),errors='coerce')
        if v.isna().any() or (v<0).any() or (v%1!=0).any(): raise ValueError(f'Invalid coordinates for {t}: {aliases}')
        coords.append(v.astype('int64').astype(str))
    out['coords']=pd.concat(coords,axis=1).agg(':'.join,axis=1)
    out['event_key']=out[['event_type','gene_id','chr','strand','coords']].agg('|'.join,axis=1)
    out['pvalue']=pd.to_numeric(series(d,'PValue','p_value'),errors='coerce')
    out['fdr']=pd.to_numeric(series(d,'FDR','padj'),errors='coerce')
    a=series(d,'IncLevel1','inc_level_1'); b=series(d,'IncLevel2','inc_level_2')
    # rMATS columns must be KD then CTRL. Confirm their source order against the manifest.
    va={k:nvec(k) for k in a.unique()};vb={k:nvec(k) for k in b.unique()}
    out['n_kd']=a.map(lambda x:va[x][0]);out['n_ctrl']=b.map(lambda x:vb[x][0])
    out['psi_kd']=a.map(lambda x:va[x][1]);out['psi_ctrl']=b.map(lambda x:vb[x][1])
    out['dpsi']=pd.to_numeric(series(d,'IncLevelDifference','inc_level_difference','delta_psi'),errors='coerce')
    recomputed=out.psi_kd-out.psi_ctrl
    mismatch=(out.dpsi-recomputed).abs()>0.016 # allow rMATS rounded replicate PSI values
    if mismatch.any(): raise ValueError(f'{mismatch.sum()} inconsistent delta PSI values. Verify condition order/units.')
    out['tested']=(out.n_kd>=2)&(out.n_ctrl>=2)&out.dpsi.between(-1,1)&out.fdr.between(0,1)&out.pvalue.between(0,1)&out.psi_kd.between(0,1)&out.psi_ctrl.between(0,1)
    return out
def write(df,path,index=False):
    path.parent.mkdir(parents=True,exist_ok=True)
    df.to_csv(path,sep='\t',index=index)
def plot_heat(m,output,name):
    if m.empty: return
    fig,ax=plt.subplots(figsize=(max(5,len(m)*1.15),max(4,len(m)*.9)))
    im=ax.imshow(m,vmin=-1,vmax=1,cmap='coolwarm')
    ax.set_xticks(range(len(m.columns)),m.columns,rotation=45,ha='right')
    ax.set_yticks(range(len(m.index)),m.index)
    for i,j in itertools.product(range(len(m)),range(len(m.columns))):
        v=m.iloc[i,j]
        if np.isfinite(v): ax.text(j,i,f'{v:.2f}',ha='center',va='center',fontsize=8)
    fig.colorbar(im,ax=ax,label='Spearman correlation')
    ax.set_title(name);fig.tight_layout();fig.savefig(output,dpi=180);plt.close(fig)
def upset(sig,ids,output):
    if sig.empty: return
    a=pd.crosstab(sig.event_key,sig.perturb_id).reindex(columns=ids,fill_value=0).gt(0)
    patterns=a.value_counts().reset_index(name='n_events').sort_values('n_events',ascending=False)
    write(patterns,output/'event_intersection_patterns.tsv')
    top=patterns.head(20)
    fig,(ax,ax2)=plt.subplots(2,1,figsize=(max(7,len(top)*.55),5+len(ids)*.35),gridspec_kw={'height_ratios':[2,1]},sharex=True)
    x=np.arange(len(top));ax.bar(x,top.n_events,color='#36618c');ax.set_ylabel('Significant event count')
    for i,k in enumerate(ids):
        vals=top[k].astype(bool).to_numpy();ax2.scatter(x,np.full(len(x),i),color='#d9d9d9',s=24);ax2.scatter(x[vals],np.full(vals.sum(),i),color='#222222',s=30)
    ax2.set_yticks(range(len(ids)),ids);ax2.set_xticks(x,[]);ax2.invert_yaxis()
    fig.suptitle('Exact significant-event intersections (top 20; no missing-as-zero inference)');fig.tight_layout();fig.savefig(output/'upset.png',dpi=180);plt.close(fig)
def group_summary(tested,manifest,group,output,mode):
    ids=manifest.loc[manifest.group.eq(group),'perturb_id'].tolist()
    d=tested[tested.perturb_id.isin(ids)].copy(); output.mkdir(parents=True,exist_ok=True)
    if d.empty: raise ValueError(f'No tested events: {group}')
    g=d.groupby('event_key',sort=False)
    res=g.agg(gene_id=('gene_id','first'),gene_symbol=('gene_symbol','first'),event_type=('event_type','first'),n_tested=('perturb_id','nunique'),median_dpsi=('dpsi','median'),min_dpsi=('dpsi','min'),max_dpsi=('dpsi','max'),n_positive=('positive','sum'),n_negative=('negative','sum'),n_small=('small','sum')).reset_index()
    res['n_models_total']=len(ids)
    res['n_significant']=res.n_positive+res.n_negative
    res['category']=np.select([(res.n_positive>=2)&res.n_negative.eq(0),(res.n_negative>=2)&res.n_positive.eq(0),(res.n_positive>0)&(res.n_negative>0),(res.n_significant.eq(1))],['recurrent_inclusion','recurrent_exclusion','discordant','single_model'],default='none')
    # Count significant *studies*, not just contrasts, in the same direction.
    for sign in ('positive','negative'):
        s=d[d[sign]].groupby('event_key').study.nunique()
        res[f'n_studies_{sign}']=res.event_key.map(s).fillna(0).astype(int)
    res['independent_study_support']=((res.category=='recurrent_inclusion')&(res.n_studies_positive>=2))|((res.category=='recurrent_exclusion')&(res.n_studies_negative>=2))
    write(res,output/'event_summary.tsv')
    write(res[res.n_significant>0].sort_values(['n_significant','median_dpsi'],ascending=[False,False]),output/'significant_event_summary.tsv')
    sig=d[d.significant];write(sig,output/'significant_events_long.tsv')
    write(sig.groupby('gene_id').agg(n_events=('event_key','nunique'),n_models=('perturb_id','nunique')).reset_index(),output/'significant_gene_summary.tsv')
    upset(sig,ids,output)
    matrix=d.pivot(index='event_key',columns='perturb_id',values='dpsi').reindex(columns=ids)
    write(matrix,output/'dpsi_matrix.tsv',index=True)
    cor=matrix.corr(method='spearman',min_periods=30)
    n=matrix.notna().astype(int).T@matrix.notna().astype(int)
    write(cor,output/'spearman.tsv',index=True);write(n,output/'pairwise_common_tested.tsv',index=True)
    if len(cor)>=2 and np.isfinite(cor).all().all():
        distance=(1-cor).clip(0,2);np.fill_diagonal(distance.values,0)
        order=leaves_list(linkage(squareform(distance.values,checks=False),method='average'))
        plot_heat(cor.iloc[order,order],output/'correlation_heatmap.png',f'{group}: common tested events')
    else: plot_heat(cor,output/'correlation_heatmap.png',f'{group}: common tested events')
    return res
def enrich(sets,universe,gmt,clip,out):
    out.mkdir(parents=True,exist_ok=True)
    def stats(targets,background,reference):
        targets=targets&background;reference=reference&background
        a=len(targets&reference);b=len(targets-reference);c=len(reference-targets);d=len(background-(targets|reference))
        odds,p=fisher_exact([[a,b],[c,d]],alternative='greater')
        return a,b,c,d,odds,p
    if gmt:
        terms=[]
        for line in Path(gmt).read_text().splitlines():
            r=line.split('\t')
            if len(r)>2: terms.append((r[0],set(re.sub(r'\.\d+$','',x) for x in r[2:])))
        rows=[]
        for label,target in sets.items():
            bg=universe[label]
            for term,ref in terms:
                if 5<=len(ref&bg)<=500 and len(target&bg):
                    rows.append((label,term,*stats(target,bg,ref)))
        r=pd.DataFrame(rows,columns=['set','term','overlap','target_not_ref','ref_not_target','neither','odds_ratio','pvalue'])
        if len(r): r['fdr']=r.groupby('set').pvalue.transform(bh)
        write(r,out/'GO_ORA.tsv')
    if clip:
        # one Ensembl gene ID per line, no header, already mapped from target transcripts
        ref=set(re.sub(r'\.\d+$','',s.strip()) for s in Path(clip).read_text().splitlines() if s.strip())
        rows=[(label,*stats(target,universe[label],ref)) for label,target in sets.items() if target]
        r=pd.DataFrame(rows,columns=['set','overlap','target_not_ref','ref_not_target','neither','odds_ratio','pvalue'])
        if len(r):r['fdr']=bh(r.pvalue)
        write(r,out/'CLIP_gene_overlap.tsv')
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--manifest',default='datasets.tsv')
    p.add_argument('--inputs',required=True,help='Directory containing three human bulk CSV.xz or extracted study tables')
    p.add_argument('--out',required=True)
    p.add_argument('--include-provisional',action='store_true',help='Sensitivity only: include TC32 and unverified primary EwS')
    p.add_argument('--gtf',help='Exact matching genome annotation. Required if tables omit chromosome/strand')
    p.add_argument('--fdr',type=float,default=.05);p.add_argument('--min-dpsi',type=float,default=.10)
    p.add_argument('--go-gmt',help='GO GMT using Ensembl gene IDs, not gene symbols')
    p.add_argument('--clip-genes',help='EWSR1 CLIP target Ensembl gene IDs, one per line')
    p.add_argument('--groups',default=','.join(GROUPS),help='Comma-separated cohorts to analyze. One cohort disables the cross-cohort comparison.')
    p.add_argument('--models',help='Comma-separated perturb_ids restricting the run to a subset of the manifest')
    a=p.parse_args()
    manifest=pd.read_csv(a.manifest,sep='\t',dtype=str).fillna('')
    groups=[g.strip() for g in a.groups.split(',') if g.strip()]
    unknown=[g for g in groups if g not in GROUPS]
    if not groups or unknown:raise ValueError(f'--groups must name cohorts from {GROUPS}; got {a.groups!r}')
    if len(set(groups))!=len(groups):raise ValueError('--groups lists a cohort twice')
    m=manifest[manifest.group.isin(groups)&(manifest.primary.eq('yes')|a.include_provisional)].copy()
    if m.perturb_id.duplicated().any(): raise ValueError('Manifest has duplicate IDs')
    if a.models:
        want=[x.strip() for x in a.models.split(',') if x.strip()]
        if len(set(want))!=len(want):raise ValueError('--models lists a perturb_id twice')
        absent=sorted(set(want)-set(m.perturb_id))
        if absent:raise ValueError(f'--models not found among selected manifest rows: {absent}')
        m=m[m.perturb_id.isin(want)].copy()
    if not all(g in m.group.values for g in groups):raise ValueError(f'Each requested cohort needs at least one dataset after filtering: {groups}')
    # The cross-cohort comparison is defined only for exactly the two cohorts.
    # With one cohort the run is a standalone within-cohort analysis and writes no comparison/.
    compare=len(groups)==2
    out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()):raise ValueError('Choose a new empty output folder; avoid appending to a previous run.')
    write(m,out/'manifest_used.tsv')
    (out/'run_configuration.json').write_text(json.dumps(vars(a),indent=2))
    positions=gene_positions(a.gtf)
    files=[x for x in Path(a.inputs).rglob('*') if x.is_file() and x.suffix.lower() in ['.xz','.gz','.csv','.tsv','.txt','.download'] and not x.name.startswith('.')]
    if not files:raise ValueError('No input tables found')
    found=[];source=[]
    for path in sorted(files):
        n=0
        print('Reading',path,flush=True)
        for c in open_reader(path):
            c['_pid']=get_id(c,path)
            d=c[c._pid.isin(m.perturb_id)].copy()
            if d.empty: continue
            d['_etype']=get_type(d,path)
            for t in d._etype.unique():
                if t not in TYPES:raise ValueError(f'Unexpected event type {t}')
                sub=d[d._etype.eq(t)]
                # Keep the whole input rows for audit; only selected perturbations.
                raw=out/'raw_selected'/f'{len(source):03d}_{t}.tsv'
                raw.parent.mkdir(parents=True,exist_ok=True)
                sub.to_csv(raw,sep='\t',mode='a',header=not raw.exists(),index=False)
                found.append(normalize(sub,t,positions));n+=len(sub)
        source.append({'file':str(path),'selected_rows':n,'size_bytes':path.stat().st_size})
    write(pd.DataFrame(source),out/'input_sources.tsv')
    if not found:raise ValueError('No selected rows found')
    d=pd.concat(found,ignore_index=True)
    # Reject ambiguous duplicate rows rather than choosing favorable p-values.
    fields=['perturb_id','event_key','dpsi','fdr','pvalue','n_kd','n_ctrl','psi_kd','psi_ctrl']
    d=d.drop_duplicates(subset=fields)
    duplicates=d.duplicated(['perturb_id','event_key'],keep=False)
    if duplicates.any():
        write(d[duplicates],out/'ambiguous_duplicates.tsv');raise ValueError('Conflicting event duplicates. Do not mix JC/JCEC or multiple export versions.')
    observed=set(zip(d.perturb_id,d.event_type));expected=set(itertools.product(m.perturb_id,TYPES))
    missing=expected-observed
    if missing:raise ValueError(f'Missing dataset/type tables: {sorted(missing)}')
    d['significant']=d.tested&(d.fdr<a.fdr)&(d.dpsi.abs()>=a.min_dpsi)
    d['positive']=d.significant&(d.dpsi>0);d['negative']=d.significant&(d.dpsi<0)
    d['small']=d.tested&(d.dpsi.abs()<a.min_dpsi/2)
    d=d.merge(m[['perturb_id','group','cell_model','study']],on='perturb_id',validate='many_to_one')
    write(d,out/'harmonized_all_events.tsv')
    q=d.groupby(['group','cell_model','perturb_id','event_type']).agg(n_rows=('event_key','size'),n_tested=('tested','sum'),n_significant=('significant','sum'),positive=('positive','sum'),negative=('negative','sum')).reset_index()
    q['fraction_significant']=q.n_significant/q.n_tested.replace(0,np.nan)
    write(q,out/'dataset_QC_counts.tsv')
    fig,ax=plt.subplots(figsize=(10,5));d0=q.pivot(index='cell_model',columns='event_type',values='n_significant').reindex(columns=TYPES);d0.plot.bar(stacked=True,ax=ax);ax.set_ylabel('Significant events');fig.tight_layout();fig.savefig(out/'event_counts.png',dpi=180);plt.close(fig)
    tested=d[d.tested].copy();summaries={}
    for grp in groups:summaries[grp]=group_summary(tested,m,grp,out/grp,'sensitivity' if a.include_provisional else 'primary')
    if compare:
        left=summaries['non_ewing'];right=summaries['ewing']
        x=left.merge(right,on='event_key',suffixes=('_non_ewing','_ewing'),how='outer')
        x['difference_median_dpsi']=x.median_dpsi_ewing-x.median_dpsi_non_ewing
        n0=x.n_significant_non_ewing.fillna(0);n1=x.n_significant_ewing.fillna(0)
        same=((x.n_positive_non_ewing>0)&(x.n_positive_ewing>0))|((x.n_negative_non_ewing>0)&(x.n_negative_ewing>0))
        opposite=((x.n_positive_non_ewing>0)&(x.n_negative_ewing>0))|((x.n_negative_non_ewing>0)&(x.n_positive_ewing>0))
        # Candidate selective only if no significant event in other cohort AND every available model
        # of other cohort has measured |dPSI| < half threshold. Still descriptive, not interaction test.
        x['comparison']=np.select([(n0>0)&(n1>0)&same&~opposite,(n0>0)&(n1>0)&opposite&~same,(n0>0)&(n1>0),(n0>0)&n1.eq(0)&(x.n_small_ewing==x.n_models_total_ewing),(n1>0)&n0.eq(0)&(x.n_small_non_ewing==x.n_models_total_non_ewing),n0>0,n1>0],['shared_same_direction','shared_opposite_direction','mixed_direction','non_ewing_selective_candidate','ewing_selective_candidate','non_ewing_only_detected','ewing_only_detected'],default='neither_significant')
        comparison=out/'comparison';comparison.mkdir(exist_ok=True)
        write(x,comparison/'all_events.tsv')
        write(x[x.comparison.ne('neither_significant')],comparison/'candidate_events.tsv')
        write(x.comparison.value_counts().rename_axis('category').reset_index(name='n_events'),comparison/'category_counts.tsv')
        both=x.dropna(subset=['median_dpsi_non_ewing','median_dpsi_ewing'])
        fig,ax=plt.subplots(figsize=(6,6));ax.hexbin(both.median_dpsi_non_ewing,both.median_dpsi_ewing,gridsize=45,mincnt=1,bins='log');ax.axhline(0,color='grey',lw=.5);ax.axvline(0,color='grey',lw=.5);ax.plot([-1,1],[-1,1],ls='--',lw=.7,color='black');ax.set(xlabel='Non-Ewing median ΔPSI',ylabel='Ewing median ΔPSI',title='Common tested alternative splicing events');fig.tight_layout();fig.savefig(comparison/'group_dpsi_scatter.png',dpi=180);plt.close(fig)
        mat=tested.pivot(index='event_key',columns='perturb_id',values='dpsi')
        cor=mat.corr(method='spearman',min_periods=30);write(cor,comparison/'pairwise_spearman.tsv',index=True)
        write(mat.notna().astype(int).T@mat.notna().astype(int),comparison/'pairwise_common_tested.tsv',index=True)
        plot_heat(cor,comparison/'all_models_correlation.png','All models: common tested events')
    sets={};bgs={}
    for grp,r in summaries.items():
        bg=set(r.gene_id);sets[grp+'_any']=set(r.loc[r.n_significant>0,'gene_id']);bgs[grp+'_any']=bg
        sets[grp+'_recurrent']=set(r.loc[r.independent_study_support,'gene_id']);bgs[grp+'_recurrent']=bg
    if compare:
        common=set(both.gene_id_non_ewing)
        for label in ['shared_same_direction','shared_opposite_direction','non_ewing_selective_candidate','ewing_selective_candidate']:
            sets[label]=set(x.loc[x.comparison.eq(label),'gene_id_non_ewing'].dropna());bgs[label]=common
    for label,genes in sets.items():
        write(pd.DataFrame({'gene_id':sorted(genes)}),out/'gene_sets'/f'{label}.tsv')
        write(pd.DataFrame({'gene_id':sorted(bgs[label])}),out/'gene_sets'/f'{label}_background.tsv')
    enrich(sets,bgs,a.go_gmt,a.clip_genes,out/'enrichment')
    note=('Finished. Group comparison is descriptive; provisional cohorts are not wild-type-specific unless verified.\n'
          if compare else
          f'Finished single-cohort run for {groups}. No cross-cohort comparison was computed; nothing here speaks to cohort selectivity.\n')
    note+=f'Cohorts: {groups}. Datasets: {sorted(m.perturb_id)}.\n'
    (out/'SUCCESS.txt').write_text(note)
if __name__=='__main__':main()
