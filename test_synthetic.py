#!/usr/bin/env python3
"""Self-test on artificial input; never interpret its results biologically."""
from pathlib import Path
import tempfile, subprocess, sys
import pandas as pd
from analyze import COORDS, TYPES
with tempfile.TemporaryDirectory() as tmp:
    base=Path(tmp);inp=base/'inputs';inp.mkdir()
    m=pd.read_csv(Path(__file__).with_name('datasets.tsv'),sep='\t')
    ids=m.loc[m.primary.eq('yes'),'perturb_id'].tolist()
    for t in TYPES:
        rows=[]
        for pid in ids:
            for i in range(1,41):
                # Deterministic positive, negative and non-significant events.
                delta=[.25,-.25,.01][i%3]
                if pid=='Perturb_551' and i%5==0:delta=-delta
                if pid=='Perturb_7539' and i%7==0:delta=0
                ctrl=.5; kd=ctrl+delta
                v={'perturb_id':pid,'as_type':t,'GeneID':f'ENSG{i:011d}','geneSymbol':f'FAKE{i}','chr':'chr1','strand':'+','PValue':.001,'FDR':.01,'IncLevel1':f'{kd},{kd}','IncLevel2':f'{ctrl},{ctrl}','IncLevelDifference':delta}
                for j,aliases in enumerate(COORDS[t]):v[aliases[0]]=1000*i+10*j
                rows.append(v)
        pd.DataFrame(rows).to_csv(inp/f'{t}.csv',index=False)
    out=base/'out'
    subprocess.run([sys.executable,str(Path(__file__).with_name('analyze.py')),'--manifest',str(Path(__file__).with_name('datasets.tsv')),'--inputs',str(inp),'--out',str(out)],check=True)
    assert (out/'SUCCESS.txt').exists()
    qc=pd.read_csv(out/'dataset_QC_counts.tsv',sep='\t')
    assert len(qc)==len(ids)*len(TYPES) and qc.n_tested.eq(40).all()
    cmp=pd.read_csv(out/'comparison/all_events.tsv',sep='\t')
    assert len(cmp)==200 and 'shared_same_direction' in set(cmp.comparison) and 'shared_opposite_direction' in set(cmp.comparison)
    # Single-cohort run (A): all non-Ewing models, no cross-cohort comparison written.
    solo=base/'solo'
    subprocess.run([sys.executable,str(Path(__file__).with_name('analyze.py')),'--manifest',str(Path(__file__).with_name('datasets.tsv')),'--inputs',str(inp),'--out',str(solo),'--groups','non_ewing'],check=True)
    assert (solo/'SUCCESS.txt').exists() and 'No cross-cohort comparison' in (solo/'SUCCESS.txt').read_text()
    assert not (solo/'comparison').exists(), 'single-cohort run must not emit comparison outputs'
    assert not (solo/'ewing').exists()
    non_ewing=m.loc[m.primary.eq('yes')&m.group.eq('non_ewing'),'perturb_id'].tolist()
    assert len(pd.read_csv(solo/'manifest_used.tsv',sep='\t'))==len(non_ewing)
    assert set(pd.read_csv(solo/'gene_sets/non_ewing_any.tsv',sep='\t').columns)=={'gene_id'}

    # Nested subset run (B): CLIP-matched models only, drawn from the same manifest.
    pair=[x for x in ('Perturb_7824','Perturb_10110') if x in non_ewing]
    assert len(pair)==2, 'expected HeLa and K562 in the manifest'
    sub=base/'subset'
    subprocess.run([sys.executable,str(Path(__file__).with_name('analyze.py')),'--manifest',str(Path(__file__).with_name('datasets.tsv')),'--inputs',str(inp),'--out',str(sub),'--groups','non_ewing','--models',','.join(pair)],check=True)
    assert sorted(pd.read_csv(sub/'manifest_used.tsv',sep='\t').perturb_id)==sorted(pair)
    qs=pd.read_csv(sub/'dataset_QC_counts.tsv',sep='\t')
    assert sorted(qs.perturb_id.unique())==sorted(pair) and len(qs)==2*len(TYPES)
    # Subset events must be a subset of the full run's event universe, not a new one.
    full_keys=set(pd.read_csv(out/'harmonized_all_events.tsv',sep='\t').event_key)
    assert set(pd.read_csv(sub/'harmonized_all_events.tsv',sep='\t').event_key)<=full_keys

    # An unknown model or cohort must fail loudly rather than silently analyzing fewer datasets.
    for bad in (['--models','Perturb_NOPE'],['--groups','not_a_cohort'],['--groups','ewing','--models','Perturb_7824']):
        z=subprocess.run([sys.executable,str(Path(__file__).with_name('analyze.py')),'--manifest',str(Path(__file__).with_name('datasets.tsv')),'--inputs',str(inp),'--out',str(base/('bad'+bad[-1]))]+bad,capture_output=True,text=True)
        assert z.returncode!=0, f'expected failure for {bad}'

    # Missing an event class must fail, rather than result in a silent incomplete analysis.
    (inp/'MXE.csv').unlink()
    z=subprocess.run([sys.executable,str(Path(__file__).with_name('analyze.py')),'--manifest',str(Path(__file__).with_name('datasets.tsv')),'--inputs',str(inp),'--out',str(base/'missing')],capture_output=True,text=True)
    assert z.returncode!=0 and 'Missing dataset/type tables' in z.stderr
print('SYNTHETIC TEST PASSED; no biological results produced.')
