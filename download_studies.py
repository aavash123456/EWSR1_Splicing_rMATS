#!/usr/bin/env python3
"""Download complete official study files. Network access needed.
Validate by checking headers/file type before analysis. Never silently skip failures.
"""
from pathlib import Path
import argparse, hashlib, json, sys
import pandas as pd
import requests
p=argparse.ArgumentParser()
p.add_argument('--manifest',default='datasets.tsv')
p.add_argument('--out',default='inputs/studies')
p.add_argument('--all-candidates',action='store_true')
a=p.parse_args()
m=pd.read_csv(a.manifest,sep='\t',dtype=str).fillna('')
m=m[m.group.isin(['non_ewing','ewing'])] if a.all_candidates else m[m.primary.eq('yes')]
out=Path(a.out); out.mkdir(parents=True,exist_ok=True)
log=[]
for pid in m.perturb_id:
    for kind in ('axss','mxe','rise'):
        url=f'https://perturbatlas.kratoss.site/api/download?id={pid}&kind={kind}'
        dst=out/f'{pid}_{kind}.download'; temp=dst.with_suffix('.part')
        try:
            with requests.get(url,stream=True,timeout=(20,180)) as r:
                r.raise_for_status()
                content_type=r.headers.get('Content-Type','')
                if 'html' in content_type.lower() or 'json' in content_type.lower():
                    raise ValueError(f'Unexpected content type: {content_type}')
                h=hashlib.sha256()
                with temp.open('wb') as f:
                    for chunk in r.iter_content(1024*1024):
                        if chunk: f.write(chunk); h.update(chunk)
                if temp.stat().st_size<100: raise ValueError('File too small')
                with temp.open('rb') as f:
                    first=f.read(4096)
                if first.lstrip().startswith((b'<',b'{',b'[')):
                    raise ValueError('HTML/JSON response, not tabular data')
                temp.replace(dst)
                log.append(dict(id=pid,kind=kind,url=url,bytes=dst.stat().st_size,sha256=h.hexdigest(),status='downloaded',content_type=content_type))
        except Exception as e:
            temp.unlink(missing_ok=True)
            log.append(dict(id=pid,kind=kind,url=url,status='failed',error=str(e)))
        print(log[-1],flush=True)
        (out/'download_log.json').write_text(json.dumps(log,indent=2))
if any(x['status']=='failed' for x in log):
    sys.exit('At least one download failed. Use the authors’ bulk archive as documented in README.md; do not run on incomplete inputs.')
