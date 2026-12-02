from pathlib import Path
import gzip,json,sys,concurrent.futures
import refine_lookup_fixed as F
E=Path(__file__).resolve().parent
src=Path('/mnt/data/round9_work/invsqrt_round8_verified_10793033/lookup_certificate.json.gz')
cert=json.loads(gzip.decompress(src.read_bytes()))
def job(job):
 i,seed=job
 return F.refine(cert,i,18,seed,E/f'rank_{i}_{seed}')
if __name__=='__main__':
 jobs=[(i,90000+1023*j+i) for j in range(2) for i in [20,24,25,26,27,28,29,30,31,32,33,34]]
 reports=[]
 with concurrent.futures.ProcessPoolExecutor(max_workers=2) as pool:
  for r in pool.map(job,jobs):
   reports.append(r)
   (E/'fixed_lookup_search.json').write_text(json.dumps(reports,indent=2))
   old=cert['lookup']['decoders'][r['index']]
   if r['new']<old['toffolis']:
    cert['lookup']['decoders'][r['index']]=r['certificate']
    cert['lookup']['toffolis']=len(cert['lookup']['bootstrap'])+sum(x['toffolis'] for x in cert['lookup']['decoders'])
    (E/'lookup_best.json.gz').write_bytes(gzip.compress(json.dumps(cert).encode(),mtime=0))
    print('NEW_TOTAL',cert['lookup']['toffolis'],flush=True)
