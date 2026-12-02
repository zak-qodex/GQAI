from pathlib import Path
import sys,json,gzip,argparse,time,subprocess,os
B=Path('/mnt/data/round9_work/invsqrt_round8_verified_10793033/baseline')
sys.path[:0]=[str(B/'round6_memory'),str(B/'round7_memory')]
import pool_lookup as L
import refine_l7_lookup as R
src=Path('/mnt/data/round9_work/invsqrt_round8_verified_10793033/lookup_certificate.json.gz')
a=argparse.ArgumentParser();a.add_argument('--index',type=int);a.add_argument('--seed',type=int);a.add_argument('--seconds',type=float,default=12);a.add_argument('--certificate',type=Path,default=src);a.add_argument('--tail-seconds',type=float,default=.6);p=a.parse_args()
out=Path(f'/mnt/data/round9_experiments/space_i{p.index}_s{p.seed}')
orig=json.loads(gzip.decompress(p.certificate.read_bytes()))
old=orig['lookup'];values,active,remaining,done=R.frontier(orig,p.index)
first,meta=L.S.find_products(values,remaining,4,p.seconds,p.seed,out)
if first is None:
 out.with_suffix('.json').write_text(json.dumps(dict(status='MISS',index=p.index,search=meta),indent=2));print('MISS',p.index,meta);raise SystemExit
print('FOUND',p.index,first['toffolis'],flush=True)
while remaining:
 if len(done)==p.index:row=first
 else:
  if len(values)-8==len(old['pool']):values.pop(active.pop()['wire'])
  row=L.S.decode(values,remaining,active,p.tail_seconds,out,p.seed+len(done)*2047)
 row['wire']=next(q for q in old['pool']if q not in values)
 values[row['wire']]=int(row['value'],16);remaining=[r for j,r in enumerate(remaining)if j!=row['pivot']];done.append(row)
 print('DECODE',len(done),row['toffolis'],35+sum(r['toffolis']for r in done),flush=True)
new=dict(orig,lookup=dict(old,decoders=done,toffolis=35+sum(r['toffolis']for r in done)))
out.with_suffix('.certificate.json.gz').write_bytes(gzip.compress(json.dumps(new).encode(),mtime=0))
out.with_suffix('.json').write_text(json.dumps(dict(status='SYNTHESIZED',index=p.index,lookup_toffolis=new['lookup']['toffolis']),indent=2))
print('FINISHED',new['lookup']['toffolis'],flush=True)
