from pathlib import Path
import sys,os,json,re
B=Path('/mnt/data/round9_work/invsqrt_round8_verified_10793033/baseline');os.chdir(B)
sys.path[:0]=[str(B/'round7_arithmetic')]
import address_inplace_physical as I
p=Path('/mnt/data/round9_work/invsqrt_round8_verified_10793033/invsqrt.kmx');ls=p.read_text().splitlines();counts=I.B.live_count(ls)
regions=[];s=None
for i in range(len(counts)+1):
 c=counts[i] if i<len(counts) else 0
 if c>=63 and s is None:s=i
 elif c<63 and s is not None:
  regions.append(dict(start=s,stop=i,first_ops=ls[s:s+3],last_ops=ls[i-2:i+2]));s=None
runs=[]
for r in regions:
 if runs and r['start']-runs[-1]['stop']<100:runs[-1]['stop']=r['stop'];runs[-1]['intervals']+=1
 else:runs.append(dict(start=r['start'],stop=r['stop'],intervals=1))
for r in runs:r['ops']=ls[r['start']:r['start']+4];r['T']=sum(x.split()[0] in ('CCX','CSWAP','CCZ') for x in ls[r['start']:r['stop']]);print(r)
Path('/mnt/data/round9_experiments/live_profile.json').write_text(json.dumps(dict(peak=max(counts),regions=regions,runs=runs),indent=2))
