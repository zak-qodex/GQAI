from pathlib import Path
import random,json,time,sys
sys.path.insert(0,'round3_arithmetic')
import compressed_anf_qrom as A
L=Path('radical_norm/structural69_direct_fixed.logical.kmx').read_text().splitlines()
r=random.Random(90817);best=None;records=[];t=time.time()
orders=[list(range(8)),list(reversed(range(8)))]
for i in range(30):
 o=list(range(8));r.shuffle(o);orders.append(o)
for o in orders:
 for post in (False,True):
  out,m=A.transform(L,o,post,certify=False);rank=m['QROM_peak_basis']
  record=dict(order=o,postorder=post,peak=rank,ops=m['QROM_ops']);records.append(record)
  if best is None or (rank,m['QROM_ops'])<(best['peak'],best['ops']):
   best=record;print('BEST',best,'seconds',time.time()-t,flush=True)
   Path('round3_arithmetic/anf_order_best.logical.kmx').write_text('\n'.join(out)+'\n')
  Path('round3_arithmetic/anf_order_probe.json').write_text(json.dumps(dict(best=best,records=records),indent=2))
print('DONE',time.time()-t,best,flush=True)
