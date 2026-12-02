"""Rebuild each recorded history parity and independently prove it on the full domain."""
from pathlib import Path
import sys,os,json,hashlib
import numpy as np
ROOT=Path(__file__).resolve().parents[1];B=ROOT/'source/baseline'
os.chdir(B);sys.path[:0]=[str(B/'round7_arithmetic'),str(B/'round6_root'),str(ROOT/'compiler')]
import address_inplace_physical as I
from exact_phase_ledger import simulate
P=I.P
src=ROOT/'compiler/partial3_cached_curvature.kmx'
for step in json.loads((ROOT/'compiler/history_replay_records.json').read_text()):
 assert hashlib.sha256(src.read_bytes()).hexdigest()==step['source_sha256']
 L=src.read_text().splitlines();q=I.initial(L,np.arange(1,P.N+1,dtype=np.uint32));at=0;repl={}
 for serial,r in enumerate(step['records']):
  while at<r['start']:P.basis_step(q,L[at]);at+=1
  cache=63;fresh=step['first_fresh_bit']+serial;terms=r['terms'];wires=r['wires'];body=[f'R q{cache}']
  for j in terms:
   if j==0:body.append(f'X q{cache}')
   elif j<=len(wires):body.append(f'CX q{wires[j-1]} q{cache}')
  watches={e['line']:e for j,e in enumerate(r['events'])if len(wires)+1+j in terms}
  for k in range(r['start'],r['stop']):
   line=L[k];w=I.B.qs(line)
   if k in watches:body.append(f'CX q{watches[k]["wire"]} q{cache}')
   if k==r['gate']:
    if r['op']=='CCX':body +=[f'CX q{cache} q{w[2]}',f'HMR q{cache} b{fresh}',f'CZ q{w[0]} q{w[1]} if b{fresh}']
    else:body +=[f'CX q{cache} q{w[1]}',f'CX q{cache} q{w[2]}',f'HMR q{cache} b{fresh}',f'CZ q{w[0]} q{w[1]} if b{fresh}',f'CZ q{w[0]} q{w[2]} if b{fresh}']
   else:body.append(line)
   if k in watches:body.append(f'CX q{watches[k]["wire"]} q{cache}')
  entry=q+[0];oldend,oldphase=simulate(entry,L[r['start']:r['stop']]);newend,newphase=simulate(entry,body)
  assert oldend==newend and oldphase==newphase
  repl[r['start']]=(r['stop'],body)
 out=[];i=0
 while i<len(L):
  if i in repl:stop,body=repl[i];out+=body;i=stop
  else:out.append(L[i]);i+=1
 assert max(I.B.live_count(out))==63
 colored,alloc=I.B.recolor(out);txt='\n'.join(colored)+'\n'
 assert hashlib.sha256(txt.encode()).hexdigest()==step['output_sha256']
 src=ROOT/'compiler'/(step['output_name']+'.kmx');src.write_text(txt)
 c=I.km.Circuit(txt);c.to_file(src.with_suffix('.kmb'),format='kmb')
 print(step['output_name'],'ALL_DOMAIN_ENDPOINT_AND_INDEPENDENT_HMR_PHASE_PASS',c.operation_statistics().num_toffoli_like,flush=True)
