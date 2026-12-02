#!/usr/bin/env python3
"""Park idle coefficient bits during phase 2 using certified Boolean identities.
At the second-phase boundary q63=(NOT q2) AND (NOT q44). Both controls retain
these values through the phase reads. Erasure costs no Toffoli; reconstruction
costs one. The identity is checked for every legal input before rewriting.
"""
from pathlib import Path
import argparse,json,re,sys
import numpy as np

def certify(L,stop,both=False):
 N=3133452;mask=(1<<N)-1;xs=np.arange(1,N+1,dtype=np.uint32);q=[0]*78;stack=[]
 for i in range(22):q[i]=int.from_bytes(np.packbits(((xs>>i)&1).astype(np.uint8),bitorder='little').tobytes(),'little')
 for line in L[:stop]:
  op=line.split()[0];v=list(map(int,re.findall(r'\bq(\d+)\b',line)))
  if op=='PUSH_CONDITION':stack.append(list(q))
  elif op=='POP_CONDITION':assert q==stack.pop()
  elif op=='X':q[v[0]]^=mask
  elif op=='CX':q[v[1]]^=q[v[0]]
  elif op=='CCX':q[v[2]]^=q[v[0]]&q[v[1]]
  elif op=='CSWAP':
   c,a,b=v;z=q[c]&(q[a]^q[b]);q[a]^=z;q[b]^=z
  elif op=='R':assert q[v[0]]==0
  elif op=='HMR':q[v[0]]=0
 assert not stack
 assert q[63]==((mask^q[2])&(mask^q[44]))
 if both:assert q[48]==(mask^q[19]^((q[19]^q[20])&(q[73]^q[19])))
 return N

def transform(L,both=False):
 start=next(i for i in range(len(L)-2) if L[i:i+3]==['R q72','R q71','CX q49 q71'])
 end=next(i for i in range(start,len(L)) if L[i]=='CSWAP q58 q49 q60')
 assert not any(set(map(int,re.findall(r'\bq(\d+)\b',line)))&({2,44,63,19,20,48,73} if both else {2,44,63}) for line in L[start:end])
 N=certify(L,start,both)
 bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(L))))
 erase=[f'HMR q63 b{bit}','X q2','X q44',f'CZ q2 q44 if b{bit}','X q44','X q2']
 restore=['X q2','X q44','CCX q2 q44 q63','X q44','X q2']
 if both:
  erase += [f'HMR q48 b{bit}','CX q19 q20','CX q19 q73',f'CZ q20 q73 if b{bit}','CX q19 q73','CX q19 q20','X q19',f'Z q19 if b{bit}','X q19']
  restore += ['X q48','CX q19 q48','CX q19 q20','CX q19 q73','CCX q20 q73 q48','CX q19 q73','CX q19 q20']
 out=L[:start]+erase+L[start:end]+restore+L[end:]
 return out,dict(start=start,stop=end,new_stop=end+len(erase)+len(restore),parked_qubits=[63,48] if both else [63],identities=['q63=(NOT q2) AND (NOT q44)']+(['q48=1 XOR q19 XOR ((q19 XOR q20) AND (q73 XOR q19))'] if both else []),verified_inputs=N,extra_toffolis=1+int(both))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');ap.add_argument('--both',action='store_true');a=ap.parse_args()
 L=Path(a.input).read_text().splitlines();out,report=transform(L,a.both)
 Path(a.output).write_text('\n'.join(out)+'\n');Path(a.output+'.json').write_text(json.dumps(report,indent=2));print(report)
 import kickmix as km
 c=km.Circuit.from_file(a.output);c.to_file(str(Path(a.output).with_suffix('.kmb')),format='kmb');print(c.num_qubits,c.operation_statistics())
 sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'qubit'))
 import optimize_memory as M
 lc=M.live_count(out);print('phase_peak',max(lc[report['start']:report['new_stop']]),'total_peak',max(lc))
