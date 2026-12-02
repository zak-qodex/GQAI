#!/usr/bin/env python3
"""Recycle first-phase shift flags during the rotation reads.

The first low-shift flag is duplicated in the high extension after shift 1.
After shift 2, its flag is the OR of the two highest extension bits. X-basis
measurement erases each flag with Clifford-only phase repair. The first flag
is restored by CNOT, and the second by one Toffoli plus two CNOTs.

The lookup/approximation/angles are unchanged. This is a phase-stage-only
transformation, to compose before physical-register recoloring.
"""
from pathlib import Path
import argparse,json,re,sys

def transform(L,both=True):
 start=next(i for i in range(len(L)-1) if L[i]=='R q59' and L[i+1]=='CX q41 q59')
 end1=next(i for i in range(start,len(L)) if L[i]=='CSWAP q41 q57 q58')
 end2=next(i for i in range(end1+1,len(L)) if L[i]=='CSWAP q42 q57 q37')
 undo2=next(i for i in range(end2+1,len(L)) if L[i]=='CSWAP q42 q57 q37')
 undo1=next(i for i in range(undo2+1,len(L)) if L[i]=='CSWAP q41 q57 q58')
 # Exhaustively certify both erasure identities for all 128 seven-bit
 # mantissas and all four low-shift values, using constant high bit q40=1.
 mask=(1<<512)-1;q=[0]*78;word=[57,58,37,67,38,39,76]
 for j,w in enumerate(word):q[w]=sum(((v>>j)&1)<<v for v in range(512))
 q[40]=mask
 for j,w in enumerate([41,42]):q[w]=sum(((v>>(7+j))&1)<<v for v in range(512))
 for i in range(start,end2+1):
  line=L[i];op=line.split()[0];qs=list(map(int,re.findall(r'\bq(\d+)\b',line)))
  if op=='R':assert not q[qs[0]]
  elif op=='X':q[qs[0]]^=mask
  elif op=='CX':q[qs[1]]^=q[qs[0]]
  elif op=='CCX':q[qs[2]]^=q[qs[0]]&q[qs[1]]
  elif op=='CSWAP':
   c,a,b=qs;z=q[c]&(q[a]^q[b]);q[a]^=z;q[b]^=z
  else:raise ValueError(line)
  if i==end1:assert q[41]==q[59]
 assert q[42]==(q[68]|q[63])
 bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(L))))
 before={undo1:['CX q59 q41']}
 after={end1:[f'HMR q41 b{bit}',f'Z q59 if b{bit}']}
 if both:
  after[end2]=[f'HMR q42 b{bit}',f'Z q68 if b{bit}',f'Z q63 if b{bit}',f'CZ q68 q63 if b{bit}']
  before[undo2]=['CX q68 q42','CX q63 q42','CCX q68 q63 q42']
 out=[]
 for i,line in enumerate(L):out+=before.get(i,[])+[line]+after.get(i,[])
 return out,dict(verified_local_cases=512,start=start,after_shift1=end1,after_shift2=end2,before_inverse_shift2=undo2,before_inverse_shift1=undo1,extra_toffolis=int(both),recycled_flags=[41,42] if both else [41])

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');ap.add_argument('--one',action='store_true');a=ap.parse_args()
 L=Path(a.input).read_text().splitlines();out,report=transform(L,not a.one)
 Path(a.output).write_text('\n'.join(out)+'\n');Path(a.output+'.json').write_text(json.dumps(report,indent=2))
 print(report)
 import kickmix as km
 c=km.Circuit.from_file(a.output);c.to_file(str(Path(a.output).with_suffix('.kmb')),format='kmb');print(c.num_qubits,c.operation_statistics())
 sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'qubit'))
 import optimize_memory as M
 lc=M.live_count(out);lo=report['after_shift1'];hi=report['before_inverse_shift1']+10
 print('phase_peak',max(lc[lo:hi]),'total_peak',max(lc))
