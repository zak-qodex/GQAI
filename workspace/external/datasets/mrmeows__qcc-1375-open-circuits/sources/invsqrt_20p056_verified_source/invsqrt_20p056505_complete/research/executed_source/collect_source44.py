from pathlib import Path
import numpy as np,re,sys,json,time
from fractions import Fraction
R=Path('/mnt/data/plateau_break/source44');R.mkdir(exist_ok=True);B=Path('/mnt/data/plateau_break/recovered/invsqrt_20.032119x_verified/invsqrt_20.032119x_verified/source');sys.path[:0]=[str(B/'baseline/official/kickmix'),str(B/'baseline/official/invsqrt')]
import verify_submission_invsqrt as V
L=(B/'invsqrt.kmx').read_text().splitlines();N=3133452;xs=np.arange(1,N+1,dtype=np.uint64);MASK=(1<<N)-1
state=[int.from_bytes(np.packbits(((xs>>j)&1).astype(np.uint8),bitorder='little').tobytes(),'little')for j in range(22)]+[0]*41
initial=state.copy();bits=[];rots=[];phase=np.zeros(N,dtype=np.uint64);digits=[0,0,0];classical={};stack=[True];started=time.monotonic()
def unpack(v):return np.unpackbits(np.frombuffer(v.to_bytes((N+7)//8,'little'),np.uint8),bitorder='little')[:N]
def add(v,e):
 for j in range(3):
  if e>>j&1:
   carry=v
   for k in range(j,3):n=digits[k]&carry;digits[k]^=carry;carry=n
qs=lambda s:list(map(int,re.findall(r'\bq(\d+)\b',s)))
def pred(v):return not classical.get(int(v[2:]),False)if v[0]=='!'else classical.get(int(v[1:]),False)
for i,l in enumerate(L):
 p=l.split();op=p[0]if p else'';q=qs(l)
 if op=='PUSH_CONDITION':stack.append(stack[-1]and pred(p[-1]));continue
 if op=='POP_CONDITION':stack.pop();continue
 if not stack[-1] or 'if'in p and not pred(p[p.index('if')+1]):continue
 if op=='X':state[q[0]]^=MASK
 elif op=='CX':state[q[1]]^=state[q[0]]
 elif op=='CCX':state[q[2]]^=state[q[0]]&state[q[1]]
 elif op=='CSWAP':v=state[q[0]]&(state[q[1]]^state[q[2]]);state[q[1]]^=v;state[q[2]]^=v
 elif op=='SWAP':state[q[0]],state[q[1]]=state[q[1]],state[q[0]]
 elif op in('R','HMR'):
  if op=='R':assert state[q[0]]==0
  else:classical[int(p[2][1:])]=False
  state[q[0]]=0
 elif op=='Z_POW':
  a=Fraction(p[2]);u=V.half_turns_to_units(a);b=unpack(state[q[0]]);bits.append(b);rots.append(dict(line=i,wire=q[0],units=str(u),angle=p[2],fine=(a*4).denominator!=1))
  if u%(1<<61)==0:add(state[q[0]],u>>61)
  else:phase+=b.astype(np.uint64)*np.uint64(u)
 elif op in ('Z','CZ','CCZ','S','S_DAG','T','T_DAG','NEG'):
  v=MASK
  for j in q:v&=state[j]
  add(v,dict(Z=4,CZ=4,CCZ=4,S=2,S_DAG=6,T=1,T_DAG=7,NEG=4)[op])
 elif op.startswith('BIT_'):
  k=int(p[1][1:]);classical[k]= {'BIT_STORE0':False,'BIT_STORE1':True,'BIT_STORE':bool(int(p[2]))if len(p)>2 else False,'BIT_INVERT':not classical.get(k,False)}[op]
 elif op not in('REGISTER','APPEND_TO_REGISTER','REGISTER_NAME','INFO_TAG',''):raise ValueError(l)
assert state==initial
for i,v in enumerate(digits):phase+=unpack(v).astype(np.uint64)*np.uint64(1<<(61+i))
print('SIM DONE',time.monotonic()-started,flush=True)
target,tol=V.reference_values(V.ProblemSpecInvSqrt.for_n_p(10),xs);err=(phase-target).view(np.int64)
bits=np.array(bits,dtype=np.uint8).T.copy();np.savez(R/'phase.npz',bits=bits,err=err,tol=tol);(R/'phase_rots.json').write_text(json.dumps(rots,indent=2));print('DONE',float(np.max(np.abs(err)/tol)),int(np.min(tol.astype(np.int64)-np.abs(err))),time.monotonic()-started,flush=True)
