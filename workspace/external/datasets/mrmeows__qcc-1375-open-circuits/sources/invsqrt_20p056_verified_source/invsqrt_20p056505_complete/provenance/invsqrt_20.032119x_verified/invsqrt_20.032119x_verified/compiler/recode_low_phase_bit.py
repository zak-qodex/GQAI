"""Search direct low phase-bit corrections with one product and no new rotation.

The candidate replaces F15 by F15 XOR h of available retained values. A
quadratic h in two Boolean inputs uses at most one Toffoli plus Clifford gates.
Every finalist is fitted and checked on the complete legal domain.
"""
from pathlib import Path
import sys,json,time,math,argparse,itertools
import numpy as np
from scipy.optimize import linprog
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'compiler'));import fit_phase as FP
S=2.**-40;N=3133452

def rd(v,s):return(v+(1<<(s-1)))>>s if s>0 else v<<(-s)
def model_features(data,fit):
 f2,f1,fyr,g,drop=data['params'];fy=fyr+g;tab=np.array([[r['K2'],r['K1'],r['K0']]for r in data['rows']],dtype=np.int64)
 x=np.arange(1,N+1,dtype=np.int64);t=21-(np.frexp(x)[1]-1);e=(t//2).astype(np.uint64);d=(x<<t)&16383;addr=(((x<<t)>>14)&127)|((t&1)<<7);R=tab[addr,1].copy()
 for j in range(13,-1,-1):
  sh=f2+22-j-f1
  if j in drop or sh>=f2-1:continue
  kind=data.get('row_rounding_overrides',{}).get(str(j));v=tab[addr,0]
  if str(j)in data.get('row_coefficient_tables',{}):c=np.array(data['row_coefficient_tables'][str(j)])[addr]
  elif kind=='floor':c=v>>sh
  elif kind=='floor_plus1':c=(v>>sh)+1
  elif kind=='even_floor':c=(v>>(sh+1))<<1
  elif kind=='odd_mid':c=((v>>(sh+1))<<1)+1
  elif kind=='zero':c=0
  elif kind=='xor_nocarry':c=((v>>(sh+1))<<1)+(((v>>(sh-1))^(v>>sh))&1)
  elif kind=='lsb_high':c=((v&1)<<1)+(((v>>(sh-1))^(v>>sh))&1)
  elif kind=='lsb_pair':c=v&3
  elif kind=='lsb_even':c=(v&1)<<1
  elif kind=='lsb_odd':c=((v&1)<<1)+1
  elif kind=='lsb_high_floor':c=((v&1)<<1)+((v>>sh)&1)
  else:c=rd(v,sh)
  R-=(2*((d>>j)&1)-1)*c
 assert not np.any(R&1)
 Q=sum((2*((d>>j)&1)-1)*rd(R,f1+22-j-fy)for j in range(14));Y=tab[addr,2]-Q
 if 'high_word_table'in fit:H=np.array(fit['high_word_table'],dtype=np.int64)
 else:
  mins=np.full(256,1<<60,dtype=np.int64);np.minimum.at(mins,addr,Y);H=mins>>(fy-8)
 low=(Y-(H[addr]<<(fy-8)))>>g
 word=(Y>>g).astype(np.uint64)<<e;U=H[addr].astype(np.uint64)<<e;V=low.astype(np.uint64)<<e;U+=(V>>26)<<8;V&=(1<<26)-1
 G=np.stack([((U>>j)&1).astype(np.uint8)for j in range(15)]+[((V>>j)&1).astype(np.uint8)for j in range(26)],axis=1);assert np.array_equal((U<<18)+V,word)
 names=[f'R{j}'for j in range(1,18)]+[f'd{j}'for j in range(14)]+[f'e{1<<j}'for j in range(4)]+['F16','F17','F18']+[f'C{j}'for j in range(8)]+['Y0','Y1']
 cols=np.stack([((R>>j)&1).astype(np.uint8)for j in range(1,18)]+[((d>>j)&1).astype(np.uint8)for j in range(14)]+[((e>>np.uint64(j))&1).astype(np.uint8)for j in range(4)]+[G[:,j]for j in(16,17,18)]+[((tab[addr,0]>>j)&1).astype(np.uint8)for j in range(8)]+[(Y&1).astype(np.uint8),((Y>>1)&1).astype(np.uint8)],axis=1)
 vals=[math.isqrt((1<<130)//i)for i in range(1,N+1)];target=np.array([((r+1)>>1)&((1<<64)-1)for r in vals],dtype=np.uint64);tol=np.array([r>>25 for r in vals],dtype=np.uint64)
 E=((word<<28)-target).view(np.int64).astype(float)/2.**24;T=tol.astype(float)/2.**24
 return G,cols,names,E,T,word,target,tol

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--model',type=Path,required=True);ap.add_argument('--fit',type=Path);ap.add_argument('--screen',type=int,default=28);ap.add_argument('--finalists',type=int,default=6);a=ap.parse_args()
 fitpath=a.fit or a.model.with_name(a.model.stem+'_phase_tail3.json');data=json.loads(a.model.read_text());fit=json.loads(fitpath.read_text());G0,columns,names,E,T,word,target,tol=model_features(data,fit)
 original=G0[:,15].copy();Ebase=E-original*16.;dd=np.array(fit['delta_scaled']);dd[15]+=16
 margin=T-np.abs(Ebase+FP.mv(G0,dd));rng=np.random.default_rng(261102);idx=np.unique(np.r_[np.arange(8192),rng.integers(0,N,12000),np.argpartition(margin,5000)[:5000]])
 tic=time.monotonic();history=[]
 # candidate tuple ('p',indices) for parity; ('b',a,b,truth_table) for any 2-input function.
 candidates=[('p',())]+[('p',c)for k in range(1,4)for c in itertools.combinations(range(len(names)),k)]
 candidates +=[('b',i,j,fn)for i in range(len(names))for j in range(i)for fn in(1,2,4,7,8,11,13,14)]
 def make(c,ii):
  X=columns if ii is None else columns[ii];old=original if ii is None else original[ii]
  if c[0]=='p':
   h=np.zeros(len(X),dtype=np.uint8)
   for j in c[1]:h^=X[:,j]
  else:_,aa,bb,fn=c;h=((fn>>(X[:,aa]+2*X[:,bb]))&1).astype(np.uint8)
  return old^h
 def solve(c,ii):
  A=G0[ii].astype(float);A[:,15]=make(c,ii);AA=np.r_[np.c_[A,np.ones(len(ii))],np.c_[-A,np.ones(len(ii))]];bb=np.r_[T[ii]-Ebase[ii],T[ii]+Ebase[ii]]
  z=linprog(np.r_[np.zeros(41),-1.],A_ub=AA,b_ub=bb,bounds=[(-200000,200000)]*41+[(None,None)],method='highs',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9});assert z.success,z.message;return z
 def desc(c):return dict(kind='parity',inputs=[names[j]for j in c[1]],Toffoli=0)if c[0]=='p'else dict(kind='two_input_boolean',inputs=[names[c[1]],names[c[2]]],truth_table=c[3],Toffoli=1)
 base=solve(('p',()),idx);dual=base.ineqlin.marginals[:len(idx)]-base.ineqlin.marginals[len(idx):];act=np.flatnonzero(np.abs(dual)>1e-10);actidx=idx[act];weights=dual[act]
 ranked=[]
 for c in candidates:ranked.append((abs(float(weights@make(c,actidx))),c))
 ranked.sort(reverse=True);screen=[]
 for score,c in ranked[:a.screen]:
  z=solve(c,idx);screen.append((float(z.x[-1]),c));print('SUBSET',desc(c),float(z.x[-1])*S,flush=True)
 screen.sort(reverse=True);final=[]
 for _,c in screen[:a.finalists]:
  trialidx=idx.copy();G=np.array(G0,copy=True);G[:,15]=make(c,None);steps=[]
  for it in range(25):
   z=solve(c,trialidx);delta=z.x[:-1];err=Ebase+FP.mv(G,delta);marg=T-np.abs(err);m=float(marg.min());up=float(z.x[-1]);wr=float(np.max(np.abs(err)/T));steps.append(dict(iteration=it,margin_turns=m*S,lp_margin_turns=up*S,worst_ratio=wr))
   if up-m<2e-6:break
   trialidx=np.unique(np.r_[trialidx,np.argpartition(marg,2000)[:2000]])
  nominal=[1<<(64-18+j)for j in range(15)]+[1<<(28+j)for j in range(26)];nominal[15]=0
  angles=[int(v)+int(round(du*2**24))for v,du in zip(nominal,delta)]
  phase=(word<<28)-original.astype(np.uint64)*np.uint64(1<<28)
  for j,du in enumerate(delta):phase+=G[:,j].astype(np.uint64)*np.uint64(int(round(du*2**24))&((1<<64)-1))
  error=np.abs((phase-target).view(np.int64)).view(np.uint64);ratio=error.astype(float)/tol;wi=int(np.argmax(ratio));mm=int(np.min(tol.astype(np.int64)-error.astype(np.int64)));synth=41*(.56*math.log2(41/(math.pi*mm*2.**-64))+5.3)/4 if mm>0 else None
  rec=dict(feature=desc(c),all_legal_inputs=N,status='ALL_LEGAL_INTEGER_PHASE_SCREEN_PASS'if mm>0 else'ALL_LEGAL_INTEGER_PHASE_SCREEN_FAIL',official_verifier=False,integer_min_margin_units64=mm,worst_error_over_tolerance=float(ratio[wi]),worst_x=wi+1,rotation_count=41,synth_C=synth,angles_turn_units64=angles,steps=steps,seconds=time.monotonic()-tic)
  final.append(rec);print('FINAL',{k:v for k,v in rec.items()if k not in('angles_turn_units64','steps')},flush=True)
  report=dict(model=str(a.model),fit=str(fitpath),scope='DIRECT_PHASE_BIT_NUMERIC_SCREEN',finalists=final)
  (ROOT/'compiler'/(a.model.stem+'_phase_bit_recode.json')).write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':main()
