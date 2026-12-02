#!/usr/bin/env python3
"""High phase with conditional-clean input delays and a Clifford tail.

This is a separate exploratory candidate; the passing two_shift files are
never modified. Three delay slots borrow normalized input bits only while
those bits are provably zero. The constant high bit is reused as a clean
repair helper after its last rotation read.
"""
from pathlib import Path
from fractions import Fraction
import argparse,hashlib,json,os,re,subprocess,sys
ROOT=Path(__file__).resolve().parents[1]
for d in ['round5_phase','official/kickmix','radical_phase','radical_norm','radical_newton','radical_linear','round3_memory','qubit']:
 sys.path.insert(0,str(ROOT/d))
import stream_two_shifts as S
import address_probe as A
import kickmix as km
import memory67_relaxed as M


def phase_signature(lines,initial,external=(326,327),exports=range(1,9)):
 """Exact packed phase coefficients for all independent HMR outcomes."""
 full=(1<<A.N)-1;state=list(initial);classical={b:{('external',b)}for b in external};phase={};coarse=[0,0,0];fine=[];stack=[];seq=0
 def add(v,k):
  k%=8
  for j in range(3):
   if not(k>>j&1):continue
   carry=v
   for z in range(j,3):coarse[z],carry=coarse[z]^carry,coarse[z]&carry
 def fix(events,v):
  for ev in events:phase[ev]=phase.get(ev,0)^v
 for i,line in enumerate(lines):
  op=line.split()[0];w=S.qs(line);condition=re.search(r' if b(\d+)',line)
  if op=='PUSH_CONDITION':stack.append((int(condition[1]),list(state)));continue
  if op=='POP_CONDITION':b,prior=stack.pop();assert state==prior,('conditional basis map',i);continue
  if op=='HMR':
   b=int(re.search(r'\bb(\d+)\b',line)[1]);ev=('hmr',seq,b);seq+=1;classical[b]={ev};fix({ev},state[w[0]]);state[w[0]]=0
  elif op=='R':assert state[w[0]]==0;state[w[0]]=0
  elif op=='X':state[w[0]]^=full
  elif op=='CX':state[w[1]]^=state[w[0]]
  elif op=='CCX':state[w[2]]^=state[w[0]]&state[w[1]]
  elif op=='CSWAP':
   z=state[w[0]]&(state[w[1]]^state[w[2]]);state[w[1]]^=z;state[w[2]]^=z
  elif op=='Z_POW':
   t=Fraction(line.split()[2]);assert not condition and not stack
   if (t*4).denominator==1:add(state[w[0]],int(t*4))
   else:fine.append((t,state[w[0]]))
  elif op in ['Z','CZ','NEG']:
   v=full if op=='NEG' else(state[w[0]]if op=='Z'else state[w[0]]&state[w[1]])
   b=int(condition[1])if condition else(stack[-1][0]if stack else None)
   if b is None:add(v,4)
   else:fix(classical[b],v)
  elif op=='BIT_INVERT':
   a,b=map(int,re.findall(r'\bb(\d+)\b',line));classical[a]^=classical[b]
  else:raise AssertionError(line)
 assert not stack
 residual={}
 for b in list(external)+list(exports):
  events=classical[b];assert len(events)==1
  ev=next(iter(events));residual[b]=phase.pop(ev,0)
 assert not any(phase.values()),('Unrepaired internal outcomes',[(str(k),v.bit_count())for k,v in phase.items()if v])
 return state,coarse,fine,residual


def transform(lines):
 start=lines.index('CX q41 q68');stop=lines.index('HMR q65 b8',start)+1
 old=lines[start:stop];initial=A.states_at(lines,start);full=(1<<A.N)-1
 word=[54,55,37,64,38,56,60,65];flags=[41,42,43,44]
 assert initial[65]==full
 for a,b in [(0,41),(2,42),(3,42)]:assert not(initial[a]&initial[b]),(a,b)
 rots=[l.split()[2]for l in old if l.startswith('Z_POW ')];angles=rots[:16]
 assert len(angles)==16 and angles[-1]=='0.25'
 fresh=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))
 virtual=[90,91,92,74]
 raw,stage=S.make_stage(word,flags,virtual,angles,fresh)
 last=max(i for i,l in enumerate(raw)if l.startswith('Z_POW '))+2
 assert raw[last-1].startswith('HMR q74 ')
 cleanup=raw[last:last+3];assert all(x.startswith('HMR ')for x in cleanup)
 deadbits={int(re.search(r'\bb(\d+)\b',l)[1])for l in cleanup}
 qmap={90:2,91:3,92:0}
 rename=lambda l,mp:re.sub(r'\bq(\d+)\b',lambda m:'q'+str(mp.get(int(m[1]),int(m[1]))),l)
 body=[rename(l,qmap)for l in raw[:last]]
 # S/Z differences on the borrowed inputs phase their pending clean values.
 # The original dirty value is never measured and cancels from this phase.
 pre=['Z_POW q0 -0.5','Z_POW q2 -0.5','Z_POW q3 -1.0']
 tail=['Z_POW q0 0.5','Z_POW q2 0.5','Z_POW q3 1.0']
 fixes=[]
 for line in raw[last+3:]:
  cond=re.search(r' if b(\d+)',line)
  if cond and int(cond[1])in deadbits:continue
  op=line.split()[0];w=S.qs(line)
  # All correction uses of the original high constant are replaced before
  # that wire is temporarily repurposed as the mask7 helper.
  if op=='Z' and w==[65]:line='NEG'+line[line.index(' if '):]
  elif op=='CZ' and 65 in w:
   other=next(q for q in w if q!=65);line=f'Z q{other}'+line[line.index(' if '):]
  if line.startswith('NEG if '):fixes.extend(['PUSH_CONDITION'+line[3:],'NEG','POP_CONDITION'])
  else:fixes.append(rename(line,{92:65}))
  if line=='CCX q41 q44 q74':fixes.append('CX q74 q0')
  if line=='CCX q42 q44 q74':fixes.extend(['CCX q74 q60 q2','CX q74 q3'])
 phase=pre+body+tail+['X q65']+fixes+['X q65']
 # Restore the two parked address inputs from unchanged original H bits.
 restore=[f'HMR q{q} b{j+1}'for j,q in enumerate(word[:4])]
 restore+=['X q20','CX q56 q20','CCX q38 q19 q20','Z q20 if b326',
           'CX q60 q21','CCX q56 q20 q21','Z q21 if b327',
           'HMR q38 b5','HMR q56 b6','HMR q60 b7','HMR q65 b8']
 bridge=['CX q43 q44','CX q44 q0','CX q43 q0','HMR q43 b0','X q0','CZ q44 q0 if b0','X q0',
         'X q42','X q44','CCX q42 q44 q76','X q76','X q42','X q44',
         'CX q42 q1','HMR q42 b0','CX q44 q2','CZ q76 q1 if b0','HMR q44 b0','CZ q76 q2 if b0']
 new=phase+restore+bridge
 oldsig=phase_signature(old,initial);newsig=phase_signature(new,initial)
 assert oldsig[0]==newsig[0],('Endpoint mismatch',[q for q in range(len(initial))if oldsig[0][q]!=newsig[0][q]])
 assert oldsig[1]==newsig[1],'Clifford/T phase mismatch'
 assert oldsig[2]==newsig[2],'Fine phase feature mismatch'
 assert oldsig[3]==newsig[3],'Exported measurement phase mismatch'
 out=lines[:start]+new+lines[stop:]
 count=lambda ls:sum(l.startswith(('CCX ','CSWAP '))for l in ls)
 proof=dict(source_sha256=hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest(),start=start,stop=stop,old_ops=len(old),new_ops=len(new),old_toffolis=count(old),new_toffolis=count(new),conditional_clean_inputs=[[0,41],[2,42],[3,42]],constant_top_wire=65,all_legal_inputs=A.N,all_fine_phase_features_equal=True,exact_Clifford_T_phase_equal=True,all_endpoint_wires_equal=True,all_internal_HMR_phases_cancel=True,exported_HMR_phase_functions_equal=True,exported_bits=list(range(1,9))+[326,327],new_conditions='Only phase gates on independent HMR outcomes; borrowed inputs are never measured')
 return out,proof


def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,default=ROOT/'round5_phase/two_shift.logical.kmx');ap.add_argument('--output',type=Path,default=ROOT/'round5_phase/both_stream');ap.add_argument('--cap',type=int,default=67);ap.add_argument('--logical-only',action='store_true');args=ap.parse_args();os.chdir(ROOT)
 lines,proof=transform(args.input.read_text().splitlines());p=args.output;p.parent.mkdir(exist_ok=True,parents=True)
 p.with_suffix('.logical.kmx').write_text('\n'.join(lines)+'\n');p.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n');print('PROOF',proof,flush=True)
 if args.logical_only:return
 M.phase_cache_evict.transform=lambda l:(l,dict(extra_toffolis=0,reason='High pass has no cached product'))
 choose=M.S.choose;trade=M.carry_trade.transform
 M.S.choose=lambda l,g,cap:choose(l,g,args.cap)
 M.carry_trade.transform=lambda l,cap:trade(l,args.cap)
 M.carry_trade.C.hash=lambda value:value
 lines,memory=M.transform('\n'.join(lines)+'\n');raw=p.with_suffix('.raw.kmx');raw.write_text('\n'.join(lines)+'\n');p.with_suffix('.memory.json').write_text(json.dumps(memory,indent=2)+'\n')
 env=dict(os.environ);env['PYTHONPATH']=str(ROOT/'official/kickmix')
 subprocess.run([sys.executable,'-u',str(ROOT/'gate/exact_opt.py'),str(raw),str(p.with_suffix('.kmx')),'--simplify-zero','--decompose-swaps'],cwd=ROOT,env=env,check=True)
 c=km.Circuit.from_file(p.with_suffix('.kmb'));s=c.operation_statistics();report=dict(Q=c.num_qubits,static_toffolis=s.num_toffoli_like,T=s.num_t_like,fine_rotations=s.num_z_pow(min_clifford_hierarchy_level=4),sha256=hashlib.sha256(p.with_suffix('.kmb').read_bytes()).hexdigest())
 p.with_suffix('.build.json').write_text(json.dumps(report,indent=2)+'\n');print('BUILT',report,flush=True)

if __name__=='__main__':main()
