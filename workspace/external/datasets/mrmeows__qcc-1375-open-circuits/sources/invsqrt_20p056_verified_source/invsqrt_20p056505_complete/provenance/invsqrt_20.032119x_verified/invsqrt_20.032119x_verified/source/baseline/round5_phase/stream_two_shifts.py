#!/usr/bin/env python3
"""Stream both low exponent shifts through four phase-read buffers.

The old phase stage has two shift2 padding bits and two shift1 read buffers.
This stage instead uses two shift2 delay bits, one shift1 delay bit, and one
read bit. Every HMR repair is diagonal and conditioned only on independent
X-measurement outcomes. No angle is changed.
"""
from pathlib import Path
import argparse, hashlib, json, os, re, subprocess, sys
ROOT=Path(__file__).resolve().parents[1]
for d in ['official/kickmix','radical_phase','radical_linear','radical_newton','round3_memory','qubit']:
 sys.path.insert(0,str(ROOT/d))
import address_probe as A
from address_park import outer_runs
import kickmix as km
import memory67_relaxed as M


def qs(line):return list(map(int,re.findall(r'\bq(\d+)\b',line)))


def xor(*polys):
 out=set()
 for p in polys:out.symmetric_difference_update(p)
 return out


def mul(a,b):
 out=set()
 for fa,wa in a:
  for fb,wb in b:
   assert wa==-1 or wb==-1 or wa==wb,(wa,wb)
   out.symmetric_difference_update({(fa|fb,max(wa,wb))})
 return out


def make_stage(word,flags,scratch,angles,firstbit):
 """Generate the stage, recording its exact symbolic HMR functions."""
 d20,d21,delay1,read=scratch
 q={w:{(0,j)} for j,w in enumerate(word)}
 q.update({f:{(1<<j,-1)} for j,f in enumerate(flags)})
 q.update({w:set() for w in scratch})
 out=[];measure=[];features=[];nextbit=firstbit
 def gate(op,*w):
  out.append(op+' '+' '.join('q'+str(x)for x in w))
  if op=='X':q[w[0]]=xor(q[w[0]],{(0,-1)})
  elif op=='CX':q[w[1]]=xor(q[w[1]],q[w[0]])
  elif op=='CCX':q[w[2]]=xor(q[w[2]],mul(q[w[0]],q[w[1]]))
  elif op=='CSWAP':
   f,a,b=w;z=mul(q[f],xor(q[a],q[b]));q[a]=xor(q[a],z);q[b]=xor(q[b],z)
  else:raise AssertionError(op)
 def hmr(w):
  nonlocal nextbit
  out.append(f'HMR q{w} b{nextbit}');measure.append((nextbit,q[w]));q[w]=set();nextbit+=1
 for j,angle in enumerate(angles):
  assert not q[read]
  cur=word[j] if j<len(word) else None
  if cur is not None:gate('CX',cur,read)
  terms=[]
  for f,d in zip(flags[2:],(4,8)):
   ins=[word[k] for k in (j,j-d) if 0<=k<len(word)]
   if ins:terms.append((f,ins))
  if len(terms)==2 and terms[0][1]==terms[1][1]:
   f,g=terms[0][0],terms[1][0];ins=terms[0][1]
   assert len(ins)==1
   gate('CX',f,g);gate('CCX',g,ins[0],read);gate('CX',f,g)
  else:
   for f,ins in terms:
    if len(ins)==2:gate('CX',ins[0],ins[1])
    gate('CCX',f,ins[-1],read)
    if len(ins)==2:gate('CX',ins[0],ins[1])
  gate('CSWAP',flags[1],read,[d20,d21][j&1])
  gate('CSWAP',flags[0],read,delay1)
  features.append(set(q[read]));out.append(f'Z_POW q{read} {angle}');hmr(read)
 # These delay residues vanish on every allowed exponent0..10. Keeping
 # explicit HMRs closes their lifetimes; their zero-function phases need no
 # correction on the legal domain.
 for w in [d20,d21,delay1]:hmr(w)
 # A flag monomial with integer mask>10 vanishes on all exponent0..10.
 # All remaining nonconstant word coefficients use masks0..10.
 fixes={m:[] for m in range(11)}
 for bit,poly in measure:
  for mask,j in poly:
   if mask>10:continue
   assert j>=0,(mask,j)
   fixes[mask].append((bit,word[j]))
 for mask in [0,1,2,4,8]:
  for bit,w in sorted(fixes[mask]):
   out.append(f'Z q{w} if b{bit}' if mask==0 else f'CZ q{flags[mask.bit_length()-1]} q{w} if b{bit}')
 helpers={}
 # Cache f0*f1 while its triple product f0*f1*f2 is used. The other
 # products are independent and reuse the same clean workspace.
 def compute(mask,w):
  nonlocal nextbit
  if mask==3:a,b=flags[0],flags[1]
  elif mask==7:a,b=helpers[3],flags[2]
  else:
   inds=[i for i in range(4)if mask>>i&1];assert len(inds)==2
   a,b=[flags[i]for i in inds]
  out.append(f'CCX q{a} q{b} q{w}');helpers[mask]=w
  for bit,target in sorted(fixes[mask]):out.append(f'CZ q{w} q{target} if b{bit}')
  return a,b
 def erase(mask,a,b):
  nonlocal nextbit
  w=helpers.pop(mask);out.extend([f'HMR q{w} b{nextbit}',f'CZ q{a} q{b} if b{nextbit}']);nextbit+=1
 a,b=compute(3,read);c,d=compute(7,delay1);erase(7,c,d);erase(3,a,b)
 for mask in [5,6,9,10]:
  a,b=compute(mask,read);erase(mask,a,b)
 return out,dict(measurement_count=nextbit-firstbit,helper_products=6,
  symbolic_features=[sorted(p) for p in features],nonzero_repair_terms={str(k):len(v)for k,v in fixes.items()},scratch=list(scratch),flags=list(flags),word=list(word))


def symbolic_check(old,new,word,flags,scratch):
 """All word assignments and all HMR outcomes, for each legal exponent."""
 maskword=(1<<len(word))-1;constant=1<<len(word)
 def run(lines,e,repairs):
  state={w:1<<i for i,w in enumerate(word)}
  state.update({f:constant if e>>i&1 else 0 for i,f in enumerate(flags)})
  state.update({w:0 for w in scratch})
  outcomes={};phase={};features=[]
  def product(a,b):
   if a in (0,constant):return b if a else 0
   if b in (0,constant):return a if b else 0
   if a==b:return a
   raise AssertionError(('Nonlinear word product',a,b))
  def correction(bits,value):
   for b in bits:phase[b]=phase.get(b,0)^value
  stack=[]
  for line in lines:
   op=line.split()[0];w=qs(line)
   cond=re.search(r' if b(\d+)',line)
   if op=='PUSH_CONDITION':stack.append(int(cond[1]));continue
   if op=='POP_CONDITION':stack.pop();continue
   if op=='HMR':
    b=int(re.search(r'\bb(\d+)\b',line)[1]);outcomes[b]={b}
    if repairs:correction({b},state[w[0]])
    state[w[0]]=0
   elif op=='X':state[w[0]]^=constant
   elif op=='CX':state[w[1]]^=state[w[0]]
   elif op=='CCX':state[w[2]]^=product(state[w[0]],state[w[1]])
   elif op=='CSWAP':
    z=product(state[w[0]],state[w[1]]^state[w[2]]);state[w[1]]^=z;state[w[2]]^=z
   elif op=='Z_POW':features.append((line.split()[2],state[w[0]]))
   elif op in ['Z','CZ','NEG']:
    if not repairs:continue
    bit=int(cond[1])if cond else(stack[-1]if stack else None)
    assert bit is not None,line
    v=constant if op=='NEG'else(state[w[0]]if op=='Z'else product(state[w[0]],state[w[1]]))
    correction(outcomes[bit],v)
   elif op=='BIT_INVERT':
    if not repairs:continue
    bits=list(map(int,re.findall(r'\bb(\d+)\b',line)));a,b=bits;outcomes[a]^=outcomes[b]
   elif op=='R':assert state.get(w[0],0)==0;state[w[0]]=0
   else:raise AssertionError(line)
  assert not stack
  return state,features,{b:v for b,v in phase.items()if v}
 for e in range(11):
  original,oldfeatures,_=run(old,e,False)
  actual,newfeatures,residual=run(new,e,True)
  assert oldfeatures==newfeatures,('rotation feature mismatch',e)
  assert original==actual,('basis mismatch',e,[(q,original[q],actual[q])for q in original if original[q]!=actual[q]])
  assert not residual,('measurement phase mismatch',e,residual)
 return dict(status='PASS',method='Exact linear word polynomial simulation for every exponent and independent HMR outcome',legal_exponents=list(range(11)),independent_word_bits=len(word),word_assignments_per_exponent=1<<len(word),all_rotation_features_equal=True,all_output_wires_equal=True,all_measurement_phase_coefficients_zero=True)


def transform(lines):
 start=lines.index('CCX q64 q58 q69');stop=lines.index('CZ q64 q58 if b0',start)+1
 old=lines[start:stop];angles=[l.split()[2]for l in old if l.startswith('Z_POW ')];assert len(angles)==29
 word=outer_runs(lines)[0][2][1:];flags=[41,64,60,65];scratch=[69,73,75,74]
 firstbit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))
 new,meta=make_stage(word,flags,scratch,angles,firstbit)
 proof=symbolic_check(old,new,word,flags,scratch)
 state=A.states_at(lines,start);full=(1<<A.N)-1
 assert all(state[q]==0 for q in scratch)
 invalid=0
 for exponent in range(11,16):
  selected=full
  for i,f in enumerate(flags):selected &= state[f]if exponent>>i&1 else full^state[f]
  invalid |= selected
 assert invalid==0,'Illegal exponent in actual source'
 out=lines[:start]+new+lines[stop:]
 count=lambda ls:sum(l.startswith(('CCX ','CSWAP '))for l in ls)
 meta.update(source_phase_start=start,source_phase_end=stop,old_ops=len(old),new_ops=len(new),old_toffolis=count(old),new_toffolis=count(new),toffoli_saving=count(old)-count(new),full_domain_exponent_and_zero_scratch_verified=A.N,symbolic_proof=proof,new_conditions='Only Z/CZ phase corrections controlled by independent HMR outcomes',source_sha256=hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest())
 return out,meta


def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,default=ROOT/'round4_root/shared51_late20_build/phasepark.logical.kmx');ap.add_argument('--output',type=Path,default=ROOT/'round5_phase/two_shift');ap.add_argument('--logical-only',action='store_true');args=ap.parse_args();os.chdir(ROOT)
 source=args.input.read_text().splitlines();lines,proof=transform(source);p=args.output;p.parent.mkdir(parents=True,exist_ok=True)
 p.with_suffix('.logical.kmx').write_text('\n'.join(lines)+'\n');p.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n')
 print(json.dumps({k:v for k,v in proof.items()if k not in ['symbolic_features']},indent=2),flush=True)
 if args.logical_only:return
 lines,memory=M.transform('\n'.join(lines)+'\n');raw=p.with_suffix('.raw.kmx');raw.write_text('\n'.join(lines)+'\n')
 p.with_suffix('.memory.json').write_text(json.dumps(memory,indent=2)+'\n')
 env=dict(os.environ);env['PYTHONPATH']=str(ROOT/'official/kickmix')
 subprocess.run([sys.executable,'-u',str(ROOT/'gate/exact_opt.py'),str(raw),str(p.with_suffix('.kmx')),'--simplify-zero','--decompose-swaps'],cwd=ROOT,env=env,check=True)
 c=km.Circuit.from_file(p.with_suffix('.kmb'));s=c.operation_statistics();report=dict(Q=c.num_qubits,static_toffolis=s.num_toffoli_like,T=s.num_t_like,fine_rotations=s.num_z_pow(min_clifford_hierarchy_level=4),circuit_sha256=hashlib.sha256(p.with_suffix('.kmb').read_bytes()).hexdigest(),phase_stage_saving=proof['toffoli_saving'])
 p.with_suffix('.build.json').write_text(json.dumps(report,indent=2)+'\n');print('BUILT',report,flush=True)

if __name__=='__main__':main()
