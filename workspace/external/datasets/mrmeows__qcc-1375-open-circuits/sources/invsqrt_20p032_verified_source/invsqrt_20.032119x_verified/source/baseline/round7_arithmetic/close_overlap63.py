#!/usr/bin/env python3
"""Compose certified curvature aliases in a compiled physical circuit.

Boundaries are located by sampled function multisets, then all formula
controls, endpoint states, retained measurement phases and removed random
phase obligations are proved on every one of3,133,452 legal inputs.
The supplied certificates determine all gates; no synthesis is performed.
"""
from pathlib import Path
import argparse,collections,gzip,hashlib,json,re,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path.insert(0,str(ROOT/'round7_arithmetic'))
import address_inplace_physical as I
from park_sparse_pair63 import simulate
import stage_address as S
P,B,km=I.P,I.B,I.km
REF=ROOT/'round7_arithmetic/l7_pool39_park44_42_cap63.raw.kmx.gz'
REFHASH='0371487da997749b9952fdd3bca4a4b3d937ad01187589d53f0dde808aa55aa1'

def sha(lines):return hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest()
def remap(line,mapping):return re.sub(r'\bq(\d+)\b',lambda m:'q'+str(mapping.get(int(m[1]),int(m[1]))),line)
def certificates():
 out=[]
 for name in ['long','leaf']:
  c=json.loads((ROOT/f'round7_phase/pool39_{name}.certificate.json').read_text());out.append(c)
 form=dict(target=19,products=[[[17,48,49,52,56,60],[20,40,49,52,60]],[[40,48,56],[49,52,56,60]]],linear=[-1,17,21,35,48,49,60])
 out.append(dict(which='short2',source_sha256=REFHASH,start=19315,stop=19326,in_place_target=19,original_target=18,
  removed_classical_bit=336,old_toffolis=1,extra_toffolis=1,gates=S.L.gates(form)+['HMR q35 b337']))
 return out

def locate(lines,reference,cert):
 bit=cert['removed_classical_bit'];end=next(i for i,l in enumerate(lines)if re.fullmatch(rf'HMR q\d+ b{bit}',l))+1
 xs=np.unique(np.r_[np.arange(1,257,dtype=np.uint32),np.random.default_rng(716329).integers(1,P.N+1,768,dtype=np.uint32)])
 full=(1<<len(xs))-1
 ref=I.initial(reference,xs);stack=[]
 for line in reference[:cert['start']]:I.small_step(ref,line,full,stack)
 assert not stack
 signature=sorted(v for v in ref if v)
 current=I.initial(lines,xs);stack=[];matches=[]
 for i,line in enumerate(lines[:end]):
  if i>max(0,end-2000) and not stack and sorted(v for v in current if v)==signature:
   tc=sum(s.startswith('CCX ')for s in lines[i:end])
   if tc==cert['old_toffolis']:matches.append(i)
  I.small_step(current,line,full,stack)
 assert not stack and matches,('No sampled exact interface',cert['which'],end)
 return matches[0],end,matches

def apply_alias(lines,reference,cert):
 assert cert['source_sha256']==REFHASH
 start,stop,candidates=locate(lines,reference,cert)
 ref=I.full_at(reference,cert['start']);entry=I.full_at(lines,start)
 mapping={}
 for q in sorted(set(B.qs('\n'.join(cert['gates'])))):
  matches=[p for p,v in enumerate(entry)if v==ref[q]]
  assert len(matches)==1,('Ambiguous full-domain control',cert['which'],q,matches)
  mapping[q]=matches[0]
 parent=mapping[cert['in_place_target']]
 bit=cert['removed_classical_bit'];assert lines[stop-1]==f'HMR q{parent} b{bit}'
 oldstate,oldphase=simulate(entry,lines[start:stop])
 refafter,_=simulate(ref,reference[cert['start']:cert['stop']+1])
 targetvalue=refafter[cert['original_target']]
 targets=[q for q,v in enumerate(oldstate)if v==targetvalue]
 assert len(targets)==1,(cert['which'],'output',targets)
 target=targets[0];mapping[cert['original_target']]=target
 assert entry[target]==0 and parent!=target
 gates=[remap(l,mapping)for l in cert['gates']]
 newstate,newphase=simulate(entry,gates)
 expected=oldstate[:];expected[parent],expected[target]=oldstate[target],0
 assert newstate==expected,(cert['which'],'endpoint',[(q,(a^b).bit_count())for q,(a,b)in enumerate(zip(newstate,expected))if a!=b])
 expectedphase=dict(oldphase);removed=expectedphase.pop(f'b{bit}:0');assert removed==entry[parent]
 assert newphase==expectedphase,(cert['which'],'measurement phase')
 uses=[(i,l)for i,l in enumerate(lines)if re.search(rf'\bb{bit}\b',l)]
 assert len(uses)==2 and uses[0]==(stop-1,f'HMR q{parent} b{bit}'),uses
 repair,fix=uses[1];assert re.fullmatch(rf'Z q\d+ if b{bit}',fix)
 state=I.full_at(lines,repair);assert state[B.qs(fix)[0]]==entry[parent]
 swap={parent:target,target:parent}
 out=lines[:start]+gates+[remap(l,swap)for i,l in enumerate(lines[stop:],stop)if i!=repair]
 out.append(f'SWAP q{parent} q{target}')
 assert not any(re.search(rf'\bb{bit}\b',l)for l in out)
 assert sum(l.startswith('CCX ')for l in gates)-sum(l.startswith('CCX ')for l in lines[start:stop])==cert['extra_toffolis']
 proof=dict(status='EXACT_FULL_DOMAIN_PASS',which=cert['which'],full_domain_inputs=P.N,start=start,stop=stop,
  reference_block=[cert['start'],cert['stop']+1],sampled_boundary_candidates=candidates,physical_mapping=mapping,
  in_place_target=parent,original_target=target,removed_classical_bit=bit,removed_repair_index=repair,
  all_endpoint_wires_equal_after_role_swap=True,retained_measurement_phase_identical=True,
  removed_measurement_and_sole_repair_cancel=True,no_new_measurements=True,
  extra_unconditional_toffolis=cert['extra_toffolis'],source_sha256=sha(lines),output_sha256=sha(out))
 print('ALIAS',json.dumps({k:v for k,v in proof.items()if k not in ['physical_mapping','sampled_boundary_candidates']}),flush=True)
 return out,proof

def apply_carry(lines,reference):
 ref=I.full_at(reference,19344)
 anchor=next(i for i,l in enumerate(lines)if re.fullmatch(r'HMR q\d+ b337',l))
 matches=[]
 for i in range(anchor,min(anchor+350,len(lines)-3)):
  p=[l.split()for l in lines[i:i+4]]
  if [s[0]for s in p]!=['CCX','CX','HMR','CZ']:continue
  a,b,g=B.qs(lines[i]);gg,t=B.qs(lines[i+1])
  if gg!=g or p[2]!=['HMR',f'q{g}','b0'] or lines[i+3]!=f'CZ q{a} q{b} if b0':continue
  entry=I.full_at(lines,i)
  if {entry[a],entry[b]}!={ref[19],ref[47]} or entry[t]!=ref[49]:continue
  assert entry[g]==0
  matches.append((i,a,b,g,t,entry))
 assert len(matches)==1,[(m[0],m[1:5])for m in matches]
 i,a,b,g,t,entry=matches[0];start=i-1 if lines[i-1]==f'R q{g}'else i;stop=i+4
 first=next((j,l)for j,l in enumerate(lines[stop:],stop)if 'b0'in l.split())
 assert first[1].startswith('HMR ')and first[1].split()[2]=='b0'
 # Require the replacement overwrite to be unconditional and depth zero.
 depth=0
 for line in lines[:first[0]]:
  if line.startswith('PUSH_CONDITION'):depth+=1
  elif line=='POP_CONDITION':depth-=1
 assert depth==0 and ' if 'not in first[1]
 oldstate,phase=simulate(entry,lines[start:stop]);new=[f'CCX q{a} q{b} q{t}'];newstate,newphase=simulate(entry,new)
 assert oldstate==newstate and phase==newphase=={}
 out=lines[:start]+new+lines[stop:]
 proof=dict(status='EXACT_FULL_DOMAIN_PASS',full_domain_inputs=P.N,start=start,stop=stop,old_gates=lines[start:stop],new_gates=new,
  removed_measurement_phase_coefficient_zero=True,removed_random_bit_overwritten_at=first[0],overwrite_unconditional_depth_zero=True,
  all_endpoints_equal=True,extra_toffolis=0,source_sha256=sha(lines),output_sha256=sha(out))
 print('CARRY',json.dumps(proof),flush=True);return out,proof

def transform(lines):
 reference=gzip.decompress(REF.read_bytes()).decode().splitlines();assert sha(reference)==REFHASH
 source_sha=sha(lines);records=[];oldc=km.Circuit('\n'.join(lines)+'\n')
 for cert in certificates():lines,proof=apply_alias(lines,reference,cert);records.append(proof)
 lines,proof=apply_carry(lines,reference);records.append(proof)
 counts=B.live_count(lines);intervals=[];start=None
 for i,n in enumerate(counts+[0]):
  if n>63 and start is None:start=i
  elif n<=63 and start is not None:intervals.append([start,i,max(counts[start:i])]);start=None
 colored,allocation=B.recolor(lines);newc=km.Circuit('\n'.join(colored)+'\n')
 assert newc.operation_statistics().num_toffoli_like==oldc.operation_statistics().num_toffoli_like+3
 return colored,dict(status='EXACT_FULL_DOMAIN_PASS',full_domain_inputs=P.N,records=records,source_sha256=source_sha,
  output_sha256=sha(colored),Q=allocation['Q'],remaining_intervals_above63=intervals,
  old_static_toffolis=oldc.operation_statistics().num_toffoli_like,new_static_toffolis=newc.operation_statistics().num_toffoli_like,
  extra_unconditional_toffolis=3,no_new_measurements=True)

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
 a=p.parse_args();lines,proof=transform(a.input.read_text().splitlines());text='\n'.join(lines)+'\n'
 a.output.with_suffix('.kmx').write_text(text);c=km.Circuit(text);c.to_file(a.output.with_suffix('.kmb'),format='kmb')
 proof.update(kmb_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest(),T=c.operation_statistics().num_t_like,
  fine=c.operation_statistics().num_z_pow(min_clifford_hierarchy_level=4))
 a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n');print('RESULT',json.dumps(proof),flush=True)
if __name__=='__main__':main()
