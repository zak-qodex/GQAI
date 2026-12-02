#!/usr/bin/env python3
"""Jointly restore selected final addresses and the split-overlap seed.

Two address helpers are erased before either output is created, preserving
peak workspace. Fresh logical names and a final interface permutation avoid
extra transfer wires or measurements in the compiled physical circuit.
"""
from pathlib import Path
import argparse,gzip,hashlib,json,re,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True;sys.path.insert(0,str(ROOT/'round7_arithmetic'))
import address_inplace_physical as I
from park_sparse_pair63 import simulate
import stage_address_multi as M
S,P,B,km=M.S,I.P,I.B,I.km

def sha(lines):return hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest()
def remap(line,mapping):return re.sub(r'\bq(\d+)\b',lambda m:'q'+str(mapping.get(int(m[1]),int(m[1]))),line)
def context(canonical):
 cert,mapping,_=S.context()
 frame=[f'CX q{s["cx"][0]} q{s["cx"][1]}'for s in cert['decode_steps']if'cx'in s]
 repairs=[f'Z q{q} if b{331+q-14}'for q in range(14,22)]
 helpers=list(reversed(cert['helpers']))
 old=S.physical_products(cert,mapping)+frame+repairs+sum((S.helper_erase(h,mapping)for h in helpers),[])
 hits=[i for i in range(len(canonical)-len(old)+1)if canonical[i:i+len(old)]==old]
 assert len(hits)==1
 start=hits[0];end=start+len(old)
 hmrs=canonical[end:end+20];assert [l.split()[2]for l in hmrs]==[f'b{i}'for i in range(33,53)]
 return cert,mapping,frame,repairs,helpers,start,end,hmrs

def locate(lines,canonical,oldstart,old_body_toffolis):
 hmrs={int(l.split()[2][1:]):i for i,l in enumerate(lines)if l.startswith('HMR ')and re.fullmatch(r'b(?:3[3-9]|4[0-9]|5[0-2])',l.split()[2])}
 assert set(hmrs)==set(range(33,53));stop=max(hmrs.values())+1
 xs=np.unique(np.r_[np.arange(1,257,dtype=np.uint32),np.random.default_rng(172749).integers(1,P.N+1,768,dtype=np.uint32)])
 full=(1<<len(xs))-1
 state=I.initial(canonical,xs);stack=[]
 for line in canonical[:oldstart]:I.small_step(state,line,full,stack)
 assert not stack;state[71]=0;signature=sorted(v for v in state if v)
 actual=I.initial(lines,xs);stack=[];found=[]
 for i,line in enumerate(lines[:stop]):
  if i>=stop-7000 and not stack and sorted(v for v in actual if v)==signature:
   if sum(s.startswith('CCX ')for s in lines[i:stop])==old_body_toffolis:found.append(i)
  I.small_step(actual,line,full,stack)
 assert not stack and found,('No exact address/seed interface',oldstart,stop)
 return found[0],stop,hmrs,found

def transform(lines,canonical,choice,old_total=63):
 cert,lmap,frame,repairs,helpers,cs,ce,chmrs=context(canonical)
 addresses=choice['postponed_addresses'];first=len(M.subset(cert,addresses)['joint_products'])
 assert first==choice['first_products']
 new_total=3+first+choice['form']['toffolis']
 start,stop,hmrs,candidates=locate(lines,canonical,cs,old_total-3)
 expected=I.full_at(canonical,cs);carry=expected[71];expected[71]=0
 entry=I.full_at(lines,start)
 oldstate,oldphase=simulate(entry,lines[start:stop])
 old_expected,_=S.run_phase(expected,canonical[cs:ce]+chmrs)
 mapping={}
 for q in sorted(set(lmap.values())|{39}):
  hits=[p for p,v in enumerate(entry)if v==expected[q]]
  assert len(hits)==1,('Input mapping',q,hits);mapping[q]=hits[0]
 outmap={}
 for q in list(range(14,22))+[71]:
  value=carry if q==71 else old_expected[q]
  hits=[p for p,v in enumerate(oldstate)if v==value]
  assert len(hits)==1,('Output mapping',q,hits);outmap[q]=hits[0]
 hmr_start=min(hmrs.values());physical_carry=outmap[71]
 zreads=[(i,l)for i,l in enumerate(lines[start:hmr_start],start)if re.fullmatch(rf'Z q{physical_carry} if b\d+',l)]
 assert len(zreads)==1,zreads
 parkbit=int(zreads[0][1].split()[-1][1:])
 parkuses=[(i,l)for i,l in enumerate(lines)if re.search(rf'\bb{parkbit}\b',l)]
 assert len(parkuses)==2 and parkuses[0][0]<start and parkuses[0][1].startswith('HMR ') and parkuses[1]==zreads[0]
 parkstate=I.full_at(lines,parkuses[0][0]);assert parkstate[B.qs(parkuses[0][1])[0]]==carry
 highest=max(B.qs('\n'.join(lines)));fresh={q:highest+1+j for j,q in enumerate(list(range(14,22))+[71])};mapping.update(fresh)
 activebits={b for b in range(331,339)if any(re.search(rf'\bb{b}\b',l)for l in lines)}
 body=S.physical_products(M.subset(cert,addresses),lmap)
 for helper in choice['retired_helpers']:
  h=next(h for h in helpers if lmap[h['target']]==helper);body+=S.helper_erase(h,lmap)
 body+=S.J.gates(choice['form'])+['CX q39 q71']+frame
 body +=[l for l in repairs if int(l.split()[-1][1:])in activebits]
 remaining=next(h for h in helpers if lmap[h['target']]==choice['remaining_helper'])
 body+=S.helper_erase(remaining,lmap)+[f'Z q71 if b{parkbit}']+chmrs
 body=[remap(l,mapping)for l in body]
 n=1+max(B.qs('\n'.join(body)));entry=entry+[0]*max(0,n-len(entry))
 actual,phase=simulate(entry,body)
 target=oldstate+[0]*max(0,n-len(oldstate))
 for q,p in outmap.items():target[fresh[q]]=target[p];target[p]=0
 assert actual==target,('Endpoint',[(q,(a^b).bit_count())for q,(a,b)in enumerate(zip(actual,target))if a!=b])
 assert phase==oldphase,('Independent phase',[(k,(phase.get(k,0)^oldphase.get(k,0)).bit_count())for k in set(phase)|set(oldphase)if phase.get(k)!=oldphase.get(k)])
 assert P.next_write_before_read(lines,stop,'339')
 suffixmap={p:fresh[q]for q,p in outmap.items()}
 out=lines[:start]+body+[remap(l,suffixmap)for l in lines[stop:]]
 out +=[f'SWAP q{p} q{fresh[q]}'for q,p in outmap.items()]
 oldc=km.Circuit('\n'.join(lines)+'\n');newc=km.Circuit('\n'.join(out)+'\n')
 assert newc.operation_statistics().num_toffoli_like==oldc.operation_statistics().num_toffoli_like+new_total-old_total
 counts=B.live_count(out);assert max(counts)<=63,max(counts)
 colored,allocation=B.recolor(out)
 proof=dict(status='EXACT_FULL_DOMAIN_PASS',full_domain_inputs=P.N,start=start,stop=stop,canonical_address_start=cs,
  sampled_interface_candidates=candidates,input_mapping=mapping,old_output_mapping=outmap,fresh_logical_outputs=fresh,
  retired_helpers=choice['retired_helpers'],remaining_helper=choice['remaining_helper'],parked_carry_bit=parkbit,
  retained_address_repair_bits=sorted(activebits),all_component_endpoints_equal_under_output_permutation=True,
  all_independent_measurement_phase_coefficients_equal=True,parked_measurement_parent_equals_restored_carry=True,
  helper339_dead_before_next_overwrite=True,no_new_measurements=True,
  old_address_plus_seed_toffolis=old_total,new_address_plus_seed_toffolis=new_total,postponed_addresses=addresses,
  old_static_toffolis=oldc.operation_statistics().num_toffoli_like,new_static_toffolis=newc.operation_statistics().num_toffoli_like,
  Q=allocation['Q'],peak_before_recolor=max(counts),source_sha256=sha(lines),output_sha256=sha(colored))
 return colored,proof

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
 p.add_argument('--canonical',type=Path,default=ROOT/'build/joint.logical.kmx');p.add_argument('--certificate',type=Path,required=True)
 p.add_argument('--old-total',type=int,default=63)
 a=p.parse_args();choice=json.loads(a.certificate.read_text());out,proof=transform(a.input.read_text().splitlines(),a.canonical.read_text().splitlines(),choice,a.old_total)
 text='\n'.join(out)+'\n';a.output.with_suffix('.kmx').write_text(text);c=km.Circuit(text);c.to_file(a.output.with_suffix('.kmb'),format='kmb')
 proof.update(kmb_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest(),certificate_sha256=hashlib.sha256(a.certificate.read_bytes()).hexdigest(),
  T=c.operation_statistics().num_t_like,fine=c.operation_statistics().num_z_pow(min_clifford_hierarchy_level=4))
 a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n');print(json.dumps(proof,indent=2),flush=True)
if __name__=='__main__':main()
