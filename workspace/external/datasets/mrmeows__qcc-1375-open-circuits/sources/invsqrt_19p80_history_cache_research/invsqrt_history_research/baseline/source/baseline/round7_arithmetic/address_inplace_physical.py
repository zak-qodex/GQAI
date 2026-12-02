#!/usr/bin/env python3
"""Apply the59T address conversion to an allocated/cached circuit.

The region is located by exact functions, not by physical wire numbers.
Fresh logical output names prevent reuse collisions. Once all coefficient
measurements finish, CNOT/HMR/Z transfers return outputs to the unchanged
physical interface; all their independent phases cancel identically.
"""
from pathlib import Path
import argparse,collections,gzip,hashlib,json,re,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path[:0]=[str(ROOT/d)for d in ['round7_arithmetic','round6_root','radical_norm','official/kickmix']]
import address_inplace as A
from park_sparse_pair63 import simulate
P,B,S,M=A.P,A.B,A.S,A.M
import kickmix as km


def initial(lines,xs):
 q=[0]*(1+max(B.qs('\n'.join(lines))))
 for i in range(22):q[i]=int.from_bytes(np.packbits(((xs>>i)&1).astype(np.uint8),bitorder='little').tobytes(),'little')
 return q

def small_step(q,line,full,stack):
 p=line.split();op=p[0];w=B.qs(line)
 if op=='X':q[w[0]]^=full
 elif op=='CX':q[w[1]]^=q[w[0]]
 elif op=='CCX':q[w[2]]^=q[w[0]]&q[w[1]]
 elif op=='CSWAP':
  d=q[w[0]]&(q[w[1]]^q[w[2]]);q[w[1]]^=d;q[w[2]]^=d
 elif op=='SWAP':q[w[0]],q[w[1]]=q[w[1]],q[w[0]]
 elif op in ['HMR','R']:
  if op=='R':assert not q[w[0]],line
  q[w[0]]=0
 elif op=='PUSH_CONDITION':stack.append(q[:])
 elif op=='POP_CONDITION':assert stack.pop()==q

def full_at(lines, stop):
 xs=np.arange(1,P.N+1,dtype=np.uint32);state=initial(lines,xs);stack=[]
 for line in lines[:stop]:
  op=line.split()[0]
  if op=='PUSH_CONDITION':stack.append(state[:])
  elif op=='POP_CONDITION':assert stack.pop()==state
  else:P.basis_step(state,line)
 assert not stack
 return state

def new_body(certificate):
 cert,mapping,_=S.context();r=certificate['chosen'];c=r['coeffwire'];addr=r['alias_addr'];final=r['final']
 out=S.physical_products(M.subset(cert,[addr,final]),mapping)+S.J.gates(r['alias_decoder'])
 out+=A.phased(r['phase_repair'],r['helper'])+S.J.gates(r['final_decoder'])
 frame=[f'CX q{s["cx"][0]} q{s["cx"][1]}'for s in cert['decode_steps']if'cx'in s]
 repairs=[f'Z q{q} if b{331+q-14}'for q in range(14,22)]
 out+=A.rename(frame+repairs,addr,c)
 for item in certificate['remaining_helper_repairs']:out+=A.phased(item['relation'],item['helper'])
 return out

def locate(lines,canonical,oldstage):
 cert,mapping,_=S.context();pattern=A.stage_body(cert,mapping,oldstage)
 hits=[i for i in range(len(canonical)-len(pattern)+1)if canonical[i:i+len(pattern)]==pattern]
 assert len(hits)==1
 oldstart=hits[0];oldend=oldstart+len(pattern)
 coeff_hmrs=canonical[oldend:oldend+20]
 assert len(coeff_hmrs)==20 and all(s.startswith('HMR ')for s in coeff_hmrs)
 assert [int(s.split()[2][1:])for s in coeff_hmrs]==list(range(33,53))
 hmrs={int(s.split()[2][1:]):i for i,s in enumerate(lines)if s.startswith('HMR ') and 33<=int(s.split()[2][1:])<=52}
 assert set(hmrs)==set(range(33,53))
 stop=max(hmrs.values())+1
 xs=np.unique(np.r_[np.arange(1,513,dtype=np.uint32),np.random.default_rng(763599).integers(1,P.N+1,768,dtype=np.uint32)])
 full=(1<<len(xs))-1
 old=initial(canonical,xs);stack=[]
 for line in canonical[:oldstart]:small_step(old,line,full,stack)
 assert not stack
 signature=sorted(v for v in old if v)
 state=initial(lines,xs);stack=[];found=[]
 for i,line in enumerate(lines[:stop]):
  if i>=min(hmrs.values())-6000 and not stack and sorted(v for v in state if v)==signature:found.append(i)
  small_step(state,line,full,stack)
 assert not stack
 assert found,('No exact sampled interface',oldstart,stop)
 # All initial zero-output CNOTs may leave the signature unchanged. Use the
 # earliest matching checkpoint and certify the complete region afterward.
 start=found[0]
 expected=full_at(canonical,oldstart)
 entry=full_at(lines,start)
 input_map={}
 controls=sorted(set(mapping.values()))
 for q in controls:
  matches=[p for p,v in enumerate(entry)if v==expected[q]]
  assert len(matches)==1,(q,matches)
  input_map[q]=matches[0]
 outstate,oldphase=simulate(entry,lines[start:stop])
 old_expected,expected_phase=S.run_phase(expected,pattern+coeff_hmrs)
 output_map={}
 for q in range(14,22):
  matches=[p for p,v in enumerate(outstate)if v==old_expected[q]]
  assert len(matches)==1,(q,matches)
  output_map[q]=matches[0]
 assert sorted(v for v in outstate if v)==sorted(v for v in old_expected if v)
 for s in coeff_hmrs:
  q,bit=int(s.split()[1][1:]),int(s.split()[2][1:])
  assert lines[hmrs[bit]]==f'HMR q{input_map[q]} b{bit}'
 return start,stop,entry,input_map,output_map,coeff_hmrs,oldphase,found

def transform(lines,certificate,canonical,oldstage):
 assert hashlib.sha256(S.REPORT.read_bytes()).hexdigest()==certificate['source_joint_report_sha256']
 start,stop,entry,mapping,outmap,hmrs,oldphase,candidates=locate(lines,canonical,oldstage)
 r=certificate['chosen'];c=r['coeffwire'];addr=r['alias_addr'];pc=mapping[c]
 highest=max(B.qs('\n'.join(lines)));fresh={q:highest+1+j for j,q in enumerate(range(14,22))if q!=addr}
 mapping.update(fresh)
 body=[re.sub(r'\bq(\d+)\b',lambda m:'q'+str(mapping[int(m[1])]),l)for l in new_body(certificate)]
 bit=next(int(s.split()[2][1:])for s in hmrs if s.startswith(f'HMR q{c} '))
 removed,audit=A.audit_removed_measurement(lines,start,entry,pc,bit)
 for line in hmrs:
  q=int(line.split()[1][1:]);b=int(line.split()[2][1:])
  if q!=c:body.append(f'HMR q{mapping[q]} b{b}')
 freshbit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))
 transfers=[]
 for q in [addr]+[q for q in range(14,22)if q!=addr]:
  source=pc if q==addr else fresh[q];target=outmap[q]
  if source==target:continue
  b=freshbit+len(transfers)
  body += [f'CX q{source} q{target}',f'HMR q{source} b{b}',f'Z q{target} if b{b}']
  transfers.append(dict(address=q,source=source,target=target,random_bit=b))
 n=1+max(B.qs('\n'.join(body)))
 entry=entry+[0]*max(0,n-len(entry))
 actual,phase=simulate(entry,body)
 expected,oldphase=simulate(entry,lines[start:stop])
 assert actual==expected,[(q,(a^b).bit_count())for q,(a,b)in enumerate(zip(actual,expected))if a!=b]
 expected_phase=dict(oldphase);assert f'b{bit}:0'in expected_phase;expected_phase.pop(f'b{bit}:0')
 assert phase==expected_phase,[(k,phase.get(k,0)^expected_phase.get(k,0))for k in set(phase)|set(expected_phase)if phase.get(k)!=expected_phase.get(k)]
 assert P.next_write_before_read(lines,stop,'339')
 out=lines[:start]+body+[l for i,l in enumerate(lines[stop:],stop)if i not in removed]
 assert not any(re.search(rf'\bb{bit}\b',l)for l in out)
 oldc=km.Circuit('\n'.join(lines)+'\n');newc=km.Circuit('\n'.join(out)+'\n')
 assert newc.operation_statistics().num_toffoli_like==oldc.operation_statistics().num_toffoli_like-1
 count=B.live_count(out);assert max(count)<=63,max(count)
 colored,alloc=B.recolor(out)
 return colored,dict(status='EXACT_FULL_DOMAIN_PASS',full_domain_inputs=P.N,start=start,stop=stop,
  input_mapping=mapping,output_mapping=outmap,sampled_interface_candidates=candidates,
  all_physical_component_endpoints_equal=True,all_independent_component_phases_equal_except_removed_cancelled_bit=True,
  removed_measurement=audit,added_output_transfer_measurements=transfers,
  all_new_transfer_measurement_coefficients_zero=True,helper339_dead_before_next_overwrite=True,
  old_stage_toffolis=60,new_stage_toffolis=59,peak_before_recolor=max(count),Q=alloc['Q'],
  old_static_toffolis=oldc.operation_statistics().num_toffoli_like,
  new_static_toffolis=newc.operation_statistics().num_toffoli_like,
  source_sha256=hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest(),
  output_sha256=hashlib.sha256(('\n'.join(colored)+'\n').encode()).hexdigest())

def main():
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument('--input',type=Path,default=ROOT/'round7_memory/mergedlate63.kmx')
 ap.add_argument('--output',type=Path,default=ROOT/'round7_arithmetic/mergedlate_address59')
 ap.add_argument('--certificate',type=Path,default=ROOT/'round7_arithmetic/l8_inplace59.certificate.json')
 ap.add_argument('--canonical',type=Path,default=ROOT/'round7_arithmetic/l8_park44_42_staged60.logical.kmx')
 ap.add_argument('--old-stage',type=Path,default=ROOT/'round7_arithmetic/staged_address60.certificate.json')
 a=ap.parse_args();data=a.input.read_bytes();text=gzip.decompress(data).decode()if a.input.suffix=='.gz'else data.decode()
 lines,proof=transform(text.splitlines(),json.loads(a.certificate.read_text()),a.canonical.read_text().splitlines(),json.loads(a.old_stage.read_text()))
 out='\n'.join(lines)+'\n';a.output.with_suffix('.kmx').write_text(out)
 circuit=km.Circuit(out);circuit.to_file(a.output.with_suffix('.kmb'),format='kmb')
 proof.update(kmb_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest(),
  fine_rotations=circuit.operation_statistics().num_z_pow(min_clifford_hierarchy_level=4),T=circuit.operation_statistics().num_t_like)
 a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n');print(json.dumps(proof,indent=2),flush=True)

if __name__=='__main__':main()
