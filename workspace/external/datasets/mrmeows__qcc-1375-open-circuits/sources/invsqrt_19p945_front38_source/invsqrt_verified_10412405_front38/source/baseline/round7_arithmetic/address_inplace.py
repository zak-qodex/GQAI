#!/usr/bin/env python3
"""Exact coefficient-to-address conversion with one fewer decoder product.

One coefficient wire is reversibly changed to a transformed address bit.
The old coefficient HMR and all of its independently cancelling phase
repairs are removed. No new measurement is introduced; the three original
address-helper outcomes retain exact quadratic phase-only repairs.
"""
from pathlib import Path
import argparse,gzip,hashlib,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path[:0]=[str(ROOT/d)for d in ['round7_arithmetic','round6_root','radical_norm','official/kickmix']]
import stage_address_multi as M
import phase_cone as P
import borrow_allocator as B
import kickmix as km
S=M.S

def rename(lines,a,b):
 return [re.sub(r'\bq(\d+)\b',lambda m:'q'+str(b if int(m[1])==a else a if int(m[1])==b else int(m[1])),line)for line in lines]

def phased(relation,helper):
 out=[f'HMR q{helper} b339','PUSH_CONDITION if b339']
 for a,b in relation['products']:out+=S.phase_parity_product(a,b,[])
 out += ['NEG' if q==-1 else f'Z q{q}'for q in relation['linear']]
 return out+['POP_CONDITION']

def stage_body(cert,mapping,selected):
 frame=[f'CX q{s["cx"][0]} q{s["cx"][1]}'for s in cert['decode_steps']if'cx'in s]
 repairs=[f'Z q{q} if b{331+q-14}'for q in range(14,22)]
 helpers=list(reversed(cert['helpers']))
 result=S.physical_products(M.subset(cert,selected['postponed_targets']),mapping)
 for stage in selected['stages']:
  helper=next(h for h in helpers if mapping[h['target']]==stage['helper'])
  result+=S.helper_erase(helper,mapping)+S.J.gates(stage['decoder'])
 return result+frame+repairs+sum((S.helper_erase(h,mapping)for h in helpers if mapping[h['target']]not in selected['retired_helpers']),[])

def make():
 all_results=json.loads((ROOT/'round7_arithmetic/address_inplace_probe.json').read_text())['records']
 chosen=min(all_results,key=lambda r:r['total'])
 assert chosen['total']<=59
 cert,mapping,values=S.context();c=chosen['coeffwire'];addr=chosen['alias_addr'];final=chosen['final'];early=chosen['helper']
 frame=[f'CX q{s["cx"][0]} q{s["cx"][1]}'for s in cert['decode_steps']if'cx'in s]
 v=dict(values);v[c]=values[addr];v[addr]=0;v[early]=0
 for line in rename(frame,addr,c):
  a,b=B.qs(line);v[b]^=v[a]
 phases=[];retired=[early]
 for h in reversed(cert['helpers']):
  helper=mapping[h['target']]
  if helper==early:continue
  rel=S.L.exact_quadratic(v,helper,values[helper],[addr,helper]+retired)
  phases.append(dict(helper=helper,relation=rel));v[helper]=0;retired.append(helper)
 return dict(chosen=chosen,remaining_helper_repairs=phases,old_stage_toffolis=60,new_stage_toffolis=chosen['total'],
  source_joint_report_sha256=hashlib.sha256(S.REPORT.read_bytes()).hexdigest(),raw_addresses=256)

def audit_removed_measurement(lines,start,entry,qubit,bit):
 uses=[(i,line)for i,line in enumerate(lines)if re.search(rf'\bb{bit}\b',line)]
 assert len([1 for i,line in uses if line.startswith('HMR ')])==1
 hmr=next(i for i,line in uses if line.startswith('HMR '));assert lines[hmr]==f'HMR q{qubit} b{bit}'
 assert hmr>=start
 assert all(line==f'HMR q{qubit} b{bit}'or(line.startswith(('Z ','CZ ','NEG '))and line.endswith(f' if b{bit}'))for i,line in uses)
 state=entry[:];phase=0;stack=[];events=[]
 for i in range(start,uses[-1][0]+1):
  line=lines[i];op=line.split()[0];w=B.qs(line)
  if op=='PUSH_CONDITION':stack.append(state[:]);continue
  if op=='POP_CONDITION':assert stack.pop()==state;continue
  if i==hmr:
   assert not stack;phase^=state[qubit];events.append(i)
  elif re.search(rf'\bb{bit}\b',line):
   assert not stack
   value=P.MASK
   for q in w:value &= state[q]
   phase^=value;events.append(i)
  P.basis_step(state,line)
 assert not phase,'Removed independent HMR phase does not cancel'
 return set(events),dict(bit=bit,qubit=qubit,hmr=hmr,removed_phase_gates=len(events)-1,
   full_domain_inputs=P.N,independent_measurement_coefficient_zero=True,
   all_uses_are_the_hmr_or_its_top_level_phase_only_repairs=True)

def transform(lines,certificate,old_stage):
 assert hashlib.sha256(S.REPORT.read_bytes()).hexdigest()==certificate['source_joint_report_sha256']
 cert,mapping,values=S.context();r=certificate['chosen'];c=r['coeffwire'];addr=r['alias_addr'];final=r['final'];early=r['helper']
 original=stage_body(cert,mapping,old_stage)
 hits=[i for i in range(len(lines)-len(original)+1)if lines[i:i+len(original)]==original]
 assert len(hits)==1,hits
 start=hits[0];stop=start+len(original)
 new=S.physical_products(M.subset(cert,[addr,final]),mapping)+S.J.gates(r['alias_decoder'])
 new+=phased(r['phase_repair'],early)+S.J.gates(r['final_decoder'])
 frame=[f'CX q{s["cx"][0]} q{s["cx"][1]}'for s in cert['decode_steps']if'cx'in s]
 repairs=[f'Z q{q} if b{331+q-14}'for q in range(14,22)]
 new+=rename(frame+repairs,addr,c)
 for item in certificate['remaining_helper_repairs']:new+=phased(item['relation'],item['helper'])
 entry=S.E.states_at(lines,start)
 oldstate,oldphase=S.run_phase(entry,original);newstate,newphase=S.run_phase(entry,new)
 expected=oldstate[:];expected[c]=oldstate[addr];expected[addr]=0
 assert newstate==expected,[(q,(a^b).bit_count())for q,(a,b)in enumerate(zip(newstate,expected))if a!=b]
 assert newphase==oldphase,[(k,v.bit_count())for k,v in newphase.items()if v!=oldphase.get(k)]
 uses=[(i,l)for i,l in enumerate(lines[stop:],stop)if l.startswith(f'HMR q{c} ')]
 assert uses
 first_hmr=uses[0][0];bit=int(lines[first_hmr].split()[2][1:])
 assert not any(c in B.qs(l)for l in lines[stop:first_hmr])
 removed,audit=audit_removed_measurement(lines,start,entry,c,bit)
 assert first_hmr in removed
 suffix=rename([line for i,line in enumerate(lines[stop:],stop)if i not in removed],addr,c)
 out=lines[:start]+new+suffix+[f'SWAP q{addr} q{c}']
 assert not any(re.search(rf'\bb{bit}\b',line)for line in out)
 oldc=km.Circuit('\n'.join(lines)+'\n');newc=km.Circuit('\n'.join(out)+'\n')
 oldstats=oldc.operation_statistics();newstats=newc.operation_statistics()
 assert newstats.num_toffoli_like==oldstats.num_toffoli_like-1
 oldlive=B.live_count(lines);newlive=B.live_count(out)
 return out,dict(status='EXACT_FULL_DOMAIN_PASS',full_domain_inputs=P.N,start=start,stop=stop,
  new_stop=start+len(new),old_toffolis=60,new_toffolis=59,alias=dict(coefficient_wire=c,address_wire=addr),
  coefficient_converted_reversibly=True,all_other_component_wires_equal=True,all_independent_component_phase_coefficients_equal=True,
  removed_measurement=audit,new_measurements=0,final_input_routing=f'SWAP q{addr} q{c}',
  old_region_peak=max(oldlive[start:stop]),new_region_peak=max(newlive[start:start+len(new)]),
  source_sha256=hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest(),
  output_sha256=hashlib.sha256(('\n'.join(out)+'\n').encode()).hexdigest(),
  old_static_toffolis=oldstats.num_toffoli_like,new_static_toffolis=newstats.num_toffoli_like)

def main():
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument('--input',type=Path,default=ROOT/'round7_arithmetic/l8_park44_42_staged60.logical.kmx')
 ap.add_argument('--output',type=Path,default=ROOT/'round7_arithmetic/l8_inplace59')
 ap.add_argument('--certificate',type=Path)
 ap.add_argument('--old-stage',type=Path,default=ROOT/'round7_arithmetic/staged_address60.certificate.json')
 a=ap.parse_args();cert=json.loads(a.certificate.read_text())if a.certificate else make()
 out,proof=transform(a.input.read_text().splitlines(),cert,json.loads(a.old_stage.read_text()))
 a.output.with_suffix('.certificate.json').write_text(json.dumps(cert,indent=2)+'\n')
 a.output.with_suffix('.logical.kmx').write_text('\n'.join(out)+'\n')
 a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n')
 print(json.dumps(proof,indent=2),flush=True)

if __name__=='__main__':main()
