#!/usr/bin/env python3
"""Bounded exact in-place closures for two identified pool39 C2 overlaps."""
from pathlib import Path
import argparse,gzip,hashlib,json,re,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/d)for d in ['round5_arithmetic','round6_root','radical_norm','official/kickmix']]
import inplace_alias_decoder as D
import phase_cone as P
import borrow_allocator as B
import kickmix as km

def states(lines,points):
 xs=np.arange(1,P.N+1,dtype=np.uint32);q=[0]*(max(P.qs('\n'.join(lines)))+1)
 for i in range(22):q[i]=int.from_bytes(np.packbits(((xs>>i)&1).astype(np.uint8),bitorder='little').tobytes(),'little')
 stack=[];out={}
 for i,line in enumerate(lines[:max(points)]):
  if i in points:assert not stack;out[i]=q.copy()
  if line.startswith('PUSH_CONDITION'):stack.append(q.copy())
  elif line.startswith('POP_CONDITION'):assert q==stack.pop()
  else:P.basis_step(q,line)
 out[max(points)]=q.copy();return out

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--which',choices=['long','leaf'],required=True);ap.add_argument('--seconds',type=float,default=8);ap.add_argument('--input',type=Path,default=ROOT/'round7_arithmetic/l7_pool39_park44_42_cap63.raw.kmx.gz');ap.add_argument('--output',type=Path);a=ap.parse_args()
 path=a.output or ROOT/('round7_phase/pool39_'+a.which);source=gzip.open(a.input,'rt').read()if a.input.suffix=='.gz'else a.input.read_text();lines=source.splitlines();sourcehash=hashlib.sha256(source.encode()).hexdigest()
 start,stop,old,target,bit=(18831,19274,47,63,338)if a.which=='long'else(19275,19296,17,47,334)
 assert lines[stop]==f'HMR q{old} b{bit}'
 uses=[(i,l)for i,l in enumerate(lines)if re.search(r'\bb'+str(bit)+r'\b',l)];assert len(uses)==2 and uses[0][0]==stop;fix,fixline=uses[1];assert fixline.startswith('Z ')and fixline.endswith(f' if b{bit}')
 ss=states(lines,[start,stop,fix]);before,after,repair=ss[start],ss[stop],ss[fix];assert before[target]==0
 assert all(before[q]==after[q]for q in range(len(before))if q!=target),[(q,before[q].bit_count(),after[q].bit_count())for q in range(len(before))if before[q]!=after[q]and q!=target]
 assert D.run_block(before,lines[start:stop])==after
 assert repair[P.qs(fixline)[0]]==before[old]
 D.OLD,D.TARGET,D.BIT=old,target,bit
 basis={};D.A.add(basis,P.MASK,0);variables=[]
 for q in list(range(14,len(before)))+list(range(14)):
  if q in(old,target):continue
  rem,_=D.A.add(basis,before[q],0)
  if rem:variables.append(q)
 cert,meta=D.fit(before,after,variables,path.with_suffix('.certificate.json'),a.seconds)
 report=dict(source_sha256=sourcehash,source=str(a.input),which=a.which,start=start,stop=stop,in_place_target=old,original_target=target,removed_classical_bit=bit,old_toffolis=sum(l.startswith('CCX ')for l in lines[start:stop]),full_domain_inputs=P.N,meta=meta)
 if cert is None:report['status']='NO_QUADRATIC_DECODER';path.with_suffix('.probe.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report),flush=True);return
 gates=D.decoder_gates(cert);got=D.run_block(before,gates);want=after.copy();want[old],want[target]=want[target],0;assert got==want
 report.update(status='EXACT_FULL_DOMAIN_PASS',certificate=cert,gates=gates,extra_toffolis=cert['toffolis']-report['old_toffolis'],removed_hmr=lines[stop],removed_repair=dict(index=fix,text=fixline),future_role_swap=[old,target],all_other_wires_restored=True,old_measurement_function_equals_sole_deferred_phase=True,no_new_measurements=True)
 def rename(line):return re.sub(r'\bq(\d+)\b',lambda m:'q'+str(target if int(m[1])==old else old if int(m[1])==target else int(m[1])),line)
 out=lines[:start]+gates+[rename(line)for i,line in enumerate(lines[stop+1:],stop+1)if i!=fix]
 if min(old,target)<22:out.append(f'SWAP q{old} q{target}')
 assert not any(re.search(r'\bb'+str(bit)+r'\b',l)for l in out)
 counts=B.live_count(out);oldcounts=B.live_count(lines);text='\n'.join(out)+'\n';path.with_suffix('.raw.kmx.gz').write_bytes(gzip.compress(text.encode(),mtime=0))
 c=km.Circuit(text);report.update(output_sha256=hashlib.sha256(text.encode()).hexdigest(),raw_Q=c.num_qubits,static_toffolis=c.operation_statistics().num_toffoli_like,local_old_peak=max(oldcounts[start:stop+1]),local_new_peak=max(counts[start:start+len(gates)]),global_live_peak=max(counts))
 path.with_suffix('.certificate.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps({k:v for k,v in report.items()if k not in('gates','certificate','meta')}),flush=True)
if __name__=='__main__':main()
