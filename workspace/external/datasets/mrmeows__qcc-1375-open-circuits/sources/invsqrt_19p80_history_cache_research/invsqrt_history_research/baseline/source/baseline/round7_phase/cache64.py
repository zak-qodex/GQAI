#!/usr/bin/env python3
"""Full-domain repeated-AND caching on the new cap64 schedule.
Uses the original cache selector, exact truth keys, and borrowed-input allocator.
"""
from pathlib import Path
import sys,argparse,json,hashlib,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/d)for d in ['qubit','radical_norm','round6_root','official/kickmix']]
import cache_products_general as C
import borrow_allocator as B
import phase_cone as P
import kickmix as km

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,default=ROOT/'round7_root/sparse64_final.kmx');ap.add_argument('--output',type=Path,default=ROOT/'round7_phase/sparse64_cached');ap.add_argument('--cap',type=int,default=64);a=ap.parse_args()
 source=a.input.read_text();lines=source.splitlines();started=time.monotonic()
 assert not any(l.startswith(('X ','CX ','CCX ','SWAP ','CSWAP ','HMR ','R '))and' if 'in l for l in lines),'Explicit conditional basis operations require separate context handling'
 C.hash=lambda value:value
 C.O.live_count=B.live_count
 C.O.recolor=lambda ls:B.recolor(ls)
 groups,contexts,maxq=C.analyze(lines,P.N)
 print('ANALYZED','groups',len(groups),'repeats',sum(max(0,len(g)-1)for g in groups),'seconds',time.monotonic()-started,flush=True)
 selected=C.choose(lines,groups,contexts,a.cap)
 print('SELECTED',len(selected),'expected',sum(c['weight']for c in selected),flush=True)
 # Independent exact proof for each selected identity, with physical input
 # functions evaluated through the entire original source.
 xs=np.arange(1,P.N+1,dtype=np.uint32);state=[0]*(maxq+1)
 for i in range(22):state[i]=int.from_bytes(np.packbits(((xs>>i)&1).astype(np.uint8),bitorder='little').tobytes(),'little')
 initial=state.copy();starts={c['s']:c for c in selected};ends={c['e']:c for c in selected};saved={};cert=[];stack=[]
 for i,line in enumerate(lines):
  if i in starts:
   c=starts[i];p,q,t=P.qs(line);saved[i]=state[p]&state[q]
   assert contexts[c['s']]==contexts[c['e']]
  if i in ends:
   c=ends[i];p,q,t=P.qs(line);actual=state[p]&state[q];assert actual==saved[c['s']]
   cert.append(dict(first=c['s'],last=c['e'],predicate_context=list(contexts[c['s']]),full_domain_inputs=P.N,product_sha256=hashlib.sha256(actual.to_bytes((P.N+7)//8,'little')).hexdigest(),phase_proof='Fresh HMR measures the cached AND; its coefficient equals the final control product, exactly canceled by immediate CZ under the same predicate. The fresh classical outcome has no later reader.'))
  if line.startswith('PUSH_CONDITION'):stack.append(state.copy())
  elif line.startswith('POP_CONDITION'):assert state==stack.pop(),i
  else:P.basis_step(state,line)
 assert state==initial and not stack
 out,allocation=C.transform(lines,selected,maxq)
 text='\n'.join(out)+'\n';circuit=km.Circuit(text);stats=circuit.operation_statistics();assert circuit.num_qubits<=a.cap
 a.output.with_suffix('.kmx').write_text(text);circuit.to_file(a.output.with_suffix('.kmb'),format='kmb')
 report=dict(source=str(a.input.relative_to(ROOT)),source_sha256=hashlib.sha256(source.encode()).hexdigest(),output_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest(),full_domain_inputs=P.N,source_peak=max(B.live_count(lines)),Q=circuit.num_qubits,static_toffolis=stats.num_toffoli_like,T=stats.num_t_like,fine=stats.num_z_pow(min_clifford_hierarchy_level=4),selected=selected,cache_count=len(selected),expected_mean_toffoli_savings=sum(c['weight']for c in selected),certificates=cert,allocation=allocation,seconds=time.monotonic()-started)
 a.output.with_suffix('.proof.json').write_text(json.dumps(report,indent=2)+'\n')
 print('RESULT',json.dumps({k:v for k,v in report.items()if k not in ['selected','certificates','allocation']}),flush=True)
if __name__=='__main__':main()
