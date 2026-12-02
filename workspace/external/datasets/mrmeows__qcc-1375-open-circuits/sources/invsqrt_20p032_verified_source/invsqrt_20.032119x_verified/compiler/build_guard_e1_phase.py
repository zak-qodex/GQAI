"""Directly recode the lowest phase control as F15 XOR (Y1 AND e1).

One Toffoli modifies the streamed control. Its existing random-X erasure
receives one extra Clifford CZ correction. All 41 angles are frozen from
an exhaustive integer phase fit and checked against every legal input.
"""
from pathlib import Path
from fractions import Fraction
from decimal import Decimal,localcontext
import argparse,json,hashlib,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1];sys.path[:0]=[str(ROOT/'compiler'),str(ROOT/'compiler')]
from recode_low_phase_bit import model_features,N
import factor_late_curvature as F
from exact_phase_ledger import simulate
from partial_merge_probe import pack
I=F.I;P=I.P

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--source',type=Path,default=ROOT/'compiler/partial3_front38_phasebasis9.kmx');ap.add_argument('--output',type=Path,default=ROOT/'compiler/partial3_front38_phasebasis9_guard');ap.add_argument('--fit-report',type=Path,default=ROOT/'compiler/f15_guard_product_recode.json');ap.add_argument('--parity',default='e1');a=ap.parse_args();tic=time.monotonic();parity_names=a.parity.split(',');assert set(parity_names)<=set(('e1','e2','e4','e8'))
 model=json.loads((ROOT/'compiler/selected_physical_model.json').read_text());fit=json.loads((ROOT/'compiler/selected_physical_model_phase_tail3.json').read_text());report=json.loads(a.fit_report.read_text());rec=next(r for r in report['records']if r['feature']['parity_inputs']==parity_names and r['feature']['guard_complement']==0 and r['feature']['parity_complement']==0)
 G,cols,names,E,T,word,target,tol=model_features(model,fit);guard=cols[:,names.index('Y1')].copy();ebit=np.zeros(N,dtype=np.uint8);exponent_values=[]
 for name in parity_names:ebit^=cols[:,names.index(name)];exponent_values.append(pack(cols[:,names.index(name)]))
 del cols
 L=a.source.read_text().splitlines();fine=[i for i,l in enumerate(L)if l.startswith('Z_POW ')and Fraction(l.split()[2])%Fraction(1,4)!=0];assert len(fine)==41
 oldangles=[int(Fraction(L[i].split()[2])*(1<<63)) for i in fine];assert oldangles==fit['angles_turn_units64']
 entry=I.full_at(L,fine[0]);state=entry.copy();which={at:j for j,at in enumerate(fine)};phase_entry=None
 expected=[pack(G[:,j])for j in range(41)]
 for at in range(fine[0],fine[-1]+1):
  if at in which:
   j=which[at];out=I.B.qs(L[at])[0];assert state[out]==expected[j],('source phase feature mismatch',j)
   if j==15:phase_entry=state.copy()
  P.basis_step(state,L[at])
 assert phase_entry is not None
 gp,ep=pack(guard),pack(ebit);gw=next(q for q,v in enumerate(phase_entry)if v==gp);ewires=[next(q for q,v in enumerate(phase_entry)if v==value)for value in exponent_values];ew=ewires[0];at=fine[15];out=I.B.qs(L[at])[0];assert len({gw,out,*ewires})==2+len(ewires)
 assert L[at+1].startswith(f'HMR q{out} ');bit=L[at+1].split()[2];product=gp&ep
 prep=[f'CX q{q} q{ew}'for q in ewires[1:]];prefix=prep+[f'CCX q{gw} q{ew} q{out}']+list(reversed(prep));fixup=[f'CZ q{gw} q{q} if {bit}'for q in ewires];local=prefix+[L[at],L[at+1]]+fixup
 oq,op=simulate(phase_entry,L[at:at+2]);nq,np_=simulate(phase_entry,local);assert oq==nq and op==np_
 newangles=rec['angles_turn_units64'];replacement={}
 with localcontext() as ctx:
  ctx.prec=100
  for j,i in enumerate(fine):
   p=L[i].split();p[2]=format(Decimal(2*newangles[j])/Decimal(1<<64),'f');replacement[i]=[' '.join(p)]
 replacement[at]=prefix+replacement[at];replacement[at+1]=[L[at+1]]+fixup
 result=[gate for i,l in enumerate(L)for gate in replacement.get(i,[l])];text='\n'.join(result)+'\n'
 newG=G.copy();newG[:,15]^=guard&ebit;assert pack(newG[:,15])==expected[15]^product
 # Source and candidate differ only in these checked fine phase controls.
 phase=word<<28
 nominal=[1<<(46+j)for j in range(15)]+[1<<(28+j)for j in range(26)]
 for j in range(41):
  phase-=G[:,j].astype(np.uint64)*np.uint64(nominal[j]);phase+=newG[:,j].astype(np.uint64)*np.uint64(newangles[j]&((1<<64)-1))
 error=np.abs((phase-target).view(np.int64)).view(np.uint64);ratio=error.astype(float)/tol;wi=int(np.argmax(ratio));margin=int(np.min(tol.astype(np.int64)-error.astype(np.int64)))
 assert margin==rec['min_margin_units64']and float(ratio[wi])==rec['worst_error_over_tolerance']and margin>0
 c=I.km.Circuit(text);s=c.operation_statistics();old=I.km.Circuit('\n'.join(L)+'\n').operation_statistics();assert c.num_qubits==63 and s.num_toffoli_like==old.num_toffoli_like+1 and s.num_z_pow(min_clifford_hierarchy_level=4)==41
 a.output.with_suffix('.kmx').write_text(text);c.to_file(a.output.with_suffix('.kmb'),format='kmb')
 proof=dict(status='ALL_LEGAL_DIRECT_PHASE_FEATURE_AND_INTEGER_ERROR_PASS',official_verifier=False,all_legal_inputs=N,source=str(a.source),source_sha256=hashlib.sha256(a.source.read_bytes()).hexdigest(),feature='F15 XOR (Y1 AND ('+' XOR '.join(parity_names)+'))',physical_guard=gw,physical_exponent_bits=ewires,physical_streamed_phase_bit=out,source_fine_rotation_line=at,measurement_outcome=bit,all_source_phase_controls_match_exact_model=True,changed_control_matches_exact_model=True,all_quantum_endpoints_equal=True,all_independent_HMR_phase_coefficients_equal=True,new_measurement_fixup='Clifford CZ only',Q=63,static_toffolis=s.num_toffoli_like,T=s.num_t_like,fine_rotations=41,min_margin_units64=margin,worst_error_over_tolerance=float(ratio[wi]),worst_x=wi+1,estimated_synthesis_C=rec['synth_C'],estimated_C_change=rec['estimated_C_change'],angles_turn_units64=newangles,kmx_sha256=hashlib.sha256(text.encode()).hexdigest(),kmb_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest(),seconds=time.monotonic()-tic)
 a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n');print(json.dumps({k:v for k,v in proof.items()if k!='angles_turn_units64'},indent=2),flush=True)
if __name__=='__main__':main()
