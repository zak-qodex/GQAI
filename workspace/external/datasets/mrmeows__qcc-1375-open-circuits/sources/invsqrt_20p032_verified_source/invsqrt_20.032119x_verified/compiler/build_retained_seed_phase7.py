"""Exact seven-AND address-phase cleanup using ten retained derivative seeds.

The seeds already exist after inverse arithmetic. Retaining them makes every
pending address phase quadratic. Seven raw-address parity-product helpers
then permit a certified sequence of Clifford-only random-HMR seed erasures.
"""
from pathlib import Path
import sys,json,re,hashlib,time,argparse
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'compiler'))
import factor_late_curvature as F
I=F.I;P=I.P
sys.path[:0]=[str(F.B/'qubit'),str(ROOT/'compiler')]
from implicit_curvature import parity_product_gates,phase_parity_product
from partial_merge_probe import basis,solve
from exact_phase_ledger import simulate
from search_universal_quadratic_basis import MASK,quad_basis,parity

def quadratic(target,ws,fs):
 vals=[MASK];meta=[()]
 for w,f in zip(ws,fs):vals.append(f);meta.append((w,))
 for j,(w,f)in enumerate(zip(ws,fs)):
  for z,g in zip(ws[:j],fs[:j]):vals.append(f&g);meta.append((z,w))
 co=solve(basis(vals),target);assert co is not None
 actual=0;gates=[]
 for j,v in enumerate(vals):
  if co>>j&1:
   actual^=v;w=meta[j];gates.append('NEG' if not w else ('Z' if len(w)==1 else 'CZ')+' '+' '.join(f'q{p}'for p in w))
 assert actual==target
 return gates

def conditional(gates,selector):
 if not selector:return gates
 return [f'PUSH_CONDITION if {b}'for b in selector[:-1]]+[g+f' if {selector[-1]}'for g in gates]+['POP_CONDITION']*(len(selector)-1)

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--source',type=Path);ap.add_argument('--interface',type=Path,default=ROOT/'compiler/retained_derivative_phase_interface.json');ap.add_argument('--graph',type=Path,default=ROOT/'compiler/retained_seed7_cleanup.json');ap.add_argument('--output',type=Path,default=ROOT/'compiler/partial3_front38_retained_phase7');a=ap.parse_args();tic=time.monotonic()
 D=json.loads(a.interface.read_text());G=json.loads(a.graph.read_text());src=a.source or Path(D['source']);assert hashlib.sha256(src.read_bytes()).hexdigest()==D['source_sha256'];L=src.read_text().splitlines();fresh=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(L))))
 ground_w=D['ground_seed_wires'];ground_f=[int(v,16)for v in D['ground_seed_truth']];seeds=D['retained_derivative_seeds'];seed_w=[x['wire']for x in seeds];seed_f=[int(x['truth'],16)for x in seeds];helpers=D['clean_pool'][:7];assert len(set(ground_w+seed_w+helpers))==36
 start=min(D['remove_HMR_source_lines']);stop=D['old_phase_interval'][1];removed=set(D['remove_HMR_source_lines'])
 for item in seeds:assert L[item['source_HMR_line']]==f'HMR q{item["wire"]} {item["source_classical_bit"]}'
 body=[l for j,l in enumerate(L[start:D['old_phase_interval'][0]],start)if j not in removed]
 assert len(quad_basis(ground_f+seed_f))==256
 # First discharge all old address-dependent phase coefficients while the
 # already-computed derivative seeds are still available as quantum features.
 phase_records=[]
 for p in D['phase_functions']:
  gs=quadratic(int(p['truth'],16),ground_w+seed_w,ground_f+seed_f);body+=conditional(gs,p['selector']);phase_records.append(dict(selector=p['selector'],Clifford_terms=len(gs)))
 # The six-helper prefix comes from the earlier seeded basis; the seventh was solved for the last
 # seed's phase using an exact native-XOR SAT certificate.
 fs=ground_f[:];ws=ground_w[:];parents=[]
 for j,(left,right)in enumerate(G['helper_nodes']):
  assert left<(1<<len(fs)) and right<(1<<len(fs));pl=[ws[k]for k in range(left.bit_length())if left>>k&1];pr=[ws[k]for k in range(right.bit_length())if right>>k&1]
  body+=parity_product_gates(helpers[j],pl,pr,[]);fs.append(parity(fs,left)&parity(fs,right));ws.append(helpers[j]);parents.append((pl,pr))
 assert fs[19:]==[int(v,16)for v in G['helper_truths']]
 alive=set(range(10));retirement=[]
 for step,j in enumerate(G['erasure_order']):
  alive.remove(j);rws=ws+[seed_w[k]for k in sorted(alive)];rfs=fs+[seed_f[k]for k in sorted(alive)];gs=quadratic(seed_f[j],rws,rfs);bit=fresh+step
  body+=[f'HMR q{seed_w[j]} b{bit}']+conditional(gs,[f'b{bit}']);retirement.append(dict(seed=j,wire=seed_w[j],Clifford_terms=len(gs)))
 assert not alive
 for j in reversed(range(7)):
  bit=fresh+10+j;pl,pr=parents[j];body+=[f'HMR q{helpers[j]} b{bit}',f'PUSH_CONDITION if b{bit}']+phase_parity_product(pl,pr,[])+['POP_CONDITION']
 # Existing right-half monomials have a simple raw-parent cleanup DAG.
 cache_w=ground_w[8:];monomials=[3,5,6,7,9,10,11,12,13,14,15];lookup={1<<j:ground_w[4+j]for j in range(4)};lookup.update(dict(zip(monomials,cache_w)))
 for j,mask in reversed(list(enumerate(monomials))):
  hi=1<<(mask.bit_length()-1);lo=mask^hi;bit=fresh+17+j
  body +=[f'HMR q{lookup[mask]} b{bit}',f'CZ q{lookup[lo]} q{lookup[hi]} if b{bit}']
 entry=I.full_at(L,start);oldq,oldp=simulate(entry,L[start:stop]);newq,newp=simulate(entry,body)
 assert oldq==newq,('quantum endpoint mismatch',[(w,(x^y).bit_count())for w,(x,y)in enumerate(zip(oldq,newq))if x!=y])
 assert oldp==newp,('independent HMR phase mismatch',{str(k):(oldp.get(k,0)^newp.get(k,0)).bit_count()for k in oldp.keys()|newp.keys()if oldp.get(k,0)!=newp.get(k,0)})
 text='\n'.join(L[:start]+body+L[stop:])+'\n';a.output.with_suffix('.kmx').write_text(text);c=I.km.Circuit(text);c.to_file(a.output.with_suffix('.kmb'),format='kmb');s=c.operation_statistics();oldstats=I.km.Circuit('\n'.join(L)+'\n').operation_statistics();saved=oldstats.num_toffoli_like-s.num_toffoli_like
 report=dict(status='EXACT_ALL_LEGAL_INPUTS_AND_ALL_INDEPENDENT_HMR_PHASES_PASS',official_verifier=False,all_legal_inputs=P.N,all_address_patterns=256,source=str(src),source_sha256=D['source_sha256'],interface=str(a.interface),graph=str(a.graph),graph_sha256=hashlib.sha256(a.graph.read_bytes()).hexdigest(),source_interval=[start,stop],new_interval=[start,start+len(body)],retained_derivative_seeds=10,old_seed_measurements_replaced=10,old_phase_functions=len(phase_records),new_AND_helpers=7,ground_plus_seeds_quadratic_rank=256,helpers_and_ground_quadratic_rank=len(quad_basis(fs)),seed_retirement=retirement,all_new_HMR_fixups_Clifford=True,Q=c.num_qubits,static_toffolis=s.num_toffoli_like,T=s.num_t_like,fine_rotations=s.num_z_pow(min_clifford_hierarchy_level=4),saved_unconditional_Toffoli=saved,kmx_sha256=hashlib.sha256(text.encode()).hexdigest(),kmb_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest(),seconds=time.monotonic()-tic)
 assert saved==4 and c.num_qubits==63 and s.num_z_pow(min_clifford_hierarchy_level=4)==41
 a.output.with_suffix('.proof.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2),flush=True)
if __name__=='__main__':main()
