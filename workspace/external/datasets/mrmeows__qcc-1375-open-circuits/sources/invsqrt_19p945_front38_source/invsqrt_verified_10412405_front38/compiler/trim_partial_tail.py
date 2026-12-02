"""Remove the unused last three low-phase outputs after the partial merge.

Their delay buffers are reset directly with three controlled swaps. Three new
random-X measurement phases use two flag products already computed by the
unchanged Clifford repair schedule. No extra non-Clifford phase repair is added.
"""
from pathlib import Path
import sys,os,json,hashlib
ROOT=Path(__file__).resolve().parents[1]
B=ROOT/'source/baseline'
os.chdir(B);sys.path[:0]=[str(B/'round7_arithmetic')]
import address_inplace_physical as I
from park_sparse_pair63 import simulate
P,km=I.P,I.km

def main():
    src=ROOT/'compiler/partial_merge3.kmx';L=src.read_text().splitlines()
    start=L.index('HMR q40 b375')+1;stop=L.index('HMR q40 b378')+1
    assert sum(l.split()[0]in ('CCX','CSWAP','CCZ')for l in L[start:stop])==6
    assert not any(l.startswith('Z_POW')for l in L[start:stop])
    entry=I.full_at(L,start)
    targets=[entry[20]&entry[0],entry[14]&entry[2],entry[14]&entry[3]]
    want=[entry[20]&entry[36]&entry[18],entry[14]&entry[36]&entry[17],entry[14]&entry[36]&entry[18]]
    assert targets==want
    new=['CSWAP q20 q40 q0','HMR q40 b610','CSWAP q14 q40 q2','HMR q40 b611','CSWAP q14 q40 q3','HMR q40 b612']
    oldend,_=simulate(entry,L[start:stop]);newend,_=simulate(entry,new);assert oldend==newend
    lowend=L.index('HMR q40 b387')+2
    newblock=list(new);removed=[];added=[]
    for i in range(stop,lowend):
        l=L[i]
        if any(l.endswith(' if b'+str(b))for b in [376,377,378]):removed.append(i);continue
        newblock.append(l)
        if l=='CCX q20 q36 q40':
            newblock.append('CZ q40 q18 if b610');added.append((i,'b610'))
        elif l=='CCX q14 q36 q40':
            newblock.extend(['CZ q40 q17 if b611','CZ q40 q18 if b612']);added.extend([(i,'b611'),(i,'b612')])
    assert len(added)==3
    oldstate,oldphase=simulate(entry,L[start:lowend]);newstate,newphase=simulate(entry,newblock)
    # Entry includes the previous low phase readout measurements. Their pending
    # external-symbol phase coefficients must match; all new symbols cancel.
    assert oldstate==newstate
    assert oldphase==newphase,[(k,(oldphase.get(k,0)^newphase.get(k,0)).bit_count())for k in set(oldphase)|set(newphase)if oldphase.get(k)!=newphase.get(k)]
    out=L[:start]+newblock+L[lowend:];text='\n'.join(out)+'\n';dst=ROOT/'compiler/partial_merge3_trimmed'
    dst.with_suffix('.kmx').write_text(text);c=km.Circuit(text);c.to_file(dst.with_suffix('.kmb'),format='kmb');s=c.operation_statistics()
    proof=dict(status='EXACT_FULL_DOMAIN_TAIL_REPLACEMENT_PASS',full_domain_inputs=P.N,source_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),sha256=hashlib.sha256(dst.with_suffix('.kmb').read_bytes()).hexdigest(),interval=[start,lowend],old_tail_toffolis=6,new_tail_toffolis=3,new_measurements=[610,611,612],new_phase_fixups=added,removed_old_clifford_repairs=len(removed),all_quantum_endpoints_equal=True,all_independent_phase_coefficients_equal=True,Q=c.num_qubits,static_toffolis=s.num_toffoli_like,T=s.num_t_like,fine=s.num_z_pow(min_clifford_hierarchy_level=4),official_full_verifier=False)
    dst.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n');print(json.dumps(proof,indent=2),flush=True)
if __name__=='__main__':main()
