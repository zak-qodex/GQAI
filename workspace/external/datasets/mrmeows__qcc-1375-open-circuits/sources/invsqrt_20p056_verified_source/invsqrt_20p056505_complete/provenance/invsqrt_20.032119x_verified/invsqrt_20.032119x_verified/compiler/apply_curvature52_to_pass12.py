"""Apply the one-AND curvature factor to the existing physical pass12 layout.

The four affine history substitutions and all later caches remain in place.
No recoloring is performed; the certified sequential normalization tail is
grafted last with byte-identical physical instructions.
"""
from pathlib import Path
import sys, json, hashlib, time
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'compiler'))
import factor_late_curvature as F
I=F.I;P=I.P
sys.path.insert(0,str(F.B/'qubit'))
from implicit_curvature import parity_product_gates
from partial_merge_probe import basis,solve

def main():
    tic=time.monotonic();src=ROOT/'compiler/partial3_cached_pass12.kmx';L=src.read_text().splitlines()
    canonical=(F.R/'invsqrt.kmx').read_text().splitlines();q=I.full_at(canonical,F.BEGIN);ref={}
    for j in range(F.BEGIN,F.END):
        if j in (31674,31848):ref[j]=q.copy()
        P.basis_step(q,canonical[j])
    canonical_end=q;g16=ref[31674][17];g37=ref[31848][38];x3=ref[31674][40]
    assert ref[31848][40]==x3
    _,factor_proof=F.make_body(canonical[F.BEGIN:F.END])
    endpoint=next(i+9 for i,l in enumerate(L) if l.startswith('HMR ') and l.endswith(' b223'))
    scanstart=endpoint-1000;q=I.full_at(L,scanstart);hits={0:[],1:[]};first_entry=None
    for j in range(scanstart,endpoint):
        if L[j].startswith('CCX '):
            a,b,t=I.B.qs(L[j]);controls={q[a],q[b]}
            for k,g in enumerate((g16,g37)):
                if controls=={g,x3}:
                    hits[k].append((j,a,b,t))
                    if k==0:first_entry=q.copy()
        P.basis_step(q,L[j])
    assert all(len(v)==1 for v in hits.values()),hits
    (first,a,b,t)=hits[0][0];(second,c,d,u)=hits[1][0];assert first<second<endpoint
    assert first_entry is not None
    # Locate the final raw-address/output functions by exact full-domain value.
    remap={}
    required=set(w for term in factor_proof['factor_cache_quadratic_repair'] for w in term)
    for old in required:
        matches=[j for j,v in enumerate(q) if v==canonical_end[old]]
        assert len(matches)==1,(old,matches)
        remap[old]=matches[0]
    # Existing history caches provide a free affine encoding of the missing
    # control at its later use.  Therefore the new g16 cache can be omitted
    # entirely, even at the current pass12 peak of63 occupied slots.
    qsecond=first_entry.copy()
    for l in L[first+1:second]:P.basis_step(qsecond,l)
    available=[-1]+[w for w in range(63) if w!=u]
    co=solve(basis([P.MASK]+[qsecond[w] for w in available[1:]]),g16^g37)
    assert co is not None,'Combined control unavailable in the live affine basis'
    parity=[w for j,w in enumerate(available) if co>>j&1]
    other=c if qsecond[c]==x3 else d;assert qsecond[other]==x3
    product=parity_product_gates(u,parity,[other],[])
    body=L[first+1:second]+product+L[second+1:endpoint]
    oldq,oldphase=F.simulate(first_entry,L[first:endpoint]);newq,newphase=F.simulate(first_entry,body)
    assert oldq==newq,[(i,(a^b).bit_count()) for i,(a,b) in enumerate(zip(oldq,newq)) if a!=b]
    assert oldphase==newphase,[(str(k),(v^oldphase.get(k,0)).bit_count()) for k,v in newphase.items() if v!=oldphase.get(k,0)]
    proof=dict(status='EXACT_ALL_LEGAL_INPUTS_AND_ALL_INDEPENDENT_HMR_PHASES_PASS',official_verifier=False,all_legal_inputs=P.N,
               source_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),source_interval=[first,endpoint],original_product_gates=[first,second],
               additional_qubits=0,additional_HMR=0,combined_control_affine_parity=parity,combined_control_other_wire=other,
               all_previous_history_caches_preserved=True,Clifford_only_cache_fixups=True,
               final_function_mapping=remap,factor_cache_repair=factor_proof['factor_cache_quadratic_repair'],unconditional_Toffoli_saving=1)
    for input_path,name in [(src,'partial3_cached_curvature52'),(ROOT/'compiler/partial3_cached_normstream.kmx','partial3_cached_curvature52_normstream')]:
        original=input_path.read_text().splitlines();assert original[:endpoint]==L[:endpoint]
        output=original[:first]+body+original[endpoint:];txt='\n'.join(output)+'\n';dest=ROOT/'compiler'/name
        dest.with_suffix('.kmx').write_text(txt);circuit=I.km.Circuit(txt);circuit.to_file(dest.with_suffix('.kmb'),format='kmb');stats=circuit.operation_statistics()
        report=proof.copy();report.update(source_path=str(input_path),source_sha256=hashlib.sha256(input_path.read_bytes()).hexdigest(),
              kmx_sha256=hashlib.sha256(txt.encode()).hexdigest(),kmb_sha256=hashlib.sha256(dest.with_suffix('.kmb').read_bytes()).hexdigest(),
              Q=circuit.num_qubits,static_toffolis=stats.num_toffoli_like,T=stats.num_t_like,fine=stats.num_z_pow(min_clifford_hierarchy_level=4),
              existing_normalization_tail_bytes_preserved=True,seconds=time.monotonic()-tic)
        dest.with_suffix('.proof.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2),flush=True)

if __name__=='__main__':main()
