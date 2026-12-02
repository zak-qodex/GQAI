#!/usr/bin/env python3
"""Port the frozen exact short-tail identity by physical truth functions.

The seven old instructions are matched structurally. Every input function,
every output and the removed measurement phase are then proved over the full
legal domain before replacing the block. No synthesis search is performed.
"""
from pathlib import Path
import argparse,hashlib,json,re,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path[:0]=[str(ROOT/d)for d in ['round7_arithmetic','round7_phase']]
import address_inplace_physical as I
import short_tail_exact as T
from park_sparse_pair63 import simulate
P,B,km=I.P,I.B,I.km
REFERENCE=ROOT/'round7_arithmetic/overlap63_closed.kmx'


def remap(line,mapping):
    return re.sub(r'\bq(\d+)\b',lambda m:'q'+str(mapping[int(m[1])]),line)


def structural(lines):
    found=[]
    for i in range(len(lines)-len(T.OLD)+1):
        block=lines[i:i+len(T.OLD)]
        if [x.split()[0]for x in block]!=[x.split()[0]for x in T.OLD]:continue
        mapping={};good=True
        for old,new in zip(T.OLD,block):
            if re.sub(r'\bq\d+\b','Q',old)!=re.sub(r'\bq\d+\b','Q',new):good=False;break
            for q,p in zip(P.qs(old),P.qs(new)):
                if q in mapping and mapping[q]!=p:good=False;break
                mapping[q]=p
            if not good:break
        if good and len(set(mapping.values()))==len(mapping):found.append((i,mapping))
    return found


def transform(lines):
    reference=REFERENCE.read_text().splitlines()
    assert hashlib.sha256(('\n'.join(reference)+'\n').encode()).hexdigest()==T.SOURCE_SHA
    assert reference[T.START:T.STOP]==T.OLD
    candidates=structural(lines);assert candidates
    xs=np.unique(np.r_[np.arange(1,257,dtype=np.uint32),np.random.default_rng(630317).integers(1,P.N+1,768,dtype=np.uint32)])
    full=(1<<len(xs))-1
    ref=I.initial(reference,xs);stack=[]
    for line in reference[:T.START]:I.small_step(ref,line,full,stack)
    assert not stack
    current=I.initial(lines,xs);stack=[];hits=[];at={i:m for i,m in candidates}
    for i,line in enumerate(lines[:max(at)+1]):
        if i in at and not stack and all(current[p]==ref[q]for q,p in at[i].items()):hits.append((i,at[i]))
        I.small_step(current,line,full,stack)
    sampled_hits=[i for i,m in hits]
    counts=B.live_count(lines)
    hits=[(i,m)for i,m in hits if max(counts[i:i+len(T.OLD)])>63]
    assert len(hits)==1,('peak matches',[i for i,m in hits],'all matches',sampled_hits)
    start,mapping=hits[0];stop=start+len(T.OLD)
    reference_entry=I.full_at(reference,T.START);entry=I.full_at(lines,start)
    assert all(entry[p]==reference_entry[q]for q,p in mapping.items())
    for q in set(P.qs('\n'.join(T.NEW)))-set(mapping):
        matches=[p for p,v in enumerate(entry)if v==reference_entry[q]]
        assert len(matches)==1,(q,matches)
        mapping[q]=matches[0]
    assert not entry[mapping[35]]
    assert entry[mapping[14]]&entry[mapping[56]]&entry[mapping[52]]==entry[mapping[14]]&(entry[mapping[18]]^entry[mapping[19]])
    old=lines[start:stop];new=[remap(l,mapping)for l in T.NEW]
    before,oldphase=simulate(entry,old);after,newphase=simulate(entry,new)
    assert before==after and oldphase==newphase=={}
    assert P.next_write_before_read(lines,stop,'0')
    out=lines[:start]+new+lines[stop:]
    stats=lambda ls:km.Circuit('\n'.join(ls)+'\n').operation_statistics().num_toffoli_like
    assert stats(out)==stats(lines)
    proof=dict(status='EXACT_FULL_DOMAIN_PASS',full_domain_inputs=P.N,
        source_sha256=hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest(),
        output_sha256=hashlib.sha256(('\n'.join(out)+'\n').encode()).hexdigest(),
        reference_sha256=T.SOURCE_SHA,reference_interval=[T.START,T.STOP],start=start,stop=stop,
        structural_candidates=[i for i,m in candidates],sampled_function_matches=sampled_hits,
        selected_only_above63=True,physical_mapping=mapping,old_gates=old,new_gates=new,
        all_control_functions_match_reference=True,product_identity_checked_on_every_input=True,
        all_endpoint_functions_equal=True,all_independent_measurement_phase_coefficients_equal=True,
        removed_measurement_phase_cancels_exactly=True,removed_b0_dead_before_unconditional_overwrite=True,
        added_toffolis=0,new_measurements=0,static_toffolis=stats(out),peak_live=max(B.live_count(out)))
    return out,proof


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    a=ap.parse_args();out,proof=transform(a.input.read_text().splitlines())
    text='\n'.join(out)+'\n';a.output.with_suffix('.kmx').write_text(text)
    c=km.Circuit(text);c.to_file(a.output.with_suffix('.kmb'),format='kmb')
    proof.update(kmb_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest(),
        Q=c.num_qubits,T=c.operation_statistics().num_t_like,fine=c.operation_statistics().num_z_pow(min_clifford_hierarchy_level=4))
    a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n')
    print(json.dumps(proof,indent=2),flush=True)


if __name__=='__main__':main()
