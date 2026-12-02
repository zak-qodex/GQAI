#!/usr/bin/env python3
"""Splice balanced normalization into the whole pool40 overlap-parked circuit.

The complete changed prefix, unchanged coefficient lookup and new decoder are
checked together on every legal input. Every quantum endpoint and every
independent residual HMR phase coefficient must equal the original interface.
No accepted source is changed in place.
"""
from pathlib import Path
import argparse,hashlib,json,re,sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path[:0]=[str(ROOT/d)for d in ['round7_arithmetic','round7_phase','round7_memory']]
import balanced_normalization as C
import address_inplace_physical as A
P,B,km=A.P,A.B,A.km


def phase_prefix(lines,labels,nq):
    assert len(lines)==len(labels)
    xs=np.arange(1,P.N+1,dtype=np.uint32)
    state=A.initial(lines,xs)
    state += [0]*max(0,nq-len(state))
    bits={};phase={};hmrs=[]
    def add(symbols,value):
        for symbol in symbols:phase[symbol]=phase.get(symbol,0)^value
    for i,(line,label)in enumerate(zip(lines,labels)):
        p=line.split();op=p[0];w=P.qs(line);b=list(map(int,P.BRE.findall(line)))
        if op=='HMR':
            assert ' if 'not in line
            symbol=f'{label}/b{b[0]}'
            assert symbol not in hmrs
            hmrs.append(symbol);bits[b[0]]={symbol}
            add({symbol},state[w[0]]);P.basis_step(state,line)
        elif op in ['Z','CZ','CCZ','NEG']:
            value=P.MASK
            for q in w:value&=state[q]
            add(bits[b[0]]if b else{'constant'},value)
        else:
            assert ' if 'not in line and op not in ['PUSH_CONDITION','POP_CONDITION','Z_POW','BIT_INVERT'],(i,line)
            P.basis_step(state,line)
    return state,{k:v for k,v in phase.items()if v},bits,hmrs


def transform(lines):
    text='\n'.join(lines)+'\n'
    pack,bits,interface=C.make_prefix(text,retain_g=True)
    start=253
    hits=[i for i,l in enumerate(lines)if l=='HMR q21 b327']
    assert len(hits)==1
    bridge_start=hits[0]+1
    assert lines[bridge_start-2:bridge_start]==['HMR q20 b326','HMR q21 b327']
    bridge_stop=next(i for i in range(bridge_start,len(lines))if lines[i].startswith('Z_POW '))
    old_bridge=['CCX q22 q1 q20','CCX q22 q2 q21','HMR q22 b328',
        'Z q20 if b328','Z q21 if b328','CZ q20 q21 if b328',
        'CX q20 q1','CX q21 q2','X q0','CCX q21 q0 q22','X q0','CX q22 q21','CX q21 q0']
    assert lines[bridge_start:bridge_stop]==old_bridge
    # None of the encoded or erased information is read by the unchanged
    # lookup, including its address-helper computation and address HMRs.
    protected=set(range(14))|{22,41}
    assert not any(protected.intersection(P.qs(l))for l in lines[start:bridge_start])
    decode=C.decode_gates(bits,F=22,or_temp=20,g_work=21,b0_out=41,g_out=22)
    unpark=C.unpark_gates(bits,g=22,b0=41,b1=20,h=21,b2=22)
    prefix=pack+lines[start:bridge_start]+decode+unpark
    labels=[f'newpack:{i}'for i in range(len(pack))]+[f'source:{i}'for i in range(start,bridge_start)]
    labels += [f'newdecode:{i}'for i in range(len(decode))]+[f'newunpark:{i}'for i in range(len(unpark))]
    nq=1+max(P.qs(text))
    original,oldphase,oldbits,oldhmrs=phase_prefix(lines[:bridge_stop],[f'source:{i}'for i in range(bridge_stop)],nq)
    actual,newphase,newbits,newhmrs=phase_prefix(prefix,labels,nq)
    assert actual==original,('endpoint',[(q,(a^b).bit_count())for q,(a,b)in enumerate(zip(actual,original))if a!=b])
    assert newphase==oldphase,('independent phase',[(k,(newphase.get(k,0)^oldphase.get(k,0)).bit_count())
        for k in set(newphase)|set(oldphase)if newphase.get(k)!=oldphase.get(k)])
    changed_bits=[b for b in set(oldbits)|set(newbits)if oldbits.get(b)!=newbits.get(b)]
    for bit in changed_bits:
        assert P.next_write_before_read(lines,bridge_stop,str(bit)),('live changed classical slot',bit)
    out=prefix+lines[bridge_stop:]
    old=km.Circuit(text);new=km.Circuit('\n'.join(out)+'\n')
    oldst,newst=old.operation_statistics(),new.operation_statistics()
    assert newst.num_toffoli_like==oldst.num_toffoli_like+3
    assert newst.num_z_pow(min_clifford_hierarchy_level=4)==oldst.num_z_pow(min_clifford_hierarchy_level=4)
    assert newst.num_t_like==oldst.num_t_like
    counts=B.live_count(out)
    ranges=[];at=None
    for i,n in enumerate(counts+[0]):
        if n>63 and at is None:at=i
        elif n<=63 and at is not None:ranges.append([at,i,max(counts[at:i])]);at=None
    proof=dict(status='EXACT_FULL_DOMAIN_PREFIX_EQUIVALENCE',full_domain_inputs=P.N,
        source_sha256=hashlib.sha256(text.encode()).hexdigest(),output_sha256=hashlib.sha256(('\n'.join(out)+'\n').encode()).hexdigest(),
        original_prefix_end=bridge_stop,new_prefix_end=len(prefix),original_lookup_interval=[start,bridge_start],
        unchanged_lookup_functions_isolated_from_encoded_data=True,
        balanced_interface=interface,decode_temporaries=[20,21],decode_temporaries_are_erased_address_slots=True,
        all_quantum_endpoint_functions_equal=True,all_independent_residual_HMR_phase_coefficients_equal=True,
        original_residual_symbols=sorted(oldphase),new_residual_symbols=sorted(newphase),
        residual_coefficients_sha256={k:hashlib.sha256(v.to_bytes((P.N+7)//8,'little')).hexdigest()for k,v in oldphase.items()},
        all_new_measurement_coefficients_zero=True,changed_classical_slots_dead_before_unconditional_overwrite=changed_bits,
        suffix_byte_identical=True,original_prefix_measurements=len(oldhmrs),new_prefix_measurements=len(newhmrs),
        old_Q=old.num_qubits,named_Q=new.num_qubits,peak_live_before_recolor=max(counts),intervals_above63=ranges,
        old_static_toffolis=oldst.num_toffoli_like,new_static_toffolis=newst.num_toffoli_like,
        extra_unconditional_toffolis=3,T=newst.num_t_like,fine=newst.num_z_pow(min_clifford_hierarchy_level=4),
        whole_submission=True,official_verified=False)
    return out,proof


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',type=Path,default=ROOT/'round7_root/native64_overlap71_rank9.kmx')
    ap.add_argument('--output',type=Path,default=ROOT/'round7_arithmetic/balanced_native')
    a=ap.parse_args();out,proof=transform(a.input.read_text().splitlines())
    text='\n'.join(out)+'\n';a.output.with_suffix('.kmx').write_text(text)
    km.Circuit(text).to_file(a.output.with_suffix('.kmb'),format='kmb')
    proof['kmb_sha256']=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest()
    a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n')
    print(json.dumps(proof,indent=2),flush=True)


if __name__=='__main__':main()
