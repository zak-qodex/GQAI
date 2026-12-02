#!/usr/bin/env python3
"""Replace the selected physical balanced decoder with its five-product form.

The output frame is extracted from the four existing exponent-phase repairs.
Only the decoder before the first high-phase Z_POW is replaced. Every quantum
endpoint and independent residual HMR phase is checked over the legal domain.
"""
from pathlib import Path
import argparse,hashlib,json,re,sys

ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path[:0]=[str(ROOT/d)for d in ['round7_arithmetic','round7_phase']]
import balanced_decoder5 as D
import integrate_balanced as I
import address_inplace_physical as A
P,B,km=I.P,I.B,I.km


def transform(lines):
    text='\n'.join(lines)+'\n'
    stop=next(i for i,l in enumerate(lines)if l.startswith('Z_POW '))
    anchors=[i for i,l in enumerate(lines[:stop])if re.fullmatch(r'HMR q\d+ b327',l)]
    assert len(anchors)==1
    start=anchors[0]+1;old=lines[start:stop]
    repairs=old[-4:]
    assert all(re.fullmatch(r'Z q\d+ if b\d+',l)for l in repairs)
    outputs=[P.qs(l)[0]for l in repairs]
    old_exponent=[int(P.BRE.findall(l)[0])for l in repairs]
    b0,b1,F,h=outputs
    assert len(set(outputs))==len(set(old_exponent))==4
    assert [l.split()[0]for l in old[:4]]==['CX','CX','CCX','CCX']
    assert P.qs(old[0])[0]==0 and P.qs(old[1])[0]==1
    assert P.qs(old[3])[0]==F
    assert sum(l.split()[0]in ['CCX','CSWAP','CCZ']for l in old)==6
    entry=A.full_at(lines,start)
    assert entry[F] and all(not entry[q]for q in [b0,b1,h])
    fresh=1+max(map(int,P.BRE.findall(text)))
    bits=dict(decode_or=fresh,old_exponent=old_exponent)
    new=D.decode5_gates(bits,F=F,b1=b1,h=h,b0=b0)
    prefix=lines[:start]+new;nq=1+max(P.qs(text))
    labels=[f'source:{i}'for i in range(start)]
    oldstate,oldphase,oldbits,oldhmrs=I.phase_prefix(lines[:stop],labels+[f'olddecode:{i}'for i in range(len(old))],nq)
    newstate,newphase,newbits,newhmrs=I.phase_prefix(prefix,labels+[f'newdecode:{i}'for i in range(len(new))],nq)
    assert oldstate==newstate,('endpoint',[(q,(a^b).bit_count())for q,(a,b)in enumerate(zip(oldstate,newstate))if a!=b])
    assert oldphase==newphase,('residual phase',[(k,(oldphase.get(k,0)^newphase.get(k,0)).bit_count())
        for k in set(oldphase)|set(newphase)if oldphase.get(k)!=newphase.get(k)])
    changed=[b for b in set(oldbits)|set(newbits)if oldbits.get(b)!=newbits.get(b)]
    for bit in changed:assert P.next_write_before_read(lines,stop,str(bit)),('live changed bit',bit)
    out=prefix+lines[stop:];outtext='\n'.join(out)+'\n'
    oldc,newc=km.Circuit(text),km.Circuit(outtext)
    oldst,newst=oldc.operation_statistics(),newc.operation_statistics()
    assert newst.num_toffoli_like==oldst.num_toffoli_like-1
    assert oldst.num_t_like==newst.num_t_like==1
    assert oldst.num_z_pow(min_clifford_hierarchy_level=4)==newst.num_z_pow(min_clifford_hierarchy_level=4)==44
    assert oldc.num_qubits==newc.num_qubits==63
    oc,nc=B.live_count(lines),B.live_count(out);assert max(nc)<=63,max(nc)
    proof=dict(status='EXACT_FULL_DOMAIN_PHYSICAL_DECODER_REPLACEMENT',full_domain_inputs=P.N,
        source_sha256=hashlib.sha256(text.encode()).hexdigest(),output_sha256=hashlib.sha256(outtext.encode()).hexdigest(),
        component_source_sha256=hashlib.sha256((ROOT/'round7_phase/balanced_decoder5.py').read_bytes()).hexdigest(),
        original_interval=[start,stop],new_interval=[start,len(prefix)],
        physical_frame=dict(F=F,b0=b0,b1=b1,h=h),old_exponent_repair_bits=old_exponent,
        fresh_G_measurement_bit=fresh,three_decoder_slots_zero_at_entry=True,
        old_gates=old,new_gates=new,old_decoder_products=6,new_decoder_products=5,
        all_quantum_endpoint_functions_equal=True,all_independent_residual_HMR_phase_coefficients_equal=True,
        all_new_measurement_phase_coefficients_zero=True,unchanged_residual_symbols=sorted(oldphase),
        changed_classical_slots_dead_before_unconditional_overwrite=changed,
        no_input_dependent_measurement_branches=True,prefix_before_decoder_byte_identical=True,suffix_byte_identical=True,
        Q=63,old_global_live_peak=max(oc),new_global_live_peak=max(nc),
        old_decoder_live_peak=max(oc[start:stop]),new_decoder_live_peak=max(nc[start:len(prefix)]),
        old_static_toffolis=oldst.num_toffoli_like,new_static_toffolis=newst.num_toffoli_like,
        unconditional_toffoli_saving=1,T=newst.num_t_like,fine=44,
        old_prefix_HMR_count=len(oldhmrs),new_prefix_HMR_count=len(newhmrs),official_verified=False)
    return out,proof


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',type=Path,default=ROOT/'round7_root/balanced63_joint16_clean.kmx')
    ap.add_argument('--output',type=Path,default=ROOT/'round7_arithmetic/balanced63_decoder5')
    a=ap.parse_args();out,proof=transform(a.input.read_text().splitlines());text='\n'.join(out)+'\n'
    a.output.with_suffix('.kmx').write_text(text);km.Circuit(text).to_file(a.output.with_suffix('.kmb'),format='kmb')
    proof['kmb_sha256']=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest()
    a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n')
    print(json.dumps(proof,indent=2),flush=True)


if __name__=='__main__':main()
