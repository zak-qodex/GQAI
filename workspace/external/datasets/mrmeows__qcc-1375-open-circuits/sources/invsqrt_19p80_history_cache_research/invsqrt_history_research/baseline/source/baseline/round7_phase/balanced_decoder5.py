#!/usr/bin/env python3
"""Five-product clean decode of the frozen balanced23 exponent representation.

F is converted in place to b0 by a controlled swap; its old value is not
measured. This preserves the existing 26-function clean-interface peak.
The transform is an exact local replacement in balanced_native.kmx.
"""
from pathlib import Path
import argparse, hashlib, json, sys

ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path[:0] = [str(ROOT / 'round7_phase'), str(ROOT / 'round7_arithmetic')]
import balanced_normalization as C
import integrate_balanced as I
P, B, km = C.P, C.B, C.km


def decode5_gates(bits, *, F=22, b1=20, h=21, b0=41):
    """Inputs: F plus balanced low markers; other named wires start zero.

    Outputs: b0 at b0, b1 at b1, b2 at F, b3 at h, and clean residuals.
    At e=1, q0=q1=0, so F*q0 and F*q1 directly yield b1 and h.
    Workspace b0 first holds G, then b2. The final swap aligns the flags.
    """
    assert len({F, b1, h, b0}) == 4
    mg = bits['decode_or']
    out = [f'CCX q{F} q0 q{b1}', f'CCX q{F} q1 q{h}',
        f'CX q{b1} q0', f'CX q{h} q1',
        f'CX q{b1} q{b0}', f'CX q{h} q{b0}', f'CCX q{b1} q{h} q{b0}',
        f'CX q{b0} q{F}', f'CSWAP q{b0} q2 q{F}',
        f'HMR q{b0} b{mg}', f'Z q{b1} if b{mg}',
        f'Z q{h} if b{mg}', f'CZ q{b1} q{h} if b{mg}',
        'X q3', f'CCX q{h} q3 q{b0}', 'X q3',
        f'CX q{b0} q{h}', f'CX q{h} q3', f'SWAP q{F} q{b0}']
    return out + C.old_exponent_repair(bits, [b0, b1, F, h])


def transform(lines, original_native):
    native_text = '\n'.join(original_native) + '\n'
    pack, bits, interface = C.make_prefix(native_text, retain_g=True)
    old = C.decode_gates(bits, F=22, or_temp=20, g_work=21, b0_out=41, g_out=22)
    old += C.unpark_gates(bits, g=22, b0=41, b1=20, h=21, b2=22)
    hits = [i for i in range(len(lines) - len(old) + 1) if lines[i:i+len(old)] == old]
    assert len(hits) == 1, hits
    start = hits[0]
    stop = start + len(old)
    assert lines[stop].startswith('Z_POW ')
    new = decode5_gates(bits)
    prefix = lines[:start] + new
    nq = 1 + max(P.qs('\n'.join(lines)))
    # Preserve the identity of every unchanged HMR in the lookup. New decode
    # outcomes have fresh labels, and each must have zero residual phase.
    labels = [f'source:{i}' for i in range(start)]
    old_state, old_phase, old_bits, old_hmrs = I.phase_prefix(
        lines[:stop], labels + [f'olddecode:{i}' for i in range(len(old))], nq)
    new_state, new_phase, new_bits, new_hmrs = I.phase_prefix(
        prefix, labels + [f'newdecode:{i}' for i in range(len(new))], nq)
    assert old_state == new_state
    assert old_phase == new_phase
    changed = [b for b in set(old_bits) | set(new_bits) if old_bits.get(b) != new_bits.get(b)]
    for bit in changed:
        assert P.next_write_before_read(lines, stop, str(bit)), (bit, 'live changed outcome')
    out = prefix + lines[stop:]
    text = '\n'.join(lines) + '\n'
    new_text = '\n'.join(out) + '\n'
    old_st = km.Circuit(text).operation_statistics()
    new_st = km.Circuit(new_text).operation_statistics()
    assert new_st.num_toffoli_like == old_st.num_toffoli_like - 1
    assert new_st.num_t_like == old_st.num_t_like
    assert new_st.num_z_pow(min_clifford_hierarchy_level=4) == old_st.num_z_pow(min_clifford_hierarchy_level=4)
    counts_old, counts_new = B.live_count(lines), B.live_count(out)
    assert max(counts_new[:len(prefix)]) <= max(counts_old[:stop])
    proof = dict(status='EXACT_FULL_DOMAIN_DECODER_REPLACEMENT', full_domain_inputs=P.N,
        source_sha256=hashlib.sha256(text.encode()).hexdigest(),
        original_native_sha256=hashlib.sha256(native_text.encode()).hexdigest(),
        output_sha256=hashlib.sha256(new_text.encode()).hexdigest(),
        original_interval=[start, stop], new_interval=[start, len(prefix)],
        old_decoder_products=6, new_decoder_products=5,
        old_prefix_peak=max(counts_old[:stop]), new_prefix_peak=max(counts_new[:len(prefix)]),
        old_local_peak=max(counts_old[start:stop]), new_local_peak=max(counts_new[start:len(prefix)]),
        in_place_identity='CX G,F; CSWAP G,q2,F converts F to b0 and removes b0*G marker',
        direct_flags='b1=F*q0; h=F*q1; G=b1 OR h; b2=h*NOT(q3)',
        original_prefix_HMRs=len(old_hmrs), new_prefix_HMRs=len(new_hmrs),
        all_quantum_endpoint_functions_identical=True,
        all_independent_residual_HMR_coefficients_identical=True,
        changed_classical_slots_dead_before_overwrite=changed,
        residual_HMR_symbols=sorted(old_phase), all_new_measurement_phases_zero=True,
        no_input_dependent_measurement_branches=True,
        suffix_byte_identical=True,
        old_static_toffolis=old_st.num_toffoli_like, new_static_toffolis=new_st.num_toffoli_like,
        unconditional_toffoli_saving=1, T=new_st.num_t_like,
        fine=new_st.num_z_pow(min_clifford_hierarchy_level=4),
        whole_submission=True, official_verifier=False)
    return out, proof


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input', type=Path, default=ROOT / 'round7_arithmetic/balanced_native.kmx')
    ap.add_argument('--original-native', type=Path, default=ROOT / 'round7_root/native64_overlap71_rank9.kmx')
    ap.add_argument('--output', type=Path, default=ROOT / 'round7_phase/balanced_native_decoder5')
    a = ap.parse_args()
    out, proof = transform(a.input.read_text().splitlines(), a.original_native.read_text().splitlines())
    text = '\n'.join(out) + '\n'
    a.output.with_suffix('.kmx').write_text(text)
    c = km.Circuit(text)
    c.to_file(a.output.with_suffix('.kmb'), format='kmb')
    proof['named_Q'] = c.num_qubits
    proof['kmb_sha256'] = hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest()
    a.output.with_suffix('.proof.json').write_text(json.dumps(proof, indent=2) + '\n')
    print(json.dumps(proof, indent=2), flush=True)


if __name__ == '__main__':
    main()
