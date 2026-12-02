#!/usr/bin/env python3
"""Splice a certified encoded-L7 prefix and stage the inverse address decode.

The junction is exact on all quantum wires. Prefix-only random measurement
slots are renamed above the destination suffix, and native SWAPs are expanded
before invoking the legacy full-domain bitset collector.
"""
from pathlib import Path
import argparse, gzip, hashlib, json, re, sys

ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT/'round7_arithmetic'))
import stage_address as S


def digest(text): return hashlib.sha256(text.encode()).hexdigest()


def transform(lines, prefix_lines, cert, canonical_lines, stage_cert):
    canonical = '\n'.join(canonical_lines)+'\n'
    assert digest(canonical) == cert['source_sha256']
    assert cert['status'] == 'EXACT_FULL_DOMAIN_PASS'
    assert cert['full_domain_inputs'] == S.E.N
    assert cert['all_measurement_phase_coefficients_zero']
    assert cert['all_post_inner_wires_match_original']
    assert digest('\n'.join(prefix_lines)+'\n') == cert['output_sha256']
    old_cut = cert['component']['late']
    new_cut = len(prefix_lines)-len(canonical_lines)+old_cut
    assert prefix_lines[new_cut:] == canonical_lines[old_cut:]
    assert lines[:old_cut] == canonical_lines[:old_cut]
    prefix = prefix_lines[:new_cut]
    old_bits = set(map(int,re.findall(r'\bb(\d+)\b','\n'.join(canonical_lines))))
    new_bits = set(map(int,re.findall(r'\bb(\d+)\b','\n'.join(prefix))))-old_bits
    highest = max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))
    rename = {old:highest+i+1 for i,old in enumerate(sorted(new_bits))}
    prefix = [re.sub(r'\bb(\d+)\b',lambda m:'b'+str(rename.get(int(m[1]),int(m[1]))),l)for l in prefix]
    expanded=[];swaps=0
    for line in prefix:
        p=line.split()
        if p[0]=='SWAP':
            assert len(p)==3
            a,b=p[1:]
            expanded += [f'CX {a} {b}',f'CX {b} {a}',f'CX {a} {b}']
            swaps+=1
        else: expanded.append(line)
    combined=expanded+lines[old_cut:]
    before=S.E.states_at(canonical_lines,old_cut)
    after=S.E.states_at(combined,len(expanded))
    n=max(len(before),len(after));before += [0]*(n-len(before));after += [0]*(n-len(after))
    assert before==after, [(q,(a^b).bit_count())for q,(a,b)in enumerate(zip(before,after))if a!=b]
    out,staged=S.transform(combined,stage_cert)
    return out,dict(status='EXACT_FULL_DOMAIN_PASS',full_domain_inputs=S.E.N,
                    original_prefix_stop=old_cut,new_prefix_stop=new_cut,
                    expanded_prefix_stop=len(expanded),native_swaps_expanded=swaps,
                    fresh_measurement_slot_renaming=rename,
                    all_wire_junction_equal=True,prefix_independent_measurement_proof=cert['status'],
                    initial_lookup_toffolis=cert['new_lookup_toffolis'],
                    initial_lookup_outputs=cert['new_lookup_outputs'],
                    destination_source_sha256=digest('\n'.join(lines)+'\n'),
                    encoded_prefix_source_sha256=cert['output_sha256'],
                    staged_address=staged,output_sha256=digest('\n'.join(out)+'\n'))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',type=Path,default=ROOT/'build/joint.logical.kmx')
    ap.add_argument('--prefix',type=Path,default=ROOT/'round7_memory/l7_initial_pool40.logical.kmx')
    ap.add_argument('--prefix-certificate',type=Path,default=ROOT/'round7_memory/l7_initial_pool40.certificate.json.gz')
    ap.add_argument('--stage-certificate',type=Path,default=ROOT/'round7_arithmetic/staged_address.certificate.json')
    ap.add_argument('--canonical',type=Path,default=ROOT/'build/joint.logical.kmx')
    ap.add_argument('--output',type=Path,required=True)
    a=ap.parse_args()
    raw=a.prefix_certificate.read_bytes()
    cert=json.loads(gzip.decompress(raw)if a.prefix_certificate.suffix=='.gz'else raw)
    out,proof=transform(a.input.read_text().splitlines(),a.prefix.read_text().splitlines(),cert,
                        a.canonical.read_text().splitlines(),json.loads(a.stage_certificate.read_text()))
    a.output.with_suffix('.logical.kmx').write_text('\n'.join(out)+'\n')
    a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n')
    print(json.dumps(proof,indent=2),flush=True)


if __name__=='__main__':main()
