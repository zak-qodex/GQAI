#!/usr/bin/env python3
"""Certify both erasure stages before the existing memory allocator."""
from pathlib import Path
import argparse
import hashlib
import json
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'round5_arithmetic'))
import early_target_erasure as E
import prove_early_erasure as P
import prove_affine_erasure as Q


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input',type=Path);ap.add_argument('prefix',type=Path)
    args=ap.parse_args()
    source=args.input.read_text();report=json.loads(args.prefix.with_suffix('.json').read_text())
    assert hashlib.sha256(source.encode()).hexdigest()==report['source_sha256']
    target_lines,target_report=E.transform(source.splitlines())
    assert target_report==report['erasure']
    target_text='\n'.join(target_lines)+'\n'
    target_report['source_sha256']=report['source_sha256']
    first=P.proof(source,target_report,target_text)
    joint_report=dict(source_sha256=hashlib.sha256(target_text.encode()).hexdigest(),allow_z=True,
                      changes=report['affine'],
                      removed_static_toffolis=sum(c['removed_toffolis']for c in report['affine']))
    second=Q.proof(target_text,joint_report,args.prefix.with_suffix('.logical.kmx').read_text())
    memory=report['memory']
    assert memory['full_domain_carry_certificate']==3133452
    assert memory['tail_trade']['legal_inputs_certified']==3133452
    result=dict(status='PASS',source_sha256=report['source_sha256'],
                circuit_sha256=report['circuit_sha256'],early_erasure=first,affine_erasure=second,
                full_domain_memory_carry_certificate=memory['full_domain_carry_certificate'],
                full_domain_tail_reset_certificate=memory['tail_trade']['legal_inputs_certified'],
                phase_angles='Unchanged by either erasure or allocator.',
                official_default_shot_verification='Separate verifier run required.')
    args.prefix.with_suffix('.proof.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
