#!/usr/bin/env python3
"""Place exact erasure rewrites before the existing memory schedule."""
from pathlib import Path
import argparse
import hashlib
import json
import os
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[1]
os.chdir(ROOT)
sys.path[:0]=[str(ROOT/d)for d in ('round5_arithmetic','round3_memory','radical_norm','radical_phase','qubit','official/kickmix')]
import kickmix as km
import early_target_erasure as E
import affine_erasure as A
import phase_carry_park
import memory67_relaxed as M


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('paths',nargs='+',type=Path)
    ap.add_argument('--input',dest='input_override',type=Path)
    ap.add_argument('--phase-parked',action='store_true',help='Input already includes phase_carry_park; skip that transformation.')
    ap.add_argument('--cap',type=int,default=67)
    args=ap.parse_args()
    if args.input_override:
        assert len(args.paths)==1,'With --input, provide only the output positional path'
        input_path=args.input_override;output=args.paths[0]
    else:
        assert len(args.paths)==2,'Provide INPUT OUTPUT or --input INPUT OUTPUT'
        input_path,output=args.paths
    output.parent.mkdir(exist_ok=True,parents=True)
    source=input_path.read_text();lines,erasure=E.transform(source.splitlines())
    affine=[]
    while True:
        found,reasons=A.scan(lines,32,40000,True)
        print('AFFINE',len(found),reasons,flush=True)
        if not found:break
        choice=max(found,key=lambda c:(c['removed_toffolis'],-len(c['targets']),-c['start']))
        lines,change=A.transform_one(lines,choice);affine.append(change)
    logical=output.with_suffix('.logical.kmx');logical.write_text('\n'.join(lines)+'\n')
    if args.phase_parked:parking=dict(already_applied_in_source=True)
    else:lines,parking=phase_carry_park.transform(lines)
    choose=M.S.choose;trade=M.carry_trade.transform
    M.carry_trade.C.hash=lambda truth_table:truth_table
    M.S.choose=lambda l,g,ignored:choose(l,g,args.cap)
    M.carry_trade.transform=lambda l,ignored:trade(l,args.cap)
    lines,memory=M.transform('\n'.join(lines)+'\n')
    raw=output.with_suffix('.raw.kmx');raw.write_text('\n'.join(lines)+'\n')
    env=dict(os.environ);env['PYTHONPATH']=str(ROOT/'official/kickmix')
    subprocess.run([sys.executable,'-u',str(ROOT/'gate/exact_opt.py'),str(raw),
                    str(output.with_suffix('.kmx')),'--simplify-zero','--decompose-swaps'],
                   cwd=ROOT,env=env,check=True)
    binary=output.with_suffix('.kmb');c=km.Circuit.from_file(binary);s=c.operation_statistics()
    report=dict(source=str(input_path),source_sha256=hashlib.sha256(source.encode()).hexdigest(),erasure=erasure,affine=affine,
                parking=parking,memory=memory,requested_cap=args.cap,Q=c.num_qubits,
                static_toffolis=s.num_toffoli_like,T=s.num_t_like,
                fine_rotations=s.num_z_pow(min_clifford_hierarchy_level=4),
                circuit_sha256=hashlib.sha256(binary.read_bytes()).hexdigest())
    output.with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items()if k not in ('erasure','affine','parking','memory')},indent=2),flush=True)


if __name__=='__main__':main()
