#!/usr/bin/env python3
"""Build the corrected L3 circuit, then apply the verified 68-wire trade.

This wrapper accepts build_helper.py's input/output and certificate flags.
The --two-flags and --evict-cache switches are accepted for compatibility;
both operations are always applied once by memory68_streamed.py after the L3
build. Three certified carry cuts and one reversible tail trade then reach68.
The intermediate circuit is saved beside the requested output as
<output-stem>_stage69.kmb, with build_helper's usual companion artifacts.

Reference invocation from invsqrt_work (CPython3.13 with numpy/scipy):

venv/bin/python radical_norm/build68.py radical_norm/both_reflect76.kmx out.kmb \
  --address radical_newton/address_helper_scratch.json \
  --curvature radical_phase/curvature_l3_extra4_scheduled.json \
  --phase radical_linear/both_reflect_lookup1_phasepark_l3_omit.phase_lword.json \
  --late radical_linear/structural69_delayed_l3seq.late_lword.json \
  --direct radical_newton/curvature_direct5_l3.json

Reference binary SHA256:
40e40d60fd26f3baec887da20a9f639de717c1d127e954469cfc1f599c51fa02
"""
from pathlib import Path
import argparse
import hashlib
import json
import os
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[1]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('input')
    parser.add_argument('output')
    parser.add_argument('--address',required=True)
    parser.add_argument('--curvature',required=True)
    parser.add_argument('--phase',required=True)
    parser.add_argument('--late')
    parser.add_argument('--direct')
    parser.add_argument('--two-flags',action='store_true',help='Compatibility flag; the memory stage always applies the two-flag bridge.')
    parser.add_argument('--evict-cache',action='store_true',help='Compatibility flag; the memory stage always evicts this phase cache.')
    args=parser.parse_args()

    source=Path(args.input).expanduser().resolve()
    output=Path(args.output).expanduser().resolve()
    intermediate=output.with_name(output.stem+'_stage69.kmb')
    if source in (output,intermediate):
        parser.error('Input must differ from the requested output and its stage69 intermediate.')
    output.parent.mkdir(parents=True,exist_ok=True)
    env=os.environ.copy()
    paths=[str(ROOT/'official/kickmix')]
    if env.get('PYTHONPATH'):paths.append(env['PYTHONPATH'])
    env['PYTHONPATH']=os.pathsep.join(paths)

    first=[sys.executable,str(ROOT/'radical_norm/build_helper.py'),str(source),str(intermediate)]
    for flag in ('address','curvature','phase','late','direct'):
        value=getattr(args,flag)
        if value is not None:first.extend(['--'+flag,str(Path(value).expanduser().resolve())])
    # Do not forward the compatibility switches: the second stage performs
    # these two transformations, and expects the original one-flag/live-cache
    # intermediate that produced the verified reference artifact.
    subprocess.run(first,cwd=ROOT,env=env,check=True)
    logical=intermediate.with_suffix('.logical.kmx')
    second=[sys.executable,str(ROOT/'radical_newton/memory68_streamed.py'),str(logical),str(output)]
    subprocess.run(second,cwd=ROOT,env=env,check=True)
    # The memory writer uses a .kmb suffix explicitly. Honor the exact output
    # path as build_helper does, even when it has a different suffix.
    binary=output.with_suffix('.kmb')
    if binary!=output:binary.replace(output)

    report={'source':str(source),'source_file_sha256':digest(source),
            'stage69':str(intermediate),'stage69_binary_sha256':digest(intermediate),
            'stage69_logical_sha256':digest(logical),
            'output':str(output),'binary_sha256':digest(output),
            'build_helper_command':first,'memory68_command':second,
            'two_flags_and_cache_eviction':'Applied once by memory68_streamed.py.'}
    output.with_suffix('.build68.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({'output':str(output),'binary_sha256':report['binary_sha256']},indent=2),flush=True)


if __name__=='__main__':
    main()
