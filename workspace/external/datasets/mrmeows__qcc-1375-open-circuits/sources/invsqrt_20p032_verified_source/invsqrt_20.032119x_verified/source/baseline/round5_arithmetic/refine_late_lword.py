#!/usr/bin/env python3
"""Try neutral shared-product moves using the existing exact minrank forms."""
from pathlib import Path
import argparse
import hashlib
import json
import shutil
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'round5_arithmetic'))
import delay_lword_inner as L


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input',type=Path);ap.add_argument('output',type=Path)
    ap.add_argument('--result',type=Path,default=ROOT/'round5_arithmetic/two_shift_lateL.logical.certificate.minrank.result')
    ap.add_argument('--trials',type=int,default=80)
    args=ap.parse_args()
    source_result=args.result.resolve()
    def reuse(command,**kwargs):
        assert Path(command[0])==ROOT/'round4_root/minrank'
        shutil.copyfile(source_result,command[2])
    L.subprocess.run=reuse
    original=L.J.shared_factor
    L.J.shared_factor=lambda mats,n,rng,wide=False:original(mats,n,rng,wide=wide,neutral=True)
    certificate=L.fit(json.loads((ROOT/'round5_arithmetic/late_lword_probe.json').read_text()),
                      args.output.with_suffix('.certificate.json'),seconds=0,trials=args.trials)
    certificate['reused_minrank_result_sha256']=hashlib.sha256(source_result.read_bytes()).hexdigest()
    certificate['refinement']='Neutral shared-product moves; no new rank search.'
    args.output.with_suffix('.certificate.json').write_text(json.dumps(certificate,indent=2)+'\n')
    out,report=L.transform(args.input.read_text().splitlines(),certificate,
                           json.loads((ROOT/'round4_root/shared51_late20.build.json').read_text()))
    args.output.write_text('\n'.join(out)+'\n')
    report['output_sha256']=hashlib.sha256(args.output.read_bytes()).hexdigest()
    args.output.with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2),flush=True)


if __name__=='__main__':main()
