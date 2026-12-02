#!/usr/bin/env python3
"""Rebuild the rejected 64-qubit research candidate and verify its exact pins."""
from pathlib import Path
import argparse,hashlib,json,os,subprocess,sys
R=Path(__file__).resolve().parent
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,default=R/'rebuilt/invsqrt');a=p.parse_args()
for rel,want in json.loads((R/'PINS.json').read_text()).items():
 if hashlib.sha256((R/rel).read_bytes()).hexdigest()!=want:raise RuntimeError('Pin mismatch: '+rel)
a.out.parent.mkdir(parents=True,exist_ok=True)
env=dict(os.environ,OPENBLAS_NUM_THREADS='1')
subprocess.run([sys.executable,str(R/'tools/phase_history.py'),'--base',str(R/'baseline'),'--all-gates','--cap','64','--greedy','--output',str(a.out.resolve())],env=env,check=True)
r=json.loads(a.out.with_suffix('.json').read_text())
assert (r['Q'],r['static_toffolis'],r['fine'])==(64,1440,41)
assert r['sha256']=='a5c447ef6fd3e2fd61a7b5302ea21c1762d4bdd7bc628d8c7b3991a216bad253'
print('BYTE_IDENTICAL_REBUILD; rejected on total cost, not an official verifier PASS')
