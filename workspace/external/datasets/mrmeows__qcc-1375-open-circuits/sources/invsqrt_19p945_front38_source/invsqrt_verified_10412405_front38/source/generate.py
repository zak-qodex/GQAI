#!/usr/bin/env python3
"""Deterministically replay the two new stages and optionally run full verification.

The inherited 32-stage source pipeline and frozen checkpoint are in baseline/.
This entry point replays the new lookup and shared-curvature stages, not a SAT
search. All exact boundary/measurement checks run before the output hash check.
"""
from pathlib import Path
import argparse,hashlib,json,os,platform,subprocess,sys,time
ROOT=Path(__file__).resolve().parent
B=ROOT/'baseline'
EXPECTED='30b3cf3c9c4caa02b15c96425650f4632a8cbd5976cc1fcbce387d3c5a5a8db7'
SOURCE='76db8e8c1526bdb8def9ceaa7023d535bb97dfe5d5d3f9d73cfc7991c0adf494'
VERIFIER='ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output-dir',type=Path,default=ROOT/'rebuilt')
    ap.add_argument('--verify',action='store_true')
    ap.add_argument('--max-workers',type=int,default=3)
    args=ap.parse_args();out=args.output_dir.resolve();out.mkdir(parents=True,exist_ok=True)
    if args.max_workers<1:ap.error('--max-workers must be positive')
    assert sha(B/'invsqrt.kmx')==SOURCE,'Frozen source hash mismatch'
    assert sha(B/'official/invsqrt/verify_submission_invsqrt.py')==VERIFIER,'Verifier hash mismatch'
    import lookup_stage,curvature_stage
    t=time.monotonic()
    lookup_stage.build(B/'invsqrt.kmx',ROOT/'lookup_certificate.json.gz',out/'lookup186')
    curvature_stage.build(out/'lookup186.kmx',ROOT/'curvature_certificate.json',out/'invsqrt')
    actual=sha(out/'invsqrt.kmb');assert actual==EXPECTED,(actual,EXPECTED)
    receipt={'status':'BYTE_IDENTICAL_REPRODUCTION_PASS','python':platform.python_version(),
        'platform':platform.platform(),'source_kmx_sha256':SOURCE,'circuit_sha256':actual,
        'packaged_circuit_sha256':sha(ROOT/'invsqrt.kmb'),'official_verifier_sha256':VERIFIER,
        'seconds':time.monotonic()-t,'reproduction_scope':'Both new deterministic stages replayed from the included frozen 32-stage checkpoint; inherited stages are included but were not replayed by this command.'}
    (out/'reproduction.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print('BYTE_IDENTICAL_REPRODUCTION_PASS',actual,flush=True)
    if args.verify:
        env=dict(os.environ,PYTHONPATH=str(B/'official/kickmix'),OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
        with (out/'official_full_verify.json').open('w')as f:
            subprocess.run([sys.executable,str(B/'official/invsqrt/verify_submission_invsqrt.py'),
                str(out/'invsqrt.kmb'),'--max-workers',str(args.max_workers)],cwd=B,env=env,stdout=f,check=True)
        report=json.loads((out/'official_full_verify.json').read_text())
        assert report['status']=='PASS'and report['verified_shots']==200540928 and report['circuit_sha256']==EXPECTED
        print(json.dumps(report,indent=2))
if __name__=='__main__':main()
