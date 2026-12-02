"""Rebuild exact submitted bytes and rerun both complete-domain identities."""
from pathlib import Path
import argparse,hashlib,json,os,shutil,subprocess,sys
ROOT=Path(__file__).resolve().parent
CFG=json.loads((ROOT/'build_config.json').read_text())
def check(path,expected):
    got=hashlib.sha256(path.read_bytes()).hexdigest()
    assert got==expected,(str(path),got,expected)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--verify',action='store_true');ap.add_argument('--max-workers',type=int,default=4);a=ap.parse_args()
    check(ROOT/'source/invsqrt.kmx',CFG['source_kmx_sha256'])
    check(ROOT/'source/baseline/official/kickmix/kickmix.so',CFG['official_kickmix_sha256'])
    verifier=ROOT/'source/baseline/official/invsqrt/verify_submission_invsqrt.py'
    check(verifier,CFG['official_verifier_sha256'])
    env=os.environ.copy();env['OPENBLAS_NUM_THREADS']='1';env['OMP_NUM_THREADS']='1'
    for script in ['build_partial_merge.py','trim_partial_tail.py','cache_late_curvature.py','replay_history.py','cache_normalization_sequential.py']:
        subprocess.run([sys.executable,'-B',str(ROOT/'compiler'/script)],cwd=ROOT,env=env,check=True)
    out=ROOT/'rebuilt';out.mkdir(exist_ok=True)
    for suffix in ['kmx','kmb']:
        p=ROOT/'compiler'/('partial3_cached_normstream.'+suffix)
        check(p,CFG['selected_'+suffix+'_sha256'])
        shutil.copy2(p,out/('invsqrt.'+suffix))
        assert p.read_bytes()==(ROOT/('invsqrt.'+suffix)).read_bytes()
    rec={'status':'BYTE_FOR_BYTE_REPRODUCTION_PASS','kmb_sha256':CFG['selected_kmb_sha256'],'kmx_sha256':CFG['selected_kmx_sha256'],'component_inputs':3133452}
    (out/'reproduction.json').write_text(json.dumps(rec,indent=2)+'\n');print(json.dumps(rec,indent=2),flush=True)
    if a.verify:
        env['PYTHONPATH']=str(ROOT/'source/baseline/official/kickmix')
        with (out/'official_full_verify.json').open('w') as stdout,(out/'official_full_verify.stderr').open('w') as stderr:
            subprocess.run([sys.executable,str(verifier),str(out/'invsqrt.kmb'),'--max-workers',str(a.max_workers)],env=env,stdout=stdout,stderr=stderr,check=True)
        print((out/'official_full_verify.json').read_text())
if __name__=='__main__':main()
