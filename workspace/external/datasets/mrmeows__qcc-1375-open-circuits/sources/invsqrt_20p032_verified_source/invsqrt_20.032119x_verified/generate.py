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
    for script in ['build_partial_merge.py','trim_partial_tail.py','cache_late_curvature.py','replay_history.py','cache_normalization_sequential.py','apply_curvature52_to_pass12.py']:
        subprocess.run([sys.executable,'-B',str(ROOT/'compiler'/script)],cwd=ROOT,env=env,check=True)
    subprocess.run([sys.executable,'-B',str(ROOT/'compiler/factor_deferred_product.py'),str(ROOT/'compiler/partial3_cached_curvature52_normstream.kmx'),str(ROOT/'compiler/partial3_cached_curvature51_normstream')],cwd=ROOT,env=env,check=True)
    check(ROOT/'proofs/frozen_front.block.kmx',CFG['frozen_front_block_sha256'])
    subprocess.run([sys.executable,'-B',str(ROOT/'compiler/audit_physical_frontier.py'),str(ROOT/'compiler/partial3_cached_curvature51_normstream.kmx'),str(ROOT/'compiler/front_interface.json'),'--start','18340','--stop','19650'],cwd=ROOT,env=env,check=True)
    subprocess.run([sys.executable,'-B',str(ROOT/'compiler/replay_frontier_component.py'),str(ROOT/'compiler/front_interface.json'),str(ROOT/'compiler/frozen_front.json'),str(ROOT/'compiler/frozen_front.block.kmx'),'--compare',str(ROOT/'proofs/frozen_front.block.kmx')],cwd=ROOT,env=env,check=True)
    subprocess.run([sys.executable,'-B',str(ROOT/'compiler/compose_phase_clean_front.py'),str(ROOT/'compiler/front_interface.json'),str(ROOT/'compiler/frozen_front'),str(ROOT/'compiler/partial3_front38_phase_clean')],cwd=ROOT,env=env,check=True)
    subprocess.run([sys.executable,'-B',str(ROOT/'compiler/audit_front_phase_clean_global.py'),'--candidate',str(ROOT/'compiler/partial3_front38_phase_clean.kmx'),'--output',str(ROOT/'compiler/front38_global.proof.json')],cwd=ROOT,env=env,check=True)
    for name,expected in CFG['frozen_new_data_sha256'].items():check(ROOT/'compiler'/name,expected)
    subprocess.run([sys.executable,'-B',str(ROOT/'compiler/build_retained_seed_phase7.py'),'--source',str(ROOT/'compiler/partial3_front38_phase_clean.kmx'),'--interface',str(ROOT/'compiler/retained_derivative_phase_interface.json'),'--graph',str(ROOT/'compiler/retained_seed7_cleanup.json'),'--output',str(ROOT/'compiler/partial3_front38_retained_phase7')],cwd=ROOT,env=env,check=True)
    subprocess.run([sys.executable,'-B',str(ROOT/'compiler/audit_front_phase_clean_global.py'),'--candidate',str(ROOT/'compiler/partial3_front38_retained_phase7.kmx'),'--output',str(ROOT/'compiler/phase7_global.proof.json'),'--prefix-end','46152'],cwd=ROOT,env=env,check=True)
    subprocess.run([sys.executable,'-B',str(ROOT/'compiler/build_norm_gray_prefix.py'),'--source',str(ROOT/'compiler/partial3_front38_retained_phase7.kmx'),'--output',str(ROOT/'compiler/partial3_front38_phase7_graynorm')],cwd=ROOT,env=env,check=True)
    subprocess.run([sys.executable,'-B',str(ROOT/'compiler/build_guard_e1_phase.py'),'--source',str(ROOT/'compiler/partial3_front38_phase7_graynorm.kmx'),'--fit-report',str(ROOT/'compiler/f15_guard_exponent_recode.json'),'--parity','e1,e2','--output',str(ROOT/'compiler/invsqrt20_phase7_graynorm_guard')],cwd=ROOT,env=env,check=True)
    out=ROOT/'rebuilt';out.mkdir(exist_ok=True)
    for suffix in ['kmx','kmb']:
        p=ROOT/'compiler'/('invsqrt20_phase7_graynorm_guard.'+suffix)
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
