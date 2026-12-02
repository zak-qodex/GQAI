#!/usr/bin/env python3
"""Reproduce the selected64-qubit circuit from the frozen L6 text boundary.

Every decoder/cache choice is frozen. The construction performs exact
component checks and compares every circuit stage with its recorded hash.
The optional verifier uses all legal inputs and the default64 shots.
"""
from pathlib import Path
import argparse,gzip,hashlib,json,os,shutil,subprocess,sys,time
ROOT=Path(__file__).resolve().parent

def digest(path,compressed=False):
    data=path.read_bytes()
    return hashlib.sha256(gzip.decompress(data)if compressed else data).hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--work-dir',type=Path,default=ROOT/'rebuild_work')
    p.add_argument('--output',type=Path,default=ROOT/'rebuilt/invsqrt.kmb')
    p.add_argument('--verify',action='store_true')
    p.add_argument('--max-workers',type=int,default=8)
    a=p.parse_args()
    if sys.version_info[:2]!=(3,13):raise SystemExit('The official SDK requires CPython3.13 on Linux x86-64.')
    work=a.work_dir.resolve();work.mkdir(parents=True,exist_ok=True)
    if not work.is_relative_to(ROOT):raise SystemExit('--work-dir must be inside this extracted package.')
    output=a.output.resolve();output.parent.mkdir(parents=True,exist_ok=True)
    config=json.loads((ROOT/'build_config.json').read_text())
    for name,expected in config['frozen_inputs'].items():assert digest(ROOT/name)==expected,('Frozen input mismatch',name)
    env=dict(os.environ,PYTHONPATH=str(ROOT/'official/kickmix'),PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    records=[]
    def run(name,script,args,path,compressed=False):
        started=time.monotonic();log=work/(name+'.log')
        print('RUN',name,flush=True)
        with log.open('w')as f:
            proc=subprocess.run([sys.executable,'-B','-u',str(ROOT/script)]+list(map(str,args)),cwd=ROOT,env=env,stdout=f,stderr=subprocess.STDOUT)
        if proc.returncode:
            print(log.read_text()[-10000:],file=sys.stderr);raise SystemExit(f'{name} failed; see {log}')
        actual=digest(path,compressed);assert actual==config['stages'][name],(name,actual,config['stages'][name])
        records.append(dict(stage=name,sha256=actual,seconds=time.monotonic()-started))
        print('MATCH',name,actual,flush=True)
    names=['regroup','joint','park44','park42','prefix189','composed','allocated','sparse','retimed','commuted','phasecarry','finalized','deferred','clean','cached','conjugated','crosscached','lookup188','selected']
    s={name:work/name for name in names}
    run('01_regroup','round6_arithmetic/regroup_low_outer.py',[ROOT/'round5_phase/l6_exact.logical.kmx',s['regroup'],'--virtual-top','--borrow-bias','--swap-rows','f0'],s['regroup'].with_suffix('.logical.kmx'))
    run('02_joint','round6_arithmetic/refine_l6_joint.py',['--input',s['regroup'].with_suffix('.logical.kmx'),'--certificate',ROOT/'round6_arithmetic/l6_regroup5_f0_joint.certificate.json','--output',s['joint']],s['joint'].with_suffix('.logical.kmx'))
    run('03_park44','round7_arithmetic/park_outer_top.py',[s['joint'].with_suffix('.logical.kmx'),s['park44'],'--whole-merge'],s['park44'].with_suffix('.logical.kmx'))
    run('04_park42','round7_arithmetic/park_second_top.py',[s['park44'].with_suffix('.logical.kmx'),s['park42'],'--whole-merge'],s['park42'].with_suffix('.logical.kmx'))
    run('05_prefix189','round7_memory/coded_initial_lookup.py',['--input',s['joint'].with_suffix('.logical.kmx'),'--component',ROOT/'round7_memory/l7_coded9.certificate.json','--pool','40','--certificate',ROOT/'round7_memory/l7_initial_pool40.certificate.json.gz','--output',s['prefix189']],s['prefix189'].with_suffix('.logical.kmx'))
    run('06_compose','round7_arithmetic/compose_initial_l7.py',['--input',s['park42'].with_suffix('.logical.kmx'),'--prefix',s['prefix189'].with_suffix('.logical.kmx'),'--prefix-certificate',s['prefix189'].with_suffix('.certificate.json.gz'),'--stage-certificate',ROOT/'round7_arithmetic/staged_address.certificate.json','--canonical',s['joint'].with_suffix('.logical.kmx'),'--output',s['composed']],s['composed'].with_suffix('.logical.kmx'))
    run('07_allocate','round5_memory/build_l6_borrowed.py',['--input',s['composed'].with_suffix('.logical.kmx'),'--output',s['allocated'],'--cap','64'],s['allocated'].with_suffix('.raw.kmx.gz'),True)
    run('08_sparse','round7_arithmetic/park_sparse_carry.py',[s['allocated'].with_suffix('.raw.kmx.gz'),s['sparse']],s['sparse'].with_suffix('.raw.kmx.gz'),True)
    run('09_retime','round6_root/retime_erasure.py',[s['sparse'].with_suffix('.raw.kmx.gz'),s['retimed'],'--min-live','65'],s['retimed'].with_suffix('.kmx'))
    run('10_commute','round7_root/commute_phase_erasure.py',[s['retimed'].with_suffix('.kmx'),s['commuted']],s['commuted'].with_suffix('.kmx'))
    run('11_phasecarry','round7_root/erase_phase_carry.py',[s['commuted'].with_suffix('.kmx'),s['phasecarry'],'--cap','64'],s['phasecarry'].with_suffix('.kmx'))
    run('12_finalize','round5_root/finalize_compact.py',[s['phasecarry'].with_suffix('.kmx'),s['finalized']],s['finalized'].with_suffix('.kmb'))
    run('13_defer','round6_root/defer_phase.py',[s['finalized'].with_suffix('.kmx'),s['deferred'],'--quadratic-stride','8'],s['deferred'].with_suffix('.kmb'))
    run('14_cleanup','gate/exact_opt.py',[s['deferred'].with_suffix('.kmx'),s['clean'].with_suffix('.kmx'),'--simplify-zero','--decompose-swaps'],s['clean'].with_suffix('.kmb'))
    run('15_cache','round7_root/replay_cache.py',['--input',s['clean'].with_suffix('.kmx'),'--output',s['cached'],'--certificate',ROOT/'certificates/cache64.json'],s['cached'].with_suffix('.kmb'))
    run('16_conjugate','round7_root/conjugate_product.py',[s['cached'].with_suffix('.kmx'),s['conjugated']],s['conjugated'].with_suffix('.kmb'))
    run('17_cross_cache','round7_phase/cross_context_cache.py',['--input',s['conjugated'].with_suffix('.kmx'),'--certificate',ROOT/'round7_phase/cross_cached64_quad.proof.json','--output',s['crosscached']],s['crosscached'].with_suffix('.kmb'))
    run('18_lookup188','round7_memory/apply_refined_l7_lookup.py',['--input',s['crosscached'].with_suffix('.kmx'),'--certificate',ROOT/'round7_memory/l7_initial188_pool40.certificate.json.gz','--output',s['lookup188']],s['lookup188'].with_suffix('.kmb'))
    run('19_final_cleanup','gate/exact_opt.py',[s['lookup188'].with_suffix('.kmx'),s['selected'].with_suffix('.kmx'),'--simplify-zero','--decompose-swaps'],s['selected'].with_suffix('.kmb'))
    assert digest(s['selected'].with_suffix('.kmx'))==config['selected_kmx_sha256']
    shutil.copy2(s['selected'].with_suffix('.kmb'),output);shutil.copy2(s['selected'].with_suffix('.kmx'),output.with_suffix('.kmx'))
    report=dict(status='BYTE_IDENTICAL',kmb_sha256=digest(output),kmx_sha256=digest(output.with_suffix('.kmx')),stages=records)
    output.with_suffix('.reproduction.json').write_text(json.dumps(report,indent=2)+'\n')
    print('BYTE_IDENTICAL',output,digest(output),flush=True)
    if a.verify:
        path=output.with_suffix('.full_verify.json')
        with path.open('w')as f:subprocess.run([sys.executable,'-B','-u',str(ROOT/'official/invsqrt/verify_submission_invsqrt.py'),str(output),'--max-workers',str(a.max_workers)],cwd=ROOT,env=env,stdout=f,check=True)
        result=json.loads(path.read_text());assert result['status']=='PASS'and result['verified_shots']==200540928 and result['circuit_sha256']==digest(output)
        print('OFFICIAL_FULL_PASS',json.dumps(result),flush=True)

if __name__=='__main__':main()
