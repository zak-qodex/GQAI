#!/usr/bin/env python3
"""Reproduce a frozen invsqrt construction and optionally run the full verifier."""
from pathlib import Path
import argparse,gzip,hashlib,json,os,shutil,subprocess,sys,time
ROOT=Path(__file__).resolve().parent


def digest(path,compressed=False):
    data=path.read_bytes()
    return hashlib.sha256(gzip.decompress(data) if compressed else data).hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--work-dir',type=Path,default=ROOT/'rebuild_work')
    p.add_argument('--output',type=Path,default=ROOT/'rebuilt/invsqrt.kmb')
    p.add_argument('--verify',action='store_true')
    p.add_argument('--max-workers',type=int,default=8)
    a=p.parse_args()
    if sys.version_info[:2]!=(3,13):raise SystemExit('Use CPython3.13 on Linux x86-64 for the included official SDK.')
    work=a.work_dir.resolve();output=a.output.resolve()
    if not work.is_relative_to(ROOT):raise SystemExit('--work-dir must be inside this extracted package.')
    work.mkdir(parents=True,exist_ok=True);output.parent.mkdir(parents=True,exist_ok=True)
    config=json.loads((ROOT/'build_config.json').read_text())
    for name,expected in config['frozen_inputs'].items():assert digest(ROOT/name)==expected,('Frozen input mismatch',name)
    env=dict(os.environ,PYTHONPATH=str(ROOT/'official/kickmix'),PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    records=[]
    def expand(text):return text.format(root=str(ROOT),work=str(work))
    for stage in config['stages']:
        name=stage['name'];started=time.monotonic();log=work/(name+'.log')
        print('RUN',name,flush=True)
        command=[sys.executable,'-B','-u',str(ROOT/stage['script'])]+[expand(v) for v in stage['args']]
        with log.open('w') as f:result=subprocess.run(command,cwd=ROOT,env=env,stdout=f,stderr=subprocess.STDOUT)
        if result.returncode:
            print(log.read_text()[-10000:],file=sys.stderr);raise SystemExit(f'{name} failed; see {log}')
        actual=digest(Path(expand(stage['output'])),stage.get('compressed',False))
        assert actual==stage['sha256'],(name,actual,stage['sha256'])
        records.append(dict(stage=name,sha256=actual,seconds=time.monotonic()-started))
        print('MATCH',name,actual,flush=True)
    final=Path(expand(config['selected_output']))
    assert digest(final)==config['selected_kmb_sha256']
    assert digest(final.with_suffix('.kmx'))==config['selected_kmx_sha256']
    shutil.copy2(final,output);shutil.copy2(final.with_suffix('.kmx'),output.with_suffix('.kmx'))
    report=dict(status='BYTE_IDENTICAL',kmb_sha256=digest(output),kmx_sha256=digest(output.with_suffix('.kmx')),stages=records)
    output.with_suffix('.reproduction.json').write_text(json.dumps(report,indent=2)+'\n')
    print('BYTE_IDENTICAL',output,digest(output),flush=True)
    if a.verify:
        path=output.with_suffix('.full_verify.json')
        with path.open('w') as f:subprocess.run([sys.executable,'-B','-u',str(ROOT/'official/invsqrt/verify_submission_invsqrt.py'),str(output),'--max-workers',str(a.max_workers)],cwd=ROOT,env=env,stdout=f,check=True)
        result=json.loads(path.read_text());assert result['status']=='PASS' and result['verified_shots']==200540928 and result['circuit_sha256']==digest(output)
        print('OFFICIAL_FULL_PASS',json.dumps(result),flush=True)


if __name__=='__main__':main()
