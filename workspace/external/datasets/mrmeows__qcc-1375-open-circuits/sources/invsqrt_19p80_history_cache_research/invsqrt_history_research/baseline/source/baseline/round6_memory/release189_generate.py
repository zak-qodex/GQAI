#!/usr/bin/env python3
"""Reproduce the selected round6 circuit from a frozen verified66Q boundary."""
from pathlib import Path
import argparse,hashlib,importlib.metadata,json,os,platform,shutil,subprocess,sys,time
ROOT=Path(__file__).resolve().parent

def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--build-dir',type=Path,default=ROOT/'build');a=ap.parse_args()
    if sys.version_info[:2]!=(3,13):raise SystemExit('The supplied official kickmix extension requires CPython3.13.')
    config=json.loads((ROOT/'build_config.json').read_text());manifest=json.loads((ROOT/'source_hashes.json').read_text())
    for relative,expected in manifest['files'].items():
        actual=digest(ROOT/relative)
        if actual!=expected:raise SystemExit(f'Frozen source hash mismatch: {relative}: {actual}')
    build=a.build_dir.resolve()
    if build==ROOT or build in [ROOT/'round5_root',ROOT/'round6_root',ROOT/'round6_memory']:
        raise SystemExit('Choose a separate output directory.')
    build.mkdir(parents=True,exist_ok=True)
    env=dict(os.environ);env.update(PYTHONPATH=str(ROOT/'official/kickmix'),PYTHONDONTWRITEBYTECODE='1',PYTHONNOUSERSITE='1',PYTHONHASHSEED='0')
    values=dict(root=str(ROOT),build=str(build));records=[];started=time.monotonic()
    for stage in config['stages']:
        command=[sys.executable,'-B','-u',str(ROOT/stage['script'])]+[s.format(**values)for s in stage['arguments']]
        log=build/(stage['name']+'.log');before=time.monotonic();print('START',stage['name'],flush=True)
        with log.open('w')as stream:
            result=subprocess.run(command,cwd=ROOT,env=env,stdout=stream,stderr=subprocess.STDOUT)
        if result.returncode:
            print('\n'.join(log.read_text().splitlines()[-40:]),file=sys.stderr)
            raise SystemExit(f'Stage failed: {stage["name"]}; see {log}')
        checked={}
        for name,expected in stage['sha256'].items():
            actual=digest(build/name);checked[name]=actual
            if actual!=expected:raise SystemExit(f'Stage hash mismatch: {name}: {actual}')
        records.append(dict(stage=stage['name'],seconds=time.monotonic()-before,command=command,sha256=checked))
        print('PASS',stage['name'],round(records[-1]['seconds'],2),'seconds',flush=True)
    final=build/config['final_artifact'];actual=digest(final)
    assert actual==config['final_sha256']
    assert final.read_bytes()==(ROOT/'invsqrt.kmb').read_bytes()
    shutil.copyfile(final,build/'invsqrt.kmb')
    report=dict(status='BYTE_IDENTICAL',circuit_sha256=actual,byte_identical_to_selected_binary=True,
                source_sha256=config['source_sha256'],output=str(build/'invsqrt.kmb'),elapsed_seconds=time.monotonic()-started,
                python=sys.version,platform=platform.platform(),numpy=importlib.metadata.version('numpy'),scipy=importlib.metadata.version('scipy'),
                stages=records,official_verifier='Not run by this reproduction wrapper; official acceptance is recorded separately.')
    (build/'reproduction.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items()if k!='stages'},indent=2),flush=True)

if __name__=='__main__':main()
