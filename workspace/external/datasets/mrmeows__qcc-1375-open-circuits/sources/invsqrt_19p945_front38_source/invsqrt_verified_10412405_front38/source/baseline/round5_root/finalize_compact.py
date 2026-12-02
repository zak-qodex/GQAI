#!/usr/bin/env python3
"""Finish an allocated circuit with exact phase and borrowed-control identities.

Temporary KMX files live in a temporary directory. Only the selected binary,
canonical text and compact proof report are retained beside OUTPUT.
"""
from pathlib import Path
import argparse, gzip, hashlib, json, os, subprocess, sys, tempfile
ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path[:0]=[str(ROOT/d) for d in ['round5_root','round5_memory','radical_norm','official/kickmix']]
import build_phase_clifford as PC
import dirty_control_search as DC
import borrow_allocator as B
import kickmix as km

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input',type=Path);ap.add_argument('output',type=Path)
    args=ap.parse_args();src=args.input.resolve();out=args.output.resolve()
    os.chdir(ROOT);out.parent.mkdir(parents=True,exist_ok=True)
    source=gzip.open(src,'rt').read() if src.suffix=='.gz' else src.read_text()
    lines,phase=PC.transform(source.splitlines())
    lines,allocation=B.recolor(lines)
    env=dict(os.environ);env['PYTHONPATH']=str(ROOT/'official/kickmix');env['PYTHONDONTWRITEBYTECODE']='1'
    with tempfile.TemporaryDirectory(prefix='invsqrt_finish_') as work:
        raw=Path(work)/'raw.kmx';clean=Path(work)/'clean.kmx'
        raw.write_text('\n'.join(lines)+'\n')
        result=subprocess.run([sys.executable,'-u',str(ROOT/'gate/exact_opt.py'),str(raw),str(clean),'--simplify-zero','--decompose-swaps'],cwd=ROOT,env=env,capture_output=True,text=True)
        if result.returncode:
            print(result.stdout);print(result.stderr,file=sys.stderr);raise RuntimeError('Exact cleanup failed')
        lines,dirty=DC.transform(clean.read_text().splitlines())
        cleanup_changes=json.loads(Path(str(clean)+'.changes.json').read_text())
        cleanup_log=result.stdout
    text='\n'.join(lines)+'\n';out.with_suffix('.kmx').write_text(text)
    c=km.Circuit(text);binary=out.with_suffix('.kmb');c.to_file(binary,format='kmb');stats=c.operation_statistics()
    summary=dict(Q=c.num_qubits,static_toffolis=stats.num_toffoli_like,T=stats.num_t_like,fine_rotations=stats.num_z_pow(min_clifford_hierarchy_level=4),circuit_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),source_sha256=hashlib.sha256(source.encode()).hexdigest())
    proof=dict(summary=summary,phase=phase,allocation=allocation,dirty_controls=dirty,cleanup_changes=cleanup_changes,cleanup_log=cleanup_log)
    out.with_suffix('.build.json.gz').write_bytes(gzip.compress((json.dumps(proof,indent=2)+'\n').encode(),mtime=0))
    print('BUILT',json.dumps(summary),flush=True)
if __name__=='__main__':main()
