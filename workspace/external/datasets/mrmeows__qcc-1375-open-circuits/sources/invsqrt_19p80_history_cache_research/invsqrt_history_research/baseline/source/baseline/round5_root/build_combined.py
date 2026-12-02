#!/usr/bin/env python3
"""Combine the independently certified round-five exact transformations.

The source is the four-buffer phase candidate's exact emitted KMX. Its
generator and full component certificate are retained separately. This pass
does not fit coefficients or alter fine rotation angles.
"""
from pathlib import Path
import argparse,hashlib,json,os,subprocess,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/d) for d in ['official/kickmix','round5_arithmetic','round5_memory','round4_memory','radical_norm','qubit']]
import early_target_erasure as E
import affine_erasure as A
import prove_early_erasure as PE
import prove_affine_erasure as PA
import phase_only_scratch_v2 as P
import quadratic_phase as Q
import borrow_allocator as B
import kickmix as km

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,default=ROOT/'round5_phase/two_shift.kmx');ap.add_argument('--output',type=Path,default=ROOT/'round5_root/combined');ap.add_argument('--skip-phase-quadratic',action='store_true');a=ap.parse_args()
    p=a.output.resolve();p.parent.mkdir(parents=True,exist_ok=True)
    source=a.input.read_text();lines=source.splitlines();reports={}
    lines,reports['target_erasure']=E.transform(lines)
    reports['target_erasure']['source_sha256']=hashlib.sha256(source.encode()).hexdigest()
    target_result='\n'.join(lines)+'\n'
    reports['target_erasure']['proof']=PE.proof(source,reports['target_erasure'],target_result)
    changes=[]
    while True:
        found,reasons=A.scan(lines,max_targets=16,horizon=40000,allow_z=True)
        print('AFFINE_SCAN',len(found),reasons,flush=True)
        if not found:break
        selected=max(found,key=lambda c:(c['removed_toffolis'],-len(c['targets']),-c['start']))
        lines,report=A.transform_one(lines,selected);changes.append(report)
    reports['affine_erasure']={'changes':changes,'removed_static_toffolis':sum(c['removed_toffolis']for c in changes),'source_sha256':hashlib.sha256(target_result.encode()).hexdigest(),'allow_z':True}
    reports['affine_erasure']['proof']=PA.proof(target_result,reports['affine_erasure'],'\n'.join(lines)+'\n')
    # Restore explicit clean-lifetime markers removed by final exact cleanup.
    # These identify a temporary AND without changing its quantum state.
    active=set(range(22));annotated=[];inserted=[]
    for i,line in enumerate(lines):
        wires=B.qs(line)
        if line.startswith('CCX ') and wires[-1] not in active:
            annotated.append(f'R q{wires[-1]}');inserted.append(i)
        active.update(wires);annotated.append(line)
        if line.startswith('HMR '):active.remove(wires[0])
    reports['zero_lifetime_markers']=inserted
    lines,reports['phase_only_scratch']=P.transform(annotated)
    if not a.skip_phase_quadratic:lines,reports['quadratic_phase']=Q.transform(lines)
    p.with_suffix('.logical.kmx').write_text('\n'.join(lines)+'\n')
    lines,reports['allocation']=B.recolor(lines)
    raw=p.with_suffix('.raw.kmx');raw.write_text('\n'.join(lines)+'\n')
    env=dict(os.environ);env['PYTHONPATH']=str(ROOT/'official/kickmix')
    subprocess.run([sys.executable,'-u',str(ROOT/'gate/exact_opt.py'),str(raw),str(p.with_suffix('.kmx')),'--simplify-zero','--decompose-swaps'],cwd=ROOT,env=env,check=True)
    c=km.Circuit.from_file(p.with_suffix('.kmb'));s=c.operation_statistics()
    summary=dict(Q=c.num_qubits,static_toffolis=s.num_toffoli_like,T=s.num_t_like,fine_rotations=s.num_z_pow(min_clifford_hierarchy_level=4),circuit_sha256=hashlib.sha256(p.with_suffix('.kmb').read_bytes()).hexdigest(),source_sha256=hashlib.sha256(source.encode()).hexdigest())
    p.with_suffix('.build.json').write_text(json.dumps({'summary':summary,**reports},indent=2)+'\n')
    print('BUILT',json.dumps(summary),flush=True)

if __name__=='__main__':main()
