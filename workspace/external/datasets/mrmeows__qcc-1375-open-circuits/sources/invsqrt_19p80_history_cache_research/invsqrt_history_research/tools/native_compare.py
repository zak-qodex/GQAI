"""Same-input native diagnostic. Not the full official invsqrt verifier."""
from pathlib import Path
import argparse,sys,os,json,hashlib,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
DEFAULT=ROOT/'baseline'

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--base',type=Path,default=DEFAULT);ap.add_argument('--candidate',type=Path,default=ROOT/'candidate/invsqrt.kmb');ap.add_argument('--out',type=Path,default=ROOT/'new/native_comparison.json');a=ap.parse_args()
    release=a.base.resolve();base=release/'source/baseline';sys.path[:0]=[str(base/'official/kickmix'),str(base/'official')]
    import kickmix as km
    from invsqrt import verify_submission_invsqrt as official
    spec=official.ProblemSpecInvSqrt.for_n_p(10);rng=np.random.default_rng(738129)
    special=np.unique(np.r_[np.arange(1,2049),[161,869138,spec.max_x],np.clip(np.array([2**k+d for k in range(2,22)for d in [-2,-1,0,1,2]]),1,spec.max_x)])
    pool=set(map(int,special))
    while len(pool)<4096:pool.add(int(rng.integers(1,spec.max_x+1)))
    xs=np.repeat(np.array(sorted(pool),dtype=np.uint64),32);target,tol=official.reference_values(spec,xs[::32]);target=np.repeat(target,32);tol=np.repeat(tol,32)
    before={str(p.relative_to(release)):hashlib.sha256(p.read_bytes()).hexdigest()for p in [base/'official/kickmix/kickmix.so',base/'official/invsqrt/verify_submission_invsqrt.py']}
    rows=[];allph=[];t0=time.monotonic()
    for label,path in [('recovered_baseline',release/'invsqrt.kmb'),('new_rejected_candidate',a.candidate.resolve())]:
        c=km.Circuit.from_file(path,format='kmb');xreg,scratch=official.validate_registers(c,spec);errors=dict(value=0,scratch=0,phase_tolerance=0);phases=[];sim=km.Simulator(batch_size=4096,debug_print=False,counting_operations=True,seed=618435)
        for start in range(0,len(xs),4096):
            xx=xs[start:start+4096];sim.clear_for_shot();sim.write_across_shots(xreg,official.to_bits(xx,22));sim.do(c)
            errors['value']+=int(np.count_nonzero(official.from_bits(sim.read_across_shots(xreg))!=xx))
            errors['scratch']+=int(np.count_nonzero(np.any(sim.read_across_shots(scratch),axis=0)))
            phase=np.array([official.half_turns_to_units(sim.read_shot_phase(i))for i in range(4096)],dtype=np.uint64);phases.append(phase)
            err=(phase-target[start:start+4096]).view(np.int64);errors['phase_tolerance']+=int(np.count_nonzero(np.abs(err).view(np.uint64)>tol[start:start+4096]))
        st=sim.operation_statistics();phases=np.concatenate(phases);allph.append(phases)
        row=dict(label=label,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),num_qubits=c.num_qubits,static_toffolis=c.operation_statistics().num_toffoli_like,diagnostic_mean_toffolis=st.num_toffoli_like/len(xs),distinct_inputs=len(pool),trials_per_input=32,total_trials=len(xs),errors=errors)
        rows.append(row);print(json.dumps(row),flush=True)
    after={str(p.relative_to(release)):hashlib.sha256(p.read_bytes()).hexdigest()for p in [base/'official/kickmix/kickmix.so',base/'official/invsqrt/verify_submission_invsqrt.py']};assert before==after
    differences=int(np.count_nonzero(allph[0]!=allph[1]));assert differences==0 and all(not any(r['errors'].values())for r in rows)
    report=dict(status='PAIRED_NATIVE_DIAGNOSTIC_PASS',not_official_full_domain_verification=True,rows=rows,exact_phase_differences=differences,native_and_official_files_unchanged=before,seconds=time.monotonic()-t0)
    a.out.write_text(json.dumps(report,indent=2)+'\n');print('PASS',report['seconds'],flush=True)
if __name__=='__main__':main()
