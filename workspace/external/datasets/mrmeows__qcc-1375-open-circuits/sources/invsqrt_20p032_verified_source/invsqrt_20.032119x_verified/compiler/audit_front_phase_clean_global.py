"""Full-domain global phase audit for the frozen phase-clean front decoder."""
from pathlib import Path
import sys,json,hashlib,time,argparse
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'compiler'))
import factor_late_curvature as F
I=F.I;P=I.P
sys.path.insert(0,str(ROOT/'compiler'))
from exact_phase_ledger import simulate

def angular_readouts(entry,lines):
    q=entry.copy();result=[]
    for l in lines:
        if l.startswith('Z_POW '):
            w=I.B.qs(l);result.append((l.split(' q',1)[0],tuple(hashlib.sha256(q[p].to_bytes((P.N+7)//8,'little')).hexdigest()for p in w),l.split()[2:]))
        P.basis_step(q,l)
    return result

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--candidate',type=Path,default=ROOT/'compiler/partial3_front_phase_clean.kmx');ap.add_argument('--output',type=Path,default=ROOT/'compiler/front_phase_clean_global.proof.json');ap.add_argument('--prefix-end',type=int);args=ap.parse_args()
    tic=time.monotonic();oldpath=ROOT/'compiler/partial3_cached_curvature51_normstream.kmx';newpath=args.candidate;old=oldpath.read_text().splitlines();new=newpath.read_text().splitlines();common=0
    while common<min(len(old),len(new)) and old[-1-common]==new[-1-common]:common+=1
    if args.prefix_end is not None:
        assert args.prefix_end>=len(new)-common
        common=len(new)-args.prefix_end
        assert old[-common:]==new[-common:]
    a,b=len(old)-common,len(new)-common
    entry=I.initial(old,np.arange(1,P.N+1,dtype=np.uint32));oq,op=simulate(entry,old[:a]);nq,np_=simulate(entry,new[:b])
    if oq!=nq:raise AssertionError(('endpoint mismatch',[(i,(v^w).bit_count())for i,(v,w)in enumerate(zip(oq,nq))if v!=w]))
    if op!=np_:
        bad={str(k):(op.get(k,0)^np_.get(k,0)).bit_count()for k in set(op)|set(np_)if op.get(k,0)!=np_.get(k,0)}
        raise AssertionError(('phase mismatch',bad))
    oldrot,newrot=angular_readouts(entry,old[:a]),angular_readouts(entry,new[:b]);assert oldrot==newrot,'Fine-angle controls changed'
    report=dict(status='EXACT_ALL_LEGAL_INPUTS_GLOBAL_INDEPENDENT_HMR_PHASE_AND_ANGLE_PASS',official_verifier=False,all_legal_inputs=P.N,
                source_sha256=hashlib.sha256(oldpath.read_bytes()).hexdigest(),candidate_sha256=hashlib.sha256(newpath.read_bytes()).hexdigest(),
                old_prefix_end=a,new_prefix_end=b,byte_identical_suffix_lines=common,all_quantum_endpoints_equal=True,all_independent_HMR_phase_coefficients_equal=True,
                every_angular_phase_control_function_and_angle_equal=True,angular_phase_sites=len(oldrot),all_later_adaptive_normalization_bytes_unchanged=True,seconds=time.monotonic()-tic)
    args.output.write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2),flush=True)

if __name__=='__main__':main()
