"""Collect actual circuit phase features, then calibrate a changed architecture.
All passing outputs are candidates; only the official verifier establishes a
submission result. The optional guard feature is the final accumulator L[0].
"""
import os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
from pathlib import Path
import sys,json,math,argparse,time,hashlib
from fractions import Fraction
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'official'),str(ROOT/'official/kickmix'),str(ROOT/'phase'),str(ROOT/'radical_phase')]
import kickmix as km
from invsqrt import verify_submission_invsqrt as IV
import rotation_calibration as R
import address_probe as A
from address_park import outer_runs

def collect(text,rots):
    c=km.Circuit(text);Q=c.num_qubits;ci=km.Circuit(R.instrument(text.splitlines(),rots,Q));spec=IV.ProblemSpecInvSqrt.for_n_p(10)
    xr,_=IV.validate_registers(c,spec);rec=km.array([km.q(Q+j)for j in range(len(rots))]);xs=np.arange(1,spec.max_x+1,dtype=np.uint64);N=len(xs)
    phase=np.empty(N,dtype=np.uint64);bits=np.empty((N,len(rots)),dtype=np.uint8);batch=16384
    s0=km.Simulator(batch_size=batch,seed=20261030,debug_print=False,counting_operations=True);s1=km.Simulator(batch_size=batch,seed=20261031,debug_print=False)
    for start in range(0,N,batch):
        take=min(batch,N-start);x=np.resize(xs[start:start+take],batch)
        for sim,circ in [(s0,c),(s1,ci)]:sim.clear_for_shot();sim.write_across_shots(xr,IV.to_bits(x,spec.width));sim.do(circ)
        phase[start:start+take]=[IV.half_turns_to_units(s0.read_shot_phase(j))for j in range(take)];bits[start:start+take]=s1.read_across_shots(rec)[:,:take].T
        if start//batch%40==0:print('collected',start+take,'/',N,flush=True)
    stats=s0.operation_statistics();count=math.ceil(N/batch)*batch
    profile=dict(Q=Q,profile_shots=count,profile_includes_padded_last_batch=True,toffoli_mean_profile=float(stats.num_toffoli_like)/count,t_mean_profile=float(stats.num_t_like)/count,rot_mean_profile=float(stats.num_z_pow(min_clifford_hierarchy_level=4))/count)
    target,tol=IV.reference_values(spec,xs);err=(phase-np.asarray(target,dtype=np.uint64)).view(np.int64)
    return xs,err,np.asarray(tol,dtype=np.uint64),bits,profile

def main():
    ap=argparse.ArgumentParser();ap.add_argument('input',type=Path);ap.add_argument('prefix',type=Path);ap.add_argument('--guard',action='store_true');ap.add_argument('--drop',type=int,default=1);ap.add_argument('--bound',type=int,default=40);a=ap.parse_args();a.prefix.parent.mkdir(parents=True,exist_ok=True)
    text=a.input.read_text();sourcehash=hashlib.sha256(text.encode()).hexdigest();lines,rots=R.parse_kmx(text);cache=Path(str(a.prefix)+'_data.npz');meta=Path(str(a.prefix)+'_profile.json')
    if cache.exists()and meta.exists()and json.loads(meta.read_text()).get('source_sha256')==sourcehash:
        D=np.load(cache);xs,err,tol,B=(D[k]for k in ['xs','err','tol','bits']);profile=json.loads(meta.read_text())
    else:
        xs,err,tol,B,profile=collect(text,rots);profile['source_sha256']=sourcehash;np.savez(cache,xs=xs,err=err,tol=tol,bits=B);meta.write_text(json.dumps(profile,indent=2))
    print('PROFILE',profile,'raw_margin',int((tol.astype(np.int64)-abs(err)).min()),flush=True)
    free=[j for j,r in enumerate(rots)if r['counted']];theta=np.array([((R.theta_units(r['t'])[0]+(1<<63))%(1<<64))-(1<<63)for r in rots],dtype=np.int64);order=sorted(free,key=lambda j:abs(theta[j]));reports=[]
    feature_sets=[('base',B,None)]
    if a.guard:
        q=outer_runs(lines)[0][2][0];cp=next(r['line']for r in rots if r['counted']and abs(float(r['t']))<1e-9);guard=A.unpack(A.states_at(lines,cp)[q]);feature_sets.append(('guard',np.c_[B,guard],dict(q=q,checkpoint=cp)))
    for label,features,gmeta in feature_sets:
        for k in range(a.drop+1):
            dropped=order[:k];keep=[j for j in free if j not in dropped]+([len(rots)]if gmeta else[])
            fixed=-(B[:,dropped].astype(np.int64)@theta[dropped])if dropped else np.zeros(len(err));print('FIT',label,'drop',dropped,flush=True)
            dd,_=R.fit(err,tol,features,keep,fixed,bound_units=2**a.bound,start=4096,add=500,verbose=False);d=np.zeros(features.shape[1],dtype=np.int64);d[keep]=dd;d[dropped]=-theta[dropped]
            margin,wi=R.exact_margin(err,tol,features,d);nr=len(keep)
            estimate=math.inf if margin<=0 else profile['Q']*(profile['toffoli_mean_profile']+(profile['t_mean_profile']+nr*(.56*math.log2(nr*2**64/(math.pi*margin))+5.3))/4)
            record=dict(label=label,dropped=dropped,fine_rotations=nr,margin=margin,worst_x=int(xs[wi]),profile_based_cost_estimate=estimate,guard=gmeta,deltas=d.tolist(),source_sha256=sourcehash);reports.append(record)
            print({k:v for k,v in record.items()if k!='deltas'},flush=True)
            p=Path(str(a.prefix)+f'_{label}_drop{k}');p.with_suffix('.json').write_text(json.dumps(record,indent=2))
            if margin>0:
                out=list(lines)
                for j,r in enumerate(rots):
                    if j in dropped:out[r['line']]=''
                    elif d[j]:out[r['line']]=f"Z_POW {r['qubit']} {R.exponent_text(r['t']+Fraction(int(d[j]),1<<63))}"+(f" if {r['cond']}"if r['cond']else'')
                if gmeta:out.insert(gmeta['checkpoint'],f"Z_POW q{gmeta['q']} {R.exponent_text(Fraction(int(d[-1]),1<<63))}")
                new='\n'.join(l for l in out if l)+'\n';p.with_suffix('.kmx').write_text(new);km.Circuit(new).to_file(p.with_suffix('.kmb'),format='kmb')
            Path(str(a.prefix)+'_fits.json').write_text(json.dumps(reports,indent=2))
if __name__=='__main__':main()
