"""Rebuild the accepted lookup family; optionally replan every GF(2) factorization."""
from __future__ import annotations
import argparse,hashlib,json,os,shutil,subprocess,sys
from pathlib import Path
import numpy as np
import kickmix as km
import rank_parity as core
from balanced_plan import plan_balanced
from streamed_plan import plan_tensor
from streamed_native import build_streamed
from audit_affine_hmr import audit
from native_checks import check
ROOT=Path(__file__).resolve().parent.parent

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--replan',action='store_true')
    parser.add_argument('--verify',action='store_true')
    parser.add_argument('--native-shots',type=int,default=64)
    args=parser.parse_args()
    if args.native_shots<2:raise ValueError('Use at least two target cases per address')
    if args.out.exists():raise FileExistsError(f'Refusing to overwrite {args.out}')
    args.out.mkdir(parents=True)
    src=ROOT/'dfthcsos/submission.npz';shutil.copy2(src,args.out/'submission.npz')
    with np.load(src,allow_pickle=False) as z:words=z['angle_words'].copy()
    expected=json.loads((ROOT/'verification/exact_circuit_audit.json').read_text())
    accepted={r['k']:r for r in expected['circuits']};records=[]
    for k in range(19):
        cert=json.loads((ROOT/f'certificates/plan_{k}.json').read_text())
        delta=core.delta_batch(words,4,k);ac=core.coefficients(delta,8,4)
        if args.replan:
            first=cert['first_plan'];second=cert['second_plan']
            left,r1=plan_balanced(ac[1:,1:12,:],group_size=first['group_size'],
                nrelations=first['nrelations'],seed=first['seed'],trials=16,plane_mode=first['plane_mode'])
            right,r2=plan_tensor(ac[1:,12:16,:],group_size=second['group_size'],
                nrelations=second['nrelations'],seed=second['seed'],trials=24,plane_mode=second['plane_mode'])
            if left is None or right is None:raise RuntimeError(f'Exact planning failed at {k}')
            terms=[left,right]
        else:terms=cert['stage_terms']
        circuit,stats=build_streamed(delta,ac,terms)
        dest=args.out/f'angle_k_{k}.kmb';circuit.to_file(dest,format='kmb')
        if sha(dest)!=accepted[k]['sha256']:raise RuntimeError(f'Byte mismatch in batch {k}')
        circuit=km.Circuit.from_file(dest,format='kmb')
        proof=audit(str(circuit),delta,circuit.num_qubits)
        native=check(circuit,delta,brot=8,repeats=args.native_shots,seed=652209+k)
        assert native==stats['T']==accepted[k]['T'] and circuit.num_qubits==accepted[k]['Q']
        records.append({'k':k,'status':'PASS','byte_identical':True,'sha256':sha(dest),**stats,'proof':proof})
        print(json.dumps({'k':k,'status':'PASS','byte_identical':True}),flush=True)
    report={'status':'PASS','all_19_circuits_byte_identical':True,'NPZ_byte_identical':sha(src)==sha(args.out/'submission.npz'),
        'replanned':args.replan,'native_targets_per_address':args.native_shots,
        'native_forward_reverse_trajectories':19*2*len(words)*args.native_shots,'circuits':records}
    if args.verify:
        env=os.environ.copy();ref=ROOT/'official'
        env['PYTHONPATH']=str(ref/'kickmix')+os.pathsep+str(ref)+os.pathsep+env.get('PYTHONPATH','')
        result=subprocess.run([sys.executable,'-m','dfthcsos.verify',str(args.out.resolve()),'--salt','balanced-independent-reproduction'],
            env=env,capture_output=True,text=True,check=False)
        (args.out/'official_verifier.json').write_text(result.stdout)
        if result.returncode:raise RuntimeError(result.stdout+result.stderr)
        data=json.loads(result.stdout)
        if data['status']!='PASS':raise RuntimeError(data)
        report['official_status']=data['status'];report['official_score']=data['score']
    (args.out/'reproduction.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='circuits'}),flush=True)

if __name__=='__main__':main()
