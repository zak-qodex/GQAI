import sys,json,argparse
from pathlib import Path
import numpy as np
from fit_shapes import ROOT,prepare,Fit,load_inputs,evaluate_words,passes_accuracy
from cost_scan import cost
p=argparse.ArgumentParser();p.add_argument('--shape',nargs=3,type=int,required=True);a=p.parse_args();R,B,C=a.shape
out=ROOT/f'run/fit_R{R}_B{B}_C{C}_s0';ref=prepare();fit=Fit(R,B,C,ref)
x=np.load(out/'checkpoint.npz',allow_pickle=False)['x'];inp=load_inputs(ROOT/'incumbent/dfthcsos/submission.npz')
summary=json.loads((out/'result.json').read_text());summary['continuous_error2']=fit.exact_error(x)
for bits in (7,8):
    params=fit.parameters(x,bits,inp);i=load_inputs(params)
    m=evaluate_words(i,params['angle_words'],params['tree_edges'],brot=bits)
    budget=cost(R,B,C,bits);v=float(m['lambda_eff'])*budget['T_budget']*budget['Q']
    rec=dict(status='OFFICIAL_METRIC_SCREEN_ONLY_NOT_CIRCUIT_VERIFIED',metrics=m,
        passes_accuracy=passes_accuracy(m),T_budget=budget['T_budget'],Q=budget['Q'],lambda_req=budget['lambda_req'],cost_budget=v,
        ratio_budget=3355599588.3155365/v,margin_error1=0.020-m['error_1'],margin_error2=0.020-m['error_2'],
        margin_gap=m['E_gap']-3.914898,lambda_budget_pass=bool(m['lambda_eff']<=budget['lambda_req']),
        offset_method='norm-constrained transport of incumbent one-body absorption moment',
        quantization_aware_training_performed=False,reason='continuous checkpoint already far above 20 mHa; stopped this seed')
    summary[f'encoded_{bits}bit']=rec
    np.savez(out/f'candidate_{bits}bit_NOT_VERIFIED.npz',**params)
    print(json.dumps({'shape':[R,B,C],'brot':bits,**rec}),flush=True)
summary['status']='REJECTED_CHECKPOINT_NOT_PROOF_OF_INFEASIBILITY'
(out/'result.json').write_text(json.dumps(summary,indent=2)+'\n')
