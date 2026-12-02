#!/usr/bin/env python3
"""Fit the two forward-curvature outputs without one retained L bit."""
from pathlib import Path
import argparse,json,sys
ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path[:0]=[str(ROOT/'round6_arithmetic')]
import refine_l6_extensions as E
L,R=E.L,E.R

def fit(values,missing,seconds):
    forms=[L.exact_quadratic(values,t,values[t],[missing,55,56])for t in[55,56]]
    assert forms[0]['variables']==forms[1]['variables']
    cert=dict(name=f'L7_missing{missing}_front55_56',variables=forms[0]['variables'],targets=[55,56],
              joint_products=[dict(left=u,right=v,targets=[r['target']])for r in forms for u,v in r['products']],
              affine=[dict(target=r['target'],linear=[q for q in r['linear']if q!=-1],constant=-1 in r['linear'])for r in forms],
              toffolis=sum(r['toffolis']for r in forms))
    result=R.refine(values,cert,seconds)
    return dict(result,missing_L=missing,old_toffolis=10)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--tables',type=Path,default=Path('/dev/shm/invsqrt_3643313ad9c4/arithmetic/l7_front_tables.json'))
    ap.add_argument('--output',type=Path,default=Path('/dev/shm/invsqrt_3643313ad9c4/arithmetic/l7_front_fits.json'))
    ap.add_argument('--seconds',type=float,default=10)
    args=ap.parse_args();data=json.loads(args.tables.read_text());values={int(q):int(v,16)for q,v in data['tables'].items()}
    results={}
    for missing in[61,63]:
        results[str(missing)]=fit(values,missing,args.seconds)
        args.output.write_text(json.dumps(dict(checkpoint=data,certificates=results),indent=2)+'\n')
    print('TOTALS',{k:v['toffolis']for k,v in results.items()},flush=True)

if __name__=='__main__':main()
