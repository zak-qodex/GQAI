#!/usr/bin/env python3
"""Bounded exact diagnostics and in-place consumed-seed decoder search."""
from pathlib import Path
import gzip,hashlib,json,sys,time
import parity_bootstrap_lookup as P
import subspace_bootstrap_lookup as S
D,A,F,ROOT=P.D,P.A,P.F,P.ROOT

def states(cert):
    values=dict(D.INPUTS);active=[];pool=cert['pool'];remaining=[]
    source=(ROOT/'round5_root/restored66_final.kmx').read_text().splitlines()
    table=D.ANF.truth(source,250,7933)
    remaining=[dict(mask=1<<i,value=table[q]) for i,q in enumerate(sorted(table))]
    for feature in cert['bootstrap']:
        order=list(D.INPUTS)+[r['wire']for r in active]
        left=([-1]if feature['left_constant']else[])+[q for i,q in enumerate(order)if feature['left']>>i&1]
        right=([-1]if feature['right_constant']else[])+[q for i,q in enumerate(order)if feature['right']>>i&1]
        q=next(q for q in pool if q not in values)
        values[q]=int(feature['value'],16);active.append(dict(wire=q,left=left,right=right,value=feature['value']))
    for index,row in enumerate(cert['decoders']):
        retired=None
        if len(values)-8==len(pool):
            retired=active.pop();values.pop(retired['wire'])
        yield index,dict(values),list(active),list(remaining),retired
        q=next(q for q in pool if q not in values);assert q==row['wire']
        values[q]=int(row['value'],16)
        remaining=[r for i,r in enumerate(remaining)if i!=row['pivot']]

def main():
    source=ROOT/'round6_memory/subspace35_refined.proof.json.gz'
    cert=json.loads(gzip.decompress(source.read_bytes()));out=ROOT/'round6_memory/dynamic_frontier';report=[];started=time.monotonic()
    for index,values,active,remaining,retired in states(cert):
        if index in (0,7,15,23,31,37):
            found,meta=S.find_products(values,remaining,3,1.0,772911+index,out)
            entry=dict(kind='three_product_output',index=index,meta=meta,certificate=found)
            report.append(entry);print(json.dumps(entry),flush=True)
        if retired is None:continue
        target=cert['decoders'][index];delta=int(target['value'],16)^int(retired['value'],16)
        fit=D.decode(values,{target['wire']:delta},1.5,out,772000+index)
        entry=dict(kind='inplace_consumed_seed',index=index,old_toffolis=target['toffolis'],new_toffolis=fit['toffolis'],retired=retired,certificate=fit)
        report.append(entry);print('INPLACE',index,target['toffolis'],'->',fit['toffolis'],flush=True)
        (out.with_suffix('.json.gz')).write_bytes(gzip.compress((json.dumps(dict(source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),entries=report,elapsed_seconds=time.monotonic()-started),indent=2)+'\n').encode(),mtime=0))
    for suffix in ('.products.input','.products.result','.minrank.input','.minrank.result'):
        p=out.with_suffix(suffix)
        if p.exists():p.unlink()
    print('DONE',round(time.monotonic()-started,3),'seconds',flush=True)

if __name__=='__main__':main()
