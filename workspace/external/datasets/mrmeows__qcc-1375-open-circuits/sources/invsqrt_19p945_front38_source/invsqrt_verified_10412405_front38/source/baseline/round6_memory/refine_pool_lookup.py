#!/usr/bin/env python3
"""Bounded four-product refinement of a frozen reduced-pool lookup."""
import gzip,json,sys
from pathlib import Path
import pool_lookup as L
original_decode=L.S.decode
source=L.ROOT/'round6_memory/l6_pool41_warm.proof.json.gz'
frozen=json.loads(gzip.decompress(source.read_bytes()))
index=0;changed=False

def decode(values,remaining,active,seconds,work,seed):
    global index,changed
    at=index;index+=1
    old=frozen['decoders'][at]
    if changed:return original_decode(values,remaining,active,1.0,work,seed+19313)
    if old['toffolis']<=4:return dict(old)
    answer,meta=L.S.find_products(values,remaining,4,5.0,seed+913117,work)
    print('REFINE',at,meta,'found',answer is not None,flush=True)
    if answer is not None:changed=True;return answer
    return dict(old)

if __name__=='__main__':
    L.S.decode=decode
    if len(sys.argv)==1:sys.argv +=['--source','round5_phase/l6_exact.logical.kmx','--start','241','--stop','7414','--pool','41','--seeds','35','--output','round6_memory/l6_pool41_refined']
    L.main()
