"""Check sparse high/low phase overlap corrections at the early high phase."""
from pathlib import Path
import sys,json,os
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
B=ROOT/'source/baseline'
os.chdir(B)
sys.path[:0]=[str(B/'round7_arithmetic')]
import address_inplace_physical as I
P=I.P

def basis(vals):
    b={}
    for j,v in enumerate(vals):
        c=1<<j
        while v:
            k=v.bit_length()-1
            if k in b:v^=b[k][0];c^=b[k][1]
            else:b[k]=(v,c);break
    return b
def solve(b,v):
    c=0
    while v:
        k=v.bit_length()-1
        if k not in b:return None
        v^=b[k][0];c^=b[k][1]
    return c
def pack(v):return int.from_bytes(np.packbits(v.astype(np.uint8),bitorder='little').tobytes(),'little')

def main():
    F=np.load(ROOT/'phase_architectures/phase_features.npy',mmap_mode='r')
    x=np.arange(1,P.N+1,dtype=np.uint32);t=21-np.floor(np.log2(x)).astype(np.uint32);e=t//2
    addr=(((x<<t)>>14)&127)|((t&1)<<7)
    H=np.array(json.loads((ROOT/'data/high_table.json').read_text())['values'],dtype=np.uint64)[addr]+128
    U=H<<e.astype(np.uint64)
    assert all(np.array_equal(F[:,j],(U>>j)&1)for j in range(15))
    L=(B.parent/'invsqrt.kmx').read_text().splitlines();q=I.full_at(L,17582)
    assert q[60]==pack(e>=8)
    gated=[(60,)]+[(60,j)for j,v in enumerate(q)if v and j!=60]
    vals=[q[60]]+[q[60]&q[j]for _,j in gated[1:]];bas=basis(vals)
    records=[]
    for cnt in range(1,5):
        V=U.copy()
        for j in range(44-cnt,44):V+=F[:,j].astype(np.uint64)<<(j-33)
        delta=V^U
        rec={'removed_low':list(range(44-cnt,44)),'deltas':[],'gated_rank':len(bas)}
        for j in range(18):
            v=pack((delta>>j)&1)
            if not v:continue
            comb=solve(bas,v)
            terms=[gated[k]for k in range(len(gated))if comb is not None and comb>>k&1]
            got=0
            for ts in terms:
                z=P.MASK
                for w in ts:z&=q[w]
                got^=z
            if comb is not None:assert got==v
            rec['deltas'].append(dict(bit=j,population=v.bit_count(),max_input=v.bit_length(),gated_linear=comb is not None,terms=terms))
        records.append(rec);print(json.dumps(rec),flush=True)
    (Path(__file__).parent/'partial_merge_probe.json').write_text(json.dumps(records,indent=2)+'\n')
if __name__=='__main__':main()
