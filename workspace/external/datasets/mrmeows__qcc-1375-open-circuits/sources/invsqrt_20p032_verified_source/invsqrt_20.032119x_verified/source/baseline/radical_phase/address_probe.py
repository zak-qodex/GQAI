"""Exhaustive inverse-address projections after the inner Horner stage."""
from pathlib import Path
import re,json,itertools,time
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
N=3133452
RW=[56,29,30,31,62,32,33,34,35,36,45,77,70,46,47,73,48]
LW=[64,49,65,60,22,23,50,51,24,25,69,52,66,53,26,27,54,55,28,61]

def states_at(lines,stop):
    xs=np.arange(1,N+1,dtype=np.uint32);mask=(1<<N)-1
    q=[0]*(1+max(map(int,re.findall(r'\bq(\d+)\b','\n'.join(lines)))))
    for i in range(22):q[i]=int.from_bytes(np.packbits(((xs>>i)&1).astype(np.uint8),bitorder='little').tobytes(),'little')
    stack=[]
    for ix,line in enumerate(lines[:stop]):
        op=line.split()[0];v=list(map(int,re.findall(r'\bq(\d+)\b',line)))
        if op=='X':q[v[0]]^=mask
        elif op=='CX':q[v[1]]^=q[v[0]]
        elif op=='CCX':q[v[2]]^=q[v[0]]&q[v[1]]
        elif op=='CSWAP':
            c,a,b=v;z=q[c]&(q[a]^q[b]);q[a]^=z;q[b]^=z
        elif op in ['R','HMR']:q[v[0]]=0
        elif op=='PUSH_CONDITION':stack.append(list(q))
        elif op=='POP_CONDITION':assert stack.pop()==q,ix
    assert not stack
    return q

def unpack(v):
    return np.unpackbits(np.frombuffer(v.to_bytes((N+7)//8,'little'),dtype=np.uint8),bitorder='little')[:N]

def build_cache():
    L=(ROOT/'baseline.kmx').read_text().splitlines()
    stop=next(i for i,l in enumerate(L) if l=='CX q13 q64')
    q=states_at(L,stop)
    bits=np.array([unpack(v) for v in q],dtype=np.uint8)
    r=sum(bits[a].astype(np.uint32)<<i for i,a in enumerate(RW))
    low=sum(bits[a].astype(np.uint32)<<i for i,a in enumerate(LW))
    addr=sum(bits[14+i].astype(np.uint16)<<i for i in range(8))
    np.savez_compressed(HERE/'address_state.npz',bits=bits,r=r,low=low,addr=addr,checkpoint=stop)
    return bits,r,low,addr,stop

def projection(keys,values,nbits):
    size=1<<nbits
    low=np.full(size,255,dtype=np.uint8);high=np.zeros(size,dtype=np.uint8)
    np.minimum.at(low,keys,values);np.maximum.at(high,keys,values)
    active=low!=255
    return bool(np.all(low[active]==high[active])),low,high,active

if __name__=='__main__':
    cache=HERE/'address_state.npz'
    if not cache.exists():bits,r,low,addr,stop=build_cache()
    else:
        z=np.load(cache);bits,r,low,addr,stop=(z[k] for k in ('bits','r','low','addr','checkpoint'))
    print('checkpoint',stop,'Rbits',RW,'Rminmax',int(r.min()),int(r.max()),flush=True)
    mins=np.full(256,2**32-1,dtype=np.uint32);maxs=np.zeros(256,dtype=np.uint32)
    np.minimum.at(mins,addr,r);np.maximum.at(maxs,addr,r)
    intervals=[[int(a),int(mins[a]),int(maxs[a])] for a in range(256)]
    result={'checkpoint':int(stop),'Rbits':RW,'Lbits':LW,'intervals':intervals,'projections':[]}
    for extra_e in (False,True):
        for keep in range(1,len(RW)+1):
            rv=r>>(len(RW)-keep);nbits=keep+int(extra_e)
            if extra_e:rv=rv|((addr.astype(np.uint32)>>7)<<keep)
            found=[]
            for target in range(7):
                ok,lv,hv,active=projection(rv,((addr>>target)&1).astype(np.uint8),nbits)
                if ok:found.append(target+14)
            if found:
                item={'keep_Rtop':keep,'e':extra_e,'recoverable':found,'active_codes':int(np.unique(rv).size)}
                result['projections'].append(item);print(item,flush=True)
    (HERE/'address_probe.json').write_text(json.dumps(result,indent=2))
