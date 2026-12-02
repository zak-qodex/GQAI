"""Audit a pure-address physical component on every legal invsqrt input."""
from pathlib import Path
import argparse,hashlib,json,os,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
B=ROOT/'source/baseline'
os.chdir(B);sys.path.insert(0,str(B/'round7_arithmetic'))
import address_inplace_physical as I

def main():
    ap=argparse.ArgumentParser();ap.add_argument('source',type=Path);ap.add_argument('output',type=Path);ap.add_argument('--start',type=int,required=True);ap.add_argument('--stop',type=int,required=True);a=ap.parse_args()
    lines=a.source.read_text().splitlines();n=I.P.N;mask=I.P.MASK
    x=np.arange(1,n+1,dtype=np.int64);t=21-(np.frexp(x)[1]-1);address=(((x<<t)>>14)&127)|((t&1)<<7)
    first=np.full(256,n,dtype=np.int64);np.minimum.at(first,address,np.arange(n))
    def truth(v):
        bits=np.unpackbits(np.frombuffer(v.to_bytes((n+7)//8,'little'),dtype=np.uint8),bitorder='little')[:n]
        table=bits[first];assert np.array_equal(bits,table[address]),'Not an address-only wire'
        return sum(int(bit)<<i for i,bit in enumerate(table))
    entry=I.full_at(lines,a.start);end=entry.copy();stack=[]
    for line in lines[a.start:a.stop]:I.small_step(end,line,mask,stack)
    assert not stack
    used=sorted(set(I.B.qs('\n'.join(lines[a.start:a.stop]))))
    inputs={q:truth(entry[q])for q in used if entry[q]};outputs={q:truth(end[q])for q in used if end[q]}
    assert all(entry[q]==end[q]for q in range(len(entry))if q not in used)
    preserve=sorted(q for q in inputs if outputs.get(q)==inputs[q])
    clean=[q for q in range(63)if not entry[q]]
    out=dict(status='EXACT_ALL_LEGAL_PHYSICAL_ADDRESS_FRONTIER_AUDIT',official_verifier=False,source=str(a.source),source_sha256=hashlib.sha256(a.source.read_bytes()).hexdigest(),source_interval=[a.start,a.stop],all_legal_inputs=n,address_only_frontier_checked_all_legal=True,input_truth={str(q):hex(v)for q,v in inputs.items()},output_truth={str(q):hex(v)for q,v in outputs.items()},preserve_inputs=preserve,clean_pool=clean,untouched_nonzero_wires=[q for q in range(len(entry))if q not in used and entry[q]],source_static_toffoli=sum(line.startswith('CCX ')for line in lines[a.start:a.stop]),source_hmr=sum(line.startswith('HMR ')for line in lines[a.start:a.stop]))
    a.output.write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items()if k not in('input_truth','output_truth')},flush=True)

if __name__=='__main__':main()
