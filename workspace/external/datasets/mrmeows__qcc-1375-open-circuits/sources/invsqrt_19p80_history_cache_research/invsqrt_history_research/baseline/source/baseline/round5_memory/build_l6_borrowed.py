"""Bounded L6 / borrowed-buffer composition, with exact late decoder supplied.

The frozen L6 source already restores all six L bits after inner arithmetic;
do not run the older late-L4 transform a second time.
"""
from pathlib import Path
import argparse,gzip,hashlib,json,os,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/d)for d in ('round5_memory','round5_phase','round5_arithmetic','round3_memory','radical_norm','radical_phase','qubit','official/kickmix')]
import stream_two_shifts as S
import high_stream as H
import borrow_phase_delays as BPD
import dirty_flag7 as DF
import early_target_erasure as E
import affine_erasure as A
import memory67_relaxed as M
import borrow_allocator as B
import kickmix as km

def dump(path,value):path.write_bytes(gzip.compress((json.dumps(value,indent=2)+'\n').encode(),mtime=0))

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,default=ROOT/'round5_phase/l6_exact.logical.kmx');ap.add_argument('--output',type=Path,default=ROOT/'round5_memory/l6_borrowed65');ap.add_argument('--cap',type=int,default=65);ap.add_argument('--prepared',type=Path);a=ap.parse_args();os.chdir(ROOT)
    proof={}
    if a.prepared:
        lines=gzip.decompress(a.prepared.read_bytes()).decode().splitlines()
        proof['prepared_source']=str(a.prepared)
    else:
        lines=a.input.read_text().splitlines();proof['input_sha256']=hashlib.sha256(a.input.read_bytes()).hexdigest()
        lines,proof['low_stream']=S.transform(lines);print('LOW_STREAM',flush=True)
        lines,proof['high_stream']=H.transform(lines);print('HIGH_STREAM',flush=True)
        lines,proof['borrow_delays']=BPD.transform(lines);print('BORROW_DELAYS',flush=True)
        lines,proof['early_erasure']=E.transform(lines);print('EARLY_ERASURE',flush=True)
        proof['affine_erasure']=[]
        while True:
            found,reasons=A.scan(lines,32,40000,True);print('AFFINE',len(found),reasons,flush=True)
            if not found:break
            choice=max(found,key=lambda c:(c['removed_toffolis'],-len(c['targets']),-c['start']))
            lines,change=A.transform_one(lines,choice);proof['affine_erasure'].append(change)
        prepared=a.output.with_suffix('.prepared.kmx.gz');prepared.write_bytes(gzip.compress(('\n'.join(lines)+'\n').encode(),mtime=0))
        proof['prepared_source']=str(prepared)
    if a.cap<65:lines,proof['dirty_helper']=DF.transform(lines)
    M.phase_cache_evict.transform=lambda l:(l,dict(extra_toffolis=0,reason='Streamed high phase has no cached product'))
    choose=M.S.choose;trade=M.carry_trade.transform
    M.S.choose=lambda l,g,ignored:choose(l,g,a.cap)
    M.carry_trade.transform=lambda l,ignored:trade(l,a.cap)
    M.carry_trade.C.hash=lambda value:value
    lines,proof['memory']=M.transform('\n'.join(lines)+'\n')
    text='\n'.join(lines)+'\n';raw=a.output.with_suffix('.raw.kmx.gz');raw.write_bytes(gzip.compress(text.encode(),mtime=0))
    c=km.Circuit(text);s=c.operation_statistics();counts=B.live_count(lines);peaks=[];start=None
    for i,n in enumerate(counts+[0]):
        if n>a.cap and start is None:start=i
        if n<=a.cap and start is not None:peaks.append([start,i]);start=None
    proof['summary']=dict(Q=c.num_qubits,requested_cap=a.cap,static_toffolis=s.num_toffoli_like,T=s.num_t_like,
                          fine_rotations=s.num_z_pow(min_clifford_hierarchy_level=4),
                          peak_intervals=peaks,raw=str(raw),raw_text_sha256=hashlib.sha256(text.encode()).hexdigest())
    dump(a.output.with_suffix('.build.json.gz'),proof)
    print('RESULT',json.dumps(proof['summary']),flush=True)

if __name__=='__main__':main()
