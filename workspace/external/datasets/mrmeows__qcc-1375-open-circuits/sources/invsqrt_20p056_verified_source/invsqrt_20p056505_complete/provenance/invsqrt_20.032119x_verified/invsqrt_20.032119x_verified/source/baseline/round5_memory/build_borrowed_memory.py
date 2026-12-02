"""Compose borrowed phase delays, late L restoration and preallocated erasure.

The input is a logical both_stream source. Frozen upstream source files
are imported without being edited. Each transform emits its own exact
proof report. This builder stops after raw allocation unless --finish is
requested, letting the parent apply the final shared optimizers once.
"""
from pathlib import Path
import argparse,gzip,hashlib,json,os,subprocess,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/d)for d in ['round5_memory','round5_arithmetic','round3_memory','radical_norm','radical_phase','qubit','official/kickmix']]
import borrow_phase_delays as BPD
import dirty_flag7 as DF
import delay_lword_inner as DL
import early_target_erasure as E
import affine_erasure as A
import memory67_relaxed as M
import kickmix as km

def main():
    ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');ap.add_argument('--cap',type=int,default=66)
    ap.add_argument('--dirty-helper',action='store_true');ap.add_argument('--finish',action='store_true');ap.add_argument('--already-borrowed',action='store_true');ap.add_argument('--compact',action='store_true')
    args=ap.parse_args();source=Path(args.input).resolve();output=Path(args.output).resolve();os.chdir(ROOT)
    lines=source.read_text().splitlines();proof={}
    if not args.already_borrowed:lines,proof['borrowed_delays']=BPD.transform(lines)
    if args.dirty_helper:lines,proof['dirty_flag7']=DF.transform(lines)
    cert=json.loads((ROOT/'round5_arithmetic/two_shift_lateL.logical.certificate.json').read_text())
    oldreport=json.loads((ROOT/'round4_root/shared51_late20.build.json').read_text())
    lines,proof['late_lword']=DL.transform(lines,cert,oldreport)
    lines,proof['early_erasure']=E.transform(lines)
    proof['affine_erasure']=[]
    while True:
        found,reasons=A.scan(lines,32,40000,True);print('AFFINE',len(found),reasons,flush=True)
        if not found:break
        choice=max(found,key=lambda c:(c['removed_toffolis'],-len(c['targets']),-c['start']))
        lines,change=A.transform_one(lines,choice);proof['affine_erasure'].append(change)
    logical=output.with_suffix('.logical.kmx')
    if not args.compact:logical.write_text('\n'.join(lines)+'\n')
    M.phase_cache_evict.transform=lambda l:(l,dict(extra_toffolis=0,reason='Streamed high phase has no cached product'))
    choose=M.S.choose;trade=M.carry_trade.transform
    M.S.choose=lambda l,g,ignored:choose(l,g,args.cap)
    M.carry_trade.transform=lambda l,ignored:trade(l,args.cap)
    M.carry_trade.C.hash=lambda value:value
    lines,proof['memory']=M.transform('\n'.join(lines)+'\n')
    raw=output.with_suffix('.raw.kmx');raw_text='\n'.join(lines)+'\n'
    if args.compact:
        raw=output.with_suffix('.raw.kmx.gz');raw.write_bytes(gzip.compress(raw_text.encode(),mtime=0))
    else:raw.write_text(raw_text)
    c=km.Circuit('\n'.join(lines)+'\n');s=c.operation_statistics()
    proof['summary']=dict(source=str(source),source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                          requested_cap=args.cap,Q=c.num_qubits,static_toffolis=s.num_toffoli_like,T=s.num_t_like,
                          fine_rotations=s.num_z_pow(min_clifford_hierarchy_level=4),raw_path=str(raw),raw_text_sha256=hashlib.sha256(raw_text.encode()).hexdigest(),raw_sha256=hashlib.sha256(raw.read_bytes()).hexdigest())
    if args.finish:
        assert not args.compact,'Apply final cleanup directly to decompressed line list for compact handoff'
        env=dict(os.environ);env['PYTHONPATH']=str(ROOT/'official/kickmix')
        subprocess.run([sys.executable,'-u',str(ROOT/'gate/exact_opt.py'),str(raw),str(output.with_suffix('.kmx')),'--simplify-zero','--decompose-swaps'],cwd=ROOT,env=env,check=True)
        binary=output.with_suffix('.kmb');c=km.Circuit.from_file(binary);s=c.operation_statistics()
        proof['finished']=dict(Q=c.num_qubits,static_toffolis=s.num_toffoli_like,T=s.num_t_like,fine_rotations=s.num_z_pow(min_clifford_hierarchy_level=4),sha256=hashlib.sha256(binary.read_bytes()).hexdigest())
    report=json.dumps(proof,indent=2)+'\n'
    if args.compact:output.with_suffix('.build.json.gz').write_bytes(gzip.compress(report.encode(),mtime=0))
    else:output.with_suffix('.build.json').write_text(report)
    print('RESULT',json.dumps(proof['summary']),flush=True)
if __name__=='__main__':main()
