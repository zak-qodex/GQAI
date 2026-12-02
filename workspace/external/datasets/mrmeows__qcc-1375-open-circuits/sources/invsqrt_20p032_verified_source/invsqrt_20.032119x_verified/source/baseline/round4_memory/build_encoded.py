"""Allocate and certify the new flag-encoded phase architecture."""
from pathlib import Path
import argparse,json,hashlib,os,re,subprocess,sys
ROOT=Path(__file__).resolve().parents[1]
for d in ['round4_memory','round3_memory','official/kickmix']:sys.path.insert(0,str(ROOT/d))
import kickmix as km
import memory67_relaxed as M
import encode_phase_flags as E
import phase_only_scratch_v2 as P
import eager_measurements as EM

def allocate(source,cap,phase_scratch=False,eager=False,post_phase_scratch=False,post_eager=False):
    lines=source.splitlines()
    lines,bridge=M.memory68.two_flag_bridge(lines);lines,cache=M.phase_cache_evict.transform(lines)
    lines,delays0=M.DI.transform(lines);lines,commutes0=M.CR.transform(lines)
    lines,resets=M.annotate_zero_lifetimes(lines)
    phase_rewrites=[]
    if phase_scratch:lines,phase_rewrites=P.transform(lines)
    early_moves=[]
    if eager:lines,early_moves=EM.transform(lines,cap)
    M.S.M.live_count=M.B.live_count
    groups=M.S.S.carry_functions(lines,M.S.SM.chains(lines,8),complements=True)
    selected,blocked=M.S.choose(lines,groups,cap)
    fresh=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))
    lines,cuts=M.S.rewrite(lines,selected,fresh);lines,_=M.B.recolor(lines)
    lines,commutes1=M.CR.transform(lines);lines,trade=M.carry_trade.transform(lines,cap)
    lines,delays1=M.DI.transform(lines)
    late_moves=[]
    if phase_scratch or post_phase_scratch:
        lines,late_phase_rewrites=P.transform(lines);phase_rewrites+=late_phase_rewrites
    if eager or post_eager:lines,late_moves=EM.transform(lines,cap)
    lines,allocation=M.B.recolor(lines)
    report=dict(requested_cap=cap,actual_Q=allocation['Q'],bridge=bridge,cache=cache,
                carry_cuts=cuts,tail_trade=trade,uncovered_before_trade=blocked,
                additional_mean=bridge['extra_toffolis']+cache['extra_toffolis']+sum(c['cost'] for c in cuts)+trade['extra_toffolis'],
                phase_scratch=phase_rewrites,eager_before=early_moves,eager_after=late_moves)
    return lines,report

def main():
    ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');ap.add_argument('--cap',type=int,default=67);ap.add_argument('--cached',action='store_true');ap.add_argument('--plain',action='store_true');ap.add_argument('--phase-scratch',action='store_true');ap.add_argument('--eager',action='store_true');ap.add_argument('--post-phase-scratch',action='store_true');ap.add_argument('--post-eager',action='store_true')
    args=ap.parse_args();source=Path(args.input).resolve();output=Path(args.output).resolve();os.chdir(ROOT)
    if args.plain:lines=source.read_text().splitlines();phase=dict(encoded=False)
    else:lines,phase=E.transform(source.read_text().splitlines(),args.cached)
    logical=output.with_suffix('.logical.kmx');logical.write_text('\n'.join(lines)+'\n')
    allocated,memory=allocate('\n'.join(lines)+'\n',args.cap,args.phase_scratch,args.eager,args.post_phase_scratch,args.post_eager)
    raw=output.with_suffix('.raw.kmx');raw.write_text('\n'.join(allocated)+'\n')
    env=dict(os.environ);env['PYTHONPATH']=str(ROOT/'official/kickmix')
    subprocess.run([sys.executable,'-u',str(ROOT/'gate/exact_opt.py'),str(raw),str(output.with_suffix('.kmx')),
                    '--simplify-zero','--decompose-swaps'],env=env,cwd=ROOT,check=True)
    circuit=km.Circuit.from_file(output);stats=circuit.operation_statistics()
    summary=dict(Q=circuit.num_qubits,static_toffolis=stats.num_toffoli_like,T=stats.num_t_like,
                 fine_rotations=stats.num_z_pow(min_clifford_hierarchy_level=4),
                 source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                 sha256=hashlib.sha256(output.read_bytes()).hexdigest())
    output.with_suffix('.build.json').write_text(json.dumps(dict(summary=summary,phase=phase,memory=memory),indent=2)+'\n')
    print(json.dumps(summary,indent=2),flush=True)
if __name__=='__main__':main()
