"""Generic composable wrapper for exact Clifford carry-phase replacements.

API: transform(lines) -> (lines, report). Accepts allocated raw or optimized
KMX line lists. It restores clean-target markers, substitutes phase-only
scratch products, then certifies cubic-to-quadratic phase replacements on
the complete legal domain. CLI also runs the ordinary final exact cleanup.
"""
from pathlib import Path
import argparse,hashlib,json,os,subprocess,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/d)for d in ['round5_memory','round4_memory','radical_norm','official/kickmix']]
import phase_only_scratch_v2 as P
import quadratic_phase as Q
import borrow_allocator as B
import kickmix as km

def annotate(lines):
    active=set(range(22));out=[];count=0
    for line in lines:
        wires=B.qs(line)
        if line.startswith('CCX ')and wires[-1]not in active:
            out.append(f'R q{wires[-1]}');count+=1
        if not line.startswith(('REGISTER','APPEND_TO_REGISTER','INFO_TAG')):active.update(wires)
        out.append(line)
        if line.startswith('HMR '):active.remove(wires[0])
    return out,count

def transform(lines):
    source_sha256=hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest()
    lines,resets=annotate(lines)
    lines,scratch=P.transform(lines)
    lines,phase=Q.transform(lines)
    return lines,dict(source_text_sha256=source_sha256,inserted_clean_markers=resets,
                      phase_scratch=scratch,quadratic_phase=phase)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');a=ap.parse_args()
    src=Path(a.input).resolve();output=Path(a.output).resolve();os.chdir(ROOT)
    c=km.Circuit.from_file(src);lines,proof=transform(str(c).splitlines())
    raw=output.with_suffix('.raw.kmx');raw.write_text('\n'.join(lines)+'\n')
    env=dict(os.environ);env['PYTHONPATH']=str(ROOT/'official/kickmix')
    subprocess.run([sys.executable,'-u',str(ROOT/'gate/exact_opt.py'),str(raw),str(output.with_suffix('.kmx')),'--simplify-zero','--decompose-swaps'],cwd=ROOT,env=env,check=True)
    binary=output.with_suffix('.kmb');c=km.Circuit.from_file(binary);s=c.operation_statistics()
    proof.update(source_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),Q=c.num_qubits,
                 static_toffolis=s.num_toffoli_like,T=s.num_t_like,fine_rotations=s.num_z_pow(min_clifford_hierarchy_level=4))
    output.with_suffix('.build.json').write_text(json.dumps(proof,indent=2)+'\n')
    print({k:v for k,v in proof.items()if k not in ['phase_scratch','quadratic_phase']},flush=True)
if __name__=='__main__':main()
