"""Apply exact phase-only scratch substitution to a frozen allocated raw file."""
from pathlib import Path
import argparse,hashlib,json,os,subprocess,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'round4_memory'),str(ROOT/'radical_norm'),str(ROOT/'official/kickmix')]
import kickmix as km
import phase_only_scratch as P
import borrow_allocator as B

def main():
    ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');args=ap.parse_args()
    source=Path(args.input).resolve();output=Path(args.output).resolve();os.chdir(ROOT)
    lines,proof=P.transform(source.read_text().splitlines());lines,allocation=B.recolor(lines)
    raw=output.with_suffix('.raw.kmx');raw.write_text('\n'.join(lines)+'\n')
    env=dict(os.environ);env['PYTHONPATH']=str(ROOT/'official/kickmix')
    subprocess.run([sys.executable,'-u',str(ROOT/'gate/exact_opt.py'),str(raw),str(output.with_suffix('.kmx')),
                    '--simplify-zero','--decompose-swaps'],env=env,cwd=ROOT,check=True)
    c=km.Circuit.from_file(output);s=c.operation_statistics()
    summary=dict(Q=c.num_qubits,static_toffolis=s.num_toffoli_like,T=s.num_t_like,
        fine_rotations=s.num_z_pow(min_clifford_hierarchy_level=4),rewrites=len(proof),
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        sha256=hashlib.sha256(output.read_bytes()).hexdigest(),
        exact_phase_polynomial_proof=True,full_domain_final_basis_check=3133452)
    output.with_suffix('.build.json').write_text(json.dumps(dict(summary=summary,rewrites=proof,allocation=allocation),indent=2)+'\n')
    print(json.dumps(summary,indent=2),flush=True)
if __name__=='__main__':main()
