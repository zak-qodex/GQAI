"""Reproduce full shared-address candidate from the frozen reflected source."""
from pathlib import Path
import argparse,hashlib,json,os,subprocess,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/d) for d in ['round4_root','round3_memory','radical_norm','radical_newton','radical_phase','radical_linear','qubit','official/kickmix']]
import kickmix as km
import build_helper,shared_address,phase_carry_park,memory67_relaxed,coarse_scheduled_late67
import parity_lword
build_helper.curvature_generic.transform=coarse_scheduled_late67.transform
build_helper.address_helpers.transform=shared_address.transform

def main():
 ap=argparse.ArgumentParser();ap.add_argument('paths',nargs='+');ap.add_argument('--certificate',type=Path);ap.add_argument('--l5',action='store_true');ap.add_argument('--late',type=Path);ap.add_argument('--late-parity',type=Path);ap.add_argument('--logical-only',action='store_true');args=ap.parse_args();os.chdir(ROOT)
 assert len(args.paths) in [1,2]
 input_path=Path(args.paths[0]).resolve() if len(args.paths)==2 else ROOT/'radical_norm/both_reflect76.kmb'
 output_path=args.paths[-1]
 if args.certificate:shared_address.CERTIFICATE=args.certificate.resolve()
 output=Path(output_path).resolve();output.parent.mkdir(parents=True,exist_ok=True)
 work=output.parent/(output.stem+'_build');work.mkdir(exist_ok=True)
 source=str(km.Circuit.from_file(input_path))
 assert hashlib.sha256(source.encode()).hexdigest()=='5f318ffb470e37f2b6225444dbccc4572858cde400bc004bb0e4d1223ac09e20'
 read=lambda p:json.loads((ROOT/p).read_text())
 extra=read('round3_root/l5/extra.json' if args.l5 else 'round3_memory/l4_extra.json')
 early=read('round3_root/l5/early.json' if args.l5 else 'round3_memory/l4_early.phase_lword.json')
 late_certificate=json.loads(args.late.read_text()) if args.late else read('round3_root/l5/late.json' if args.l5 else 'round3_memory/l4.late.json')
 _,logical,structural,late=build_helper.build(source,read('radical_newton/address_helper_scratch.json'),extra,early,late_certificate,read('round3_memory/l4_direct.json'),work/'before_late.kmx')
 if args.late_parity:
  logical,structural['parity_lword']=parity_lword.transform(logical,late,json.loads(args.late_parity.read_text()),structural.get('late_control_relabel'))
 (work/'l4.logical.kmx').write_text('\n'.join(logical)+'\n')
 logical,parking=phase_carry_park.transform(logical)
 (work/'phasepark.logical.kmx').write_text('\n'.join(logical)+'\n')
 if args.logical_only:
  output.with_suffix('.logical_build.json').write_text(json.dumps(dict(structural=structural,parking=parking),indent=2)+'\n')
  print('LOGICAL',work/'phasepark.logical.kmx',flush=True);return
 lines,memory=memory67_relaxed.transform('\n'.join(logical)+'\n')
 raw=work/'raw.kmx';raw.write_text('\n'.join(lines)+'\n')
 env=dict(os.environ);env['PYTHONPATH']=str(ROOT/'official/kickmix')
 subprocess.run([sys.executable,'-u',str(ROOT/'gate/exact_opt.py'),str(raw),str(output.with_suffix('.kmx')),'--simplify-zero','--decompose-swaps'],env=env,cwd=ROOT,check=True)
 c=km.Circuit.from_file(output.with_suffix('.kmb'));s=c.operation_statistics()
 summary=dict(Q=c.num_qubits,static_toffolis=s.num_toffoli_like,T=s.num_t_like,fine_rotations=s.num_z_pow(min_clifford_hierarchy_level=4),sha256=hashlib.sha256(output.with_suffix('.kmb').read_bytes()).hexdigest(),address_toffolis=structural['address']['extra_toffolis'])
 output.with_suffix('.build.json').write_text(json.dumps(dict(summary=summary,structural=structural,parking=parking,memory=memory),indent=2)+'\n')
 print(json.dumps(summary),flush=True)

if __name__=='__main__':main()
