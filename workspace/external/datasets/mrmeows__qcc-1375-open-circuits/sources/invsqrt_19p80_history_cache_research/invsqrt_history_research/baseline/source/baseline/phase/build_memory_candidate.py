#!/usr/bin/env python3
"""Reproducible, exact memory-optimized invsqrt candidate pipeline.

The frozen input circuit and table metadata are preserved. Every implicit-bit,
carry-match, tail-erasure and product-cache identity is exhaustively certified.
All approximating rotation angles are unchanged.
"""
from pathlib import Path
import argparse,sys,json,subprocess,re
ROOT=Path(__file__).resolve().parents[1]
for d in ['phase','qubit','gate','qrom','official/kickmix']:sys.path.insert(0,str(ROOT/d))
import kickmix as km
import implicit_curvature as C,implicit_highword as H
import controlled_s,phase_flag_stream,phase_mux_stream,phase_idle_park
import hoist_measurements,stream_carries,tail_erase,collapse_affine_tail,optimize_memory as M,reduce_tail_workspace as R,compact_conditions

def write(L,path):
 path.write_text('\n'.join(L)+'\n');return path

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--cap',type=int,choices=[74,75,76],required=True);ap.add_argument('--prefix',default=None);ap.add_argument('--cleanup',action='store_true');a=ap.parse_args()
 prefix=Path(a.prefix) if a.prefix else ROOT/'phase'/f'budget{a.cap}'
 stats={};L=(ROOT/'baseline.kmx').read_text().splitlines()
 table=json.loads((ROOT/'gate/curvature_table.json').read_text());base=json.loads((ROOT/'qubit/tables.json').read_text())
 L,stats['curvature']=C.transform(L,table,base,extended=a.cap<=75,delaytop=True)
 L,stats['highword']=H.transform(L,False,True)
 text,sm=controlled_s.transform('\n'.join(L)+'\n');assert len(sm)==1;L=text.splitlines();stats['controlled_s']=sm
 if a.cap<=75:L,stats['phase_flags']=phase_flag_stream.transform(L,both=False)
 L,stats['phase_mux']=phase_mux_stream.transform(L)
 if a.cap<=75:L,stats['phase_park']=phase_idle_park.transform(L,both=a.cap<=74)
 L,hm=hoist_measurements.transform(L);L=M.delay_constant(L);stats['hoisted_measurements']=len(hm)
 source=write(L,Path(str(prefix)+'_prepared.kmx'))
 preclean=Path(str(prefix)+'_preclean.kmx')
 subprocess.run([sys.executable,str(ROOT/'gate/exact_opt.py'),str(source),str(preclean),'--simplify-zero','--decompose-swaps','--keep-carry-resets'],check=True)
 L=preclean.read_text().splitlines()
 groups=stream_carries.S.carry_functions(L,stream_carries.SM.chains(L),complements=True)
 selected,blocked=stream_carries.choose(L,groups,a.cap)
 bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(L))))
 L,sr=stream_carries.rewrite(L,selected,bit);L,Q=M.recolor(L);stats['stream']={'cuts':sr,'expected_extra_toffolis':sum(r['cost'] for r in sr),'uncovered':blocked,'Q':Q}
 st=write(L,Path(str(prefix)+'_stream.kmx'))
 tr=tail_erase.analyze(st,a.cap);L,tm=tail_erase.transform(L,tr);stats['tail_erasure']=tm
 L,aff=collapse_affine_tail.transform(L);stats['affine_tail']=aff
 for j in range(3):
  L,changes=R.transform(L,a.cap);L,Q=M.recolor(L);stats['tail_fallback_'+str(j)]={'changes':changes,'Q':Q}
  if not changes:break
 selected,uncovered=M.select_stages(L,a.cap)
 L=M.rewrite_stages(L,selected);L,Q=M.recolor(L);stats['residual_maj']={'count':len(selected),'uncovered':len(uncovered),'Q':Q}
 for j in range(3):
  L,changes=R.transform(L,a.cap);L,Q=M.recolor(L)
  if not changes:break
 L,Q=M.recolor(L);target=write(L,Path(str(prefix)+'.kmx'));c=km.Circuit.from_file(target);c.to_file(str(prefix)+'.kmb',format='kmb')
 stats['Q']=Q;stats['static_toffolis']=c.operation_statistics().num_toffoli_like
 Path(str(prefix)+'.json').write_text(json.dumps(stats,indent=2))
 print('BUILT',target,'Q',Q,'staticT',stats['static_toffolis'],'carry_mean',stats['stream']['expected_extra_toffolis'],'tail_free',len(tm['changed']),flush=True)
 if a.cleanup:
  cached=Path(str(prefix)+'_cached.kmx');exact=Path(str(prefix)+'_exact.kmx')
  subprocess.run([sys.executable,str(ROOT/'qubit/cache_products_general.py'),str(target),str(cached),'--cap',str(Q)],check=True)
  subprocess.run([sys.executable,str(ROOT/'gate/exact_opt.py'),str(cached),str(exact),'--simplify-zero','--decompose-swaps'],check=True)
  L=exact.read_text().splitlines();L,changes=hoist_measurements.transform(L);L,Q=M.recolor(L);L,folded=compact_conditions.transform(L)
  final=write(L,Path(str(prefix)+'_final.kmx'));c=km.Circuit.from_file(final);c.to_file(str(prefix)+'_final.kmb',format='kmb')
  print('FINAL',final,'Q',Q,'staticT',c.operation_statistics().num_toffoli_like,flush=True)
if __name__=='__main__':main()
