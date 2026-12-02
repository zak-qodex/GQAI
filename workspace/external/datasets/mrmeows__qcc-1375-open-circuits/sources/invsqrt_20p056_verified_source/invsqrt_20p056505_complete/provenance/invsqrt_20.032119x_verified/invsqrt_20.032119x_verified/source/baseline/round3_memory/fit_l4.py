from pathlib import Path
import json,sys
ROOT=Path(__file__).resolve().parents[1]
for d in ['radical_newton','radical_phase','radical_linear','radical_norm','official/kickmix']:
 sys.path.insert(0,str(ROOT/d))
import highword_parity_products as H
import curvature_extra_l3 as C
import phase_flags_generic,phase_address_park,lookup_flag_park,phase_lword_park
import kickmix as km
OUT=ROOT/'round3_memory';OMITL=[61,28,55,54];CV=C.C['outputs']

def search_one(t,omit,seed,counts=(5,6,7)):
 for k in counts:
  r=H.search([t],omit=omit,products=k,tries=100 if k<6 else 40,seed=seed+k)
  if 'relations' in r:return r['relations'][0]
 raise ValueError((t,'no fit'))

def main():
 lines=str(km.Circuit.from_file(ROOT/'radical_norm/both_reflect76.kmx')).splitlines()
 lines,_=phase_flags_generic.transform(lines);lines,_=phase_address_park.transform(lines,True);lines,_=lookup_flag_park.transform(lines,one=True)
 start,end=phase_lword_park.boundaries(lines);word=phase_lword_park.outer_runs(lines)[0][2];targets=[word[j] for j in [19,18,17,16]]
 before,after,tables=phase_lword_park.checkpoint_tables(lines,start,end,targets)
 old=H.ALL;H.ALL=tables
 try:
  relations=[]
  for j,t in enumerate(targets):relations.append(search_one(t,targets[j+1:],20261026+j,counts=(5,6,7)))
 finally:H.ALL=old
 early=dict(targets=targets,relations=relations,verified_addresses=256)
 out,meta=phase_lword_park.transform(lines,(19,18,17,16),early,True)
 (OUT/'l4_early.phase_lword.json').write_text(json.dumps(meta,indent=2));(OUT/'l4_early.kmx').write_text('\n'.join(out)+'\n')
 print('EARLY',targets,[r['toffolis'] for r in relations],flush=True)
 direct=[];known=[]
 for j,t in enumerate([72,63,71]):
  omit=OMITL+[48]+[q for q in CV if q not in known and q!=t]
  direct.append(search_one(t,omit,20261100+j,counts=(5,6,7)));known.append(t)
 (OUT/'l4_direct.json').write_text(json.dumps(dict(targets=known,relations=direct,verified_addresses=256),indent=2))
 print('DIRECT',known,[r['toffolis'] for r in direct],flush=True)
 extra=[]
 extra.append(search_one(58,OMITL+[57,68,59,76,44,67,48],20261258))
 for j,t in enumerate([57,68,59]):
  extra.append(search_one(t,OMITL+[44,67,48]+[57,68,59][j+1:],20261300+t,counts=(4,5,6,7)))
 combined=dict(targets=[r['target'] for r in extra],relations=extra,toffolis=sum(r['toffolis'] for r in extra),stages={'before76':[58],'after76':[57,68,59]},verified_inputs=3133452)
 (OUT/'l4_extra.json').write_text(json.dumps(combined,indent=2))
 print('EXTRA',[(r['target'],r['toffolis']) for r in extra],flush=True)
if __name__=='__main__':main()
