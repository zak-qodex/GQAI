from encoded_context import *
import late_cubic_probe as Late
D=context();records=[]
for pt in D['points']:
 print('POINT',pt['label'],'live',len(pt['eligible']),'rank',len(pt['basis']),flush=True)
 for label,hs in [('all_H',D['Hsig']),('all_L_seed',D['Lsig'])]:
  base=dict(pt['basis']);cols=[]
  for a,h in enumerate(hs):
   cols.append(h);cols.extend(h&pt['sigs'][q]for q in pt['eligible'])
  cols.extend(hs[a]&hs[b]for a in range(len(hs))for b in range(a))
  for j,v in enumerate(cols,len(pt['columns'])):add(base,v,1<<j)
  found=[name for name,t in D['target_sig'].items()if not reduce(t,base)[0]];r=dict(point=pt['label'],helpers=label,rank=len(base),found=found);records.append(r);print(r,flush=True)
(ROOT/'round4_phase/encoded_relaxation_probe.json').write_text(json.dumps(records,indent=2))
Late.context=context
Late.main('encoded_late_cubic_probe')
