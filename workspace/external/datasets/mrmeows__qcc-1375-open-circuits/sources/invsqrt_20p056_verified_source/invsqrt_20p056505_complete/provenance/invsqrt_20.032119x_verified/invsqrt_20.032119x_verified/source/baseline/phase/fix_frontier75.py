#!/usr/bin/env python3
"""Two exact local memory fixes for the bounded 75-qubit frontier trial."""
from pathlib import Path
import sys,json
ROOT=Path(__file__).resolve().parents[1]
for d in ['qubit','qrom','official/kickmix']:sys.path.insert(0,str(ROOT/d))
import optimize_memory as M,hoist_measurements as H,reduce_tail_workspace as R
import kickmix as km

def transform(L):
 out=[];changes=[];i=0;lc=M.live_count(L)
 while i<len(L):
  if i+7<len(L) and L[i].startswith('R q') and L[i+1].startswith('CCX ') and L[i+2].startswith('CX ') and L[i+3].startswith('CCX '):
   d=M.qs(L[i])[0];a,b,d2=M.qs(L[i+1]);u,v=M.qs(L[i+2]);d3,t,u2=M.qs(L[i+3]);hm=L[i+6].split()
   if max(lc[i:i+8])>75 and d==d2==d3 and u==u2 and len({a,b,d,t,u,v})==6 and L[i+4]==L[i+2] and L[i+5]==f'CX q{d} q{t}' and hm[:2]==['HMR',f'q{d}'] and L[i+7]==f'CZ q{a} q{b} if {hm[2]}' and R.bit_dead_after(L,i+8,hm[2]):
    dirty=next(q for q in range(22) if q not in {a,b,d,t,u,v})
    out.extend([f'CX q{u} q{v}',f'CCX q{a} q{b} q{dirty}',f'CCX q{dirty} q{t} q{u}',f'CCX q{a} q{b} q{dirty}',f'CCX q{dirty} q{t} q{u}',f'CX q{u} q{v}',f'CCX q{a} q{b} q{t}'])
    changes.append({'start':i,'a':a,'b':b,'t':t,'u':u,'v':v,'dirty':dirty});i+=8;continue
  out.append(L[i]);i+=1
 out,hoists=H.transform(out);out,Q=M.recolor(out)
 return out,{'tail_changes':changes,'hoists':hoists,'Q':Q}
if __name__=='__main__':
 p=Path(sys.argv[1]);target=Path(sys.argv[2]);out,meta=transform(p.read_text().splitlines());assert len(meta['tail_changes'])==1;target.write_text('\n'.join(out)+'\n');target.with_suffix('.json').write_text(json.dumps(meta,indent=2));c=km.Circuit('\n'.join(out));c.to_file(str(target.with_suffix('.kmb')),format='kmb');print('Q',meta['Q'],'staticToff',c.operation_statistics().num_toffoli_like,'changes',meta['tail_changes'],'hoists',len(meta['hoists']))
