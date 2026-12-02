from pathlib import Path
import sys,re
sys.path[:0]=['qrom','gate','qubit']
import dirty_leaf,dirty_complement,optimize_memory as M
for inp in sys.argv[1:]:
 L=Path(inp).read_text().splitlines();pending={};out=[]
 for l in L:
  if l.startswith('INFO_TAG'):continue
  qs=M.qs(l)
  if l.startswith('R '):pending[qs[0]]=l;continue
  for q in qs:
   if q in pending:out.append(pending.pop(q))
  out.append(l)
 assert not pending
 out,c=dirty_leaf.transform(out,len(out));out,d=dirty_complement.transform(out)
 p=Path(inp).with_name(Path(inp).stem+'_clean.kmx');p.write_text('\n'.join(out)+'\n');print(p,len(c),len(d))
