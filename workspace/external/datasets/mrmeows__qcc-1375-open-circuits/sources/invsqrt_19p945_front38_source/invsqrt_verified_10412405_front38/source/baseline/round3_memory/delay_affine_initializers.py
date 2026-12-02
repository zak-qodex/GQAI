from pathlib import Path
import sys,json
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'radical_norm'));import borrow_allocator as B

def writes(line):
 p=line.split();q=B.qs(line)
 if not q:return set()
 if p[0] in ['X','R','HMR']:return {q[0]}
 if p[0] in ['CX','CCX']:return {q[-1]}
 if p[0]=='SWAP':return set(q)
 if p[0]=='CSWAP':return set(q[1:])
 return set()

def transform(lines):
 active=set(range(22));candidates=[]
 for i,line in enumerate(lines):
  p=line.split();qs=B.qs(line)
  if p[0] in ['X','CX'] and qs[-1] not in active:
   target=qs[-1];j=i;controls=set()
   while j<len(lines):
    pp=lines[j].split();qq=B.qs(lines[j])
    if pp[0] not in ['X','CX'] or qq[-1]!=target:break
    if pp[0]=='CX':controls.add(qq[0])
    j+=1
   k=next((z for z in range(j,len(lines)) if target in B.qs(lines[z])),None)
   if k is not None and k>j and not any(controls&writes(l) for l in lines[j:k]):
    candidates.append(dict(start=i,end=j,late=k,target=target,controls=sorted(controls)))
  if p[0] not in ['APPEND_TO_REGISTER','REGISTER','INFO_TAG']:active.update(qs)
  if p[0]=='HMR':active.remove(qs[0])
 inserts={};remove=set()
 for c in candidates:
  inserts.setdefault(c['late'],[]).extend(lines[c['start']:c['end']]);remove.update(range(c['start'],c['end']))
 out=[]
 for i,l in enumerate(lines):
  out+=inserts.get(i,[])
  if i not in remove:out.append(l)
 return out,candidates
if __name__=='__main__':
 out,report=transform(Path(sys.argv[1]).read_text().splitlines());Path(sys.argv[2]).write_text('\n'.join(out)+'\n');Path(sys.argv[2]+'.delay.json').write_text(json.dumps(report,indent=2));print('DELAYED',len(report),report)
