from pathlib import Path
import sys,json
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'radical_norm'));import borrow_allocator as B

def transform(lines):
 out=lines[:];changes=[]
 # Move a disjoint trailing carry-sum CNOT ahead of an HMR that only
 # terminates the preceding carry.  This exposes a standard MAJ/UMA pair.
 for i in range(len(out)-1):
  if not out[i].startswith('HMR ') or not out[i+1].startswith('CX '):continue
  if set(B.qs(out[i]))&set(B.qs(out[i+1])):continue
  if i>=1 and out[i-1].startswith('CX '):
   c,a=B.qs(out[i-1]);x,t=B.qs(out[i+1])
   if B.qs(out[i])!=[c] or x!=a:continue
   out[i],out[i+1]=out[i+1],out[i];changes.append(i)
 return out,changes
if __name__=='__main__':
 out,changes=transform(Path(sys.argv[1]).read_text().splitlines());Path(sys.argv[2]).write_text('\n'.join(out)+'\n');print('commuted',changes)
