from pathlib import Path
import re,sys,json
ROOT=Path(__file__).resolve().parents[1];sys.path[:0]=[str(ROOT/'radical_phase'),str(ROOT/'radical_norm')]
from address_probe import states_at,N
import borrow_allocator as B

def transform(lines):
 start=next(i for i,l in enumerate(lines) if l=='CCX q64 q58 q69')
 stop=next(i+1 for i in range(start,len(lines)) if lines[i]=='CZ q64 q58 if b0')
 # Extend through idle gap until next read or write of the parked carry.
 stop=next(i for i in range(stop,len(lines)) if 68 in B.qs(lines[i]))
 state=states_at(lines,start);full=(1<<N)-1
 assert state[68]==(full^state[2])&(full^state[55])
 assert not any(68 in B.qs(l) for l in lines[start:stop])
 end=states_at(lines,stop);assert state[2]==end[2] and state[55]==end[55]
 bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))
 park=[f'HMR q68 b{bit}']
 restore=['R q68','X q2','X q55','CCX q2 q55 q68','X q55','X q2',f'Z q68 if b{bit}']
 out=lines[:start]+park+lines[start:stop]+restore+lines[stop:]
 return out,dict(start=start,stop=stop,target=68,formula='NOR(q2,q55)',extra_toffolis=1,verified_inputs=N)
if __name__=='__main__':
 lines,report=transform(Path(sys.argv[1]).read_text().splitlines());p=Path(sys.argv[2]);p.write_text('\n'.join(lines)+'\n');p.with_suffix('.phasepark.json').write_text(json.dumps(report,indent=2));print(report)
