"""Commute an HMR, or its preceding closed phase block, before disjoint work.

Both quantum operands and classical operands must be disjoint from crossed
instructions. No condition boundary is crossed. The optional closed block
lets an old outcome's phase repair stay before a new HMR reuses its bit.
Only moves that strictly reduce excess live-wire occupancy are accepted.
"""
from pathlib import Path
import argparse,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'radical_norm'))
import borrow_allocator as B

def transform(lines,cap):
    lines=list(lines);moves=[]
    while True:
        counts=B.live_count(lines);old_score=sum(max(0,n-cap) for n in counts);old_peak=max(counts)
        if not old_score:break
        accepted=False
        for end,line in enumerate(lines):
            if not line.startswith('HMR ') or counts[end]<=cap:continue
            starts=[end]
            if end and lines[end-1]=='POP_CONDITION':
                depth=1;j=end-2
                while j>=0:
                    op=lines[j].split()[0]
                    if op=='POP_CONDITION':depth+=1
                    elif op=='PUSH_CONDITION':
                        depth-=1
                        if not depth:break
                    elif op not in ['X','CX','Z','CZ','CCZ','NEG']:break
                    j-=1
                if j>=0 and depth==0:starts.insert(0,j)
            for start in starts:
                block=lines[start:end+1]
                quantum={q for l in block for q in B.qs(l)}
                classical={int(b) for l in block for b in re.findall(r'\bb(\d+)\b',l)}
                before=start
                while before>0:
                    crossed=lines[before-1];op=crossed.split()[0]
                    if op in ['PUSH_CONDITION','POP_CONDITION','APPEND_TO_REGISTER','REGISTER','INFO_TAG']:break
                    if quantum&set(B.qs(crossed)):break
                    if classical&set(map(int,re.findall(r'\bb(\d+)\b',crossed))):break
                    before-=1
                if before==start:continue
                candidate=lines[:before]+block+lines[before:start]+lines[end+1:]
                changed=B.live_count(candidate);score=sum(max(0,n-cap) for n in changed)
                if score>=old_score or max(changed)>old_peak:continue
                moves.append(dict(start=start,end=end,before=before,quantum=sorted(quantum),classical=sorted(classical),
                                  reduced_excess=old_score-score,old_peak=old_peak,new_peak=max(changed)))
                lines=candidate;accepted=True;break
            if accepted:break
        if not accepted:break
    return lines,moves

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input');ap.add_argument('output');ap.add_argument('--cap',type=int,default=66);a=ap.parse_args()
    out,moves=transform(Path(a.input).read_text().splitlines(),a.cap);p=Path(a.output);p.write_text('\n'.join(out)+'\n')
    p.with_suffix('.eager.json').write_text(json.dumps(moves,indent=2)+'\n');print(json.dumps(moves,indent=2))
