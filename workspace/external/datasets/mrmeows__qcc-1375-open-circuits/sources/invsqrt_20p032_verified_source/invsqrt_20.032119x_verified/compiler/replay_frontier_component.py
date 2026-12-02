"""Deterministically rebuild a saved phase-clean frontier, without search.

The frozen38-Toffoli frontend is reconstructed from its Boolean synthesis
certificate. This file depends only on the Python standard library. Every
address and every independent random-X measurement phase is checked again.
"""
from pathlib import Path
import argparse,hashlib,json,re
F=(1<<256)-1

def parity_product(target,left,right):
    left=set(left);right=set(right);p1=min(left-{-1});v=right.copy()
    if p1 in v:v^=left^{p1}
    p2=min(v-{-1,p1})
    first=([f'X q{p1}']if -1 in left else[])+[f'CX q{q} q{p1}'for q in sorted(left-{-1,p1})]
    second=([f'X q{p2}']if -1 in v else[])+[f'CX q{q} q{p2}'for q in sorted(v-{-1,p2})]
    return first+second+[f'CCX q{p1} q{p2} q{target}']+list(reversed(second))+list(reversed(first))

def finish_basis(out,completed,targets,pool):
    positions=[r['wire']for r in completed]
    for i,target in enumerate(targets):
        q=positions[i]
        if q==target:continue
        out.append(f'SWAP q{q} q{target}')
        for j,pos in enumerate(positions):
            if pos==q:positions[j]=target
            elif pos==target:positions[j]=q
    matrix=[r['mask']for r in completed]
    for col in range(len(targets)):
        pivot=next(i for i in range(col,len(targets))if matrix[i]>>col&1)
        if pivot!=col:
            matrix[pivot],matrix[col]=matrix[col],matrix[pivot];out.append(f'SWAP q{targets[pivot]} q{targets[col]}')
        for row in range(len(targets)):
            if row!=col and matrix[row]>>col&1:
                matrix[row]^=matrix[col];out.append(f'CX q{targets[col]} q{targets[row]}')
    assert matrix==[1<<i for i in range(len(targets))]
    for q in sorted(set(pool)-set(targets)):out.append(f'HMR q{q} b6499')

def verify(block,initial,desired):
    q=dict(initial);phases={};latest={};events=0
    for line in block:
        p=line.split();op=p[0];w=list(map(int,re.findall(r'\bq(\d+)\b',line)))
        if op=='R':assert not q.get(w[0],0);q[w[0]]=0
        elif op=='X':q[w[0]]^=F
        elif op=='CX':q[w[1]]=q.get(w[1],0)^q[w[0]]
        elif op=='CCX':q[w[2]]=q.get(w[2],0)^(q[w[0]]&q[w[1]])
        elif op=='SWAP':q[w[0]],q[w[1]]=q.get(w[1],0),q.get(w[0],0)
        elif op=='HMR':latest[p[2]]=events;phases[events]=q.get(w[0],0);q[w[0]]=0;events+=1
        elif op in('Z','CZ','NEG'):
            assert p[-2]=='if';v=F
            for wire in w:v&=q[wire]
            phases[latest[p[-1]]]^=v
        else:raise AssertionError(line)
    assert {w:v for w,v in q.items()if v}==desired
    assert not any(phases.values())
    return events

def main():
    ap=argparse.ArgumentParser();ap.add_argument('interface',type=Path);ap.add_argument('certificate',type=Path);ap.add_argument('output',type=Path);ap.add_argument('--compare',type=Path);a=ap.parse_args()
    data=json.loads(a.interface.read_text());proof=json.loads(a.certificate.read_text());initial={int(q):int(v,16)for q,v in data['input_truth'].items()};desired={int(q):int(v,16)for q,v in data['output_truth'].items()}
    preserve=set(data['preserve_inputs']);targets=sorted(set(desired)-preserve);pool=list(data['clean_pool']);values=dict(initial);active=[];block=[];measured=[]
    def parity(side):
        v=0
        for q in side:v^=F if q==-1 else values[q]
        return v
    def retire(q):
        event=proof['measured'][len(measured)];assert event['wire']==q and int(event['value'],16)==values[q]
        block.append(f"HMR q{q} {event['measurement']}");del values[q];measured.append(event)
        if q in active:active.remove(q)
    for c in proof['decoders']:
        if len(values)==proof['function_budget']:retire(active[0])
        cached={int(k):v for k,v in c['cached'].items()}
        for j,wire in cached.items():
            assert wire not in values
            left,right=c['products'][j];value=parity(left)&parity(right)
            block.append(f'R q{wire}');block.extend(parity_product(wire,left,right));values[wire]=value;active.append(wire)
        wire=c['wire'];assert wire not in values;block.append(f'R q{wire}')
        actual=F if c['constant']else 0
        for j,(left,right)in enumerate(c['products']):
            actual^=parity(left)&parity(right)
            if j in cached:block.append(f'CX q{cached[j]} q{wire}')
            else:block.extend(parity_product(wire,left,right))
        if c['constant']:block.append(f'X q{wire}')
        for w in c['linear']:actual^=values[w];block.append(f'CX q{w} q{wire}')
        assert actual==int(c['value'],16);values[wire]=actual
    for q in active[:]:retire(q)
    for q in sorted(set(initial)-preserve):retire(q)
    assert measured==proof['measured']
    finish_basis(block,proof['decoders'],targets,pool)
    for repair in proof['repairs']:
        for wires in repair['terms']:
            gate='NEG'if not wires else f'Z q{wires[0]}'if len(wires)==1 else f'CZ q{wires[0]} q{wires[1]}'
            block.append(f"{gate} if {repair['measurement']}")
    events=verify(block,initial,desired);assert events==proof['independent_random_X_measurements']
    toffolis=sum(l.startswith('CCX ')for l in block);assert toffolis==proof['toffolis']
    raw=('\n'.join(block)+'\n').encode()
    if a.compare:assert raw==a.compare.read_bytes(),'Replayed gate text differs'
    a.output.write_bytes(raw)
    report=dict(status='EXACT_DETERMINISTIC_FRONTIER_REPLAY_PASS',all_256_addresses=True,all_independent_measurement_phases_zero=True,random_X_measurements=events,Toffolis=toffolis,byte_for_byte_equal=None if not a.compare else True,sha256=hashlib.sha256(raw).hexdigest(),search_required=False)
    a.output.with_suffix('.replay.json').write_text(json.dumps(report,indent=2)+'\n');print(report)

if __name__=='__main__':main()
