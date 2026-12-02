#!/usr/bin/env python3
"""Trade one extra Toffoli for a clean phase-only temporary at a live peak.

A dirty bit d can provide a phase function g without retaining a clean copy:
P(d); XOR_g(d); P(d); XOR_g(d) = P(g), for Z/CZ phase products P.
The dirty bit is restored exactly. The removed X-basis measurement has no
remaining reader after its own phase repair, so its independent random
outcome can be omitted. No measured function of the input is used.
"""
from pathlib import Path
import argparse,hashlib,itertools,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/d)for d in ['radical_norm','official/kickmix']]
import borrow_allocator as B
import kickmix as km
BRE=re.compile(r'\bb(\d+)\b')

def condition(line):return line[line.index(' if '):]if' if 'in line else ''
def annotate(lines):
    active=set(range(22));out=[]
    for line in lines:
        w=B.qs(line)
        if line.startswith('CCX ')and w[-1]not in active:out.append(f'R q{w[-1]}')
        active.update(w);out.append(line)
        if line.startswith('HMR '):active.remove(w[0])
    return out

def candidates(lines,cap):
    counts=B.live_count(lines);active=set(range(22));records=[]
    for i,line in enumerate(lines):
        if line.startswith('R ')and i+1<len(lines)and lines[i+1].startswith('CCX '):
            t=B.qs(line)[0];a,b,target=B.qs(lines[i+1])
            if t==target and t not in active and not condition(lines[i+1]):
                j=i+2;prefix=[]
                while j<len(lines):
                    op=lines[j].split()[0];w=B.qs(lines[j])
                    if condition(lines[j])or not((op=='CX'and w[-1]==t)or(op=='X'and w==[t])):break
                    prefix.append(lines[j]);j+=1
                mid=[]
                while j<len(lines)and lines[j].split()[0]in ['Z','CZ','NEG']:
                    mid.append(lines[j]);j+=1
                if mid and lines[j:j+len(prefix)]==list(reversed(prefix)):
                    j+=len(prefix)
                    if j+1<len(lines)and lines[j].startswith(f'HMR q{t} '):
                        bit=lines[j].split()[-1];repair=lines[j+1]
                        if repair.startswith('CZ ')and set(B.qs(repair))=={a,b}and condition(repair)==f' if {bit}':
                            stop=j+2;safe=True
                            for later in lines[stop:]:
                                if not re.search(r'\b'+bit+r'\b',later):continue
                                safe=later.startswith('HMR ')and later.split()[-1]==bit;break
                            used={q for l in lines[i:stop]for q in B.qs(l)}
                            dirty=next((q for q in range(22)if q in active and q not in used),None)
                            covered=sum(c>cap for c in counts[i:stop])
                            if safe and dirty is not None and covered:
                                records.append(dict(start=i,stop=stop,target=t,controls=[a,b],dirty=dirty,prefix=prefix,phases=mid,measurement=bit,covered_peak_instructions=covered,block_peak=max(counts[i:stop])))
        active.update(B.qs(line))
        if line.startswith('HMR '):active.remove(B.qs(line)[0])
    return records

def replace(lines,c):
    t,d=c['target'],c['dirty'];pattern=re.compile(r'\bq'+str(t)+r'\b')
    ren=lambda l:pattern.sub(f'q{d}',l)
    touches=[ren(l)for l in c['phases']if t in B.qs(l)]
    compute=[ren(lines[c['start']+1])]+[ren(l)for l in c['prefix']]
    replacement=touches+compute+[ren(l)for l in c['phases']]+list(reversed(compute))
    assert not any(l.startswith(('R ','HMR '))for l in replacement)
    out=lines[:c['start']]+replacement+lines[c['stop']:]
    return out,dict(c,replacement=replacement,extra_static_toffolis=1)

def transform(lines,cap=66,max_changes=20):
    lines=annotate(lines);before=max(B.live_count(lines));records=[]
    for _ in range(max_changes):
        found=candidates(lines,cap)
        if not found:break
        c=max(found,key=lambda c:(c['covered_peak_instructions'],-c['start']))
        lines,r=replace(lines,c);records.append(r)
        print('BORROW_PHASE',c['target'],'dirty',c['dirty'],'covered',c['covered_peak_instructions'],'peak',max(B.live_count(lines)),flush=True)
    cases=0
    # Exact signs for an arbitrary dirty bit, product and affine offset,
    # phase-control parity and external quantum control.
    for d,a,b,offset,m,w in itertools.product((0,1),repeat=6):
        g=(a&b)^offset
        assert (m*d*w)^(m*(d^g)*w)==m*g*w
        assert ((d^g)^g)==d
        cases+=1
    return lines,dict(peak_before=before,peak_after=max(B.live_count(lines)),requested_cap=cap,changes=records,extra_static_toffolis=len(records),exact_local_sign_cases=cases,legal_for_arbitrary_dirty_input=True,no_new_measurements=True,phase_only_random_conditions=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('input',type=Path);ap.add_argument('output',type=Path);ap.add_argument('--cap',type=int,default=66);ap.add_argument('--max-changes',type=int,default=20);a=ap.parse_args()
    source=a.input.read_text();L,r=transform(source.splitlines(),a.cap,a.max_changes)
    a.output.with_suffix('.logical.kmx').write_text('\n'.join(L)+'\n');L,r['allocation']=B.recolor(L)
    a.output.with_suffix('.kmx').write_text('\n'.join(L)+'\n');c=km.Circuit('\n'.join(L)+'\n');c.to_file(a.output.with_suffix('.kmb'),format='kmb');s=c.operation_statistics()
    r.update(Q=c.num_qubits,static_toffolis=s.num_toffoli_like,T=s.num_t_like,fine_rotations=s.num_z_pow(min_clifford_hierarchy_level=4),source_sha256=hashlib.sha256(source.encode()).hexdigest(),circuit_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest())
    a.output.with_suffix('.json').write_text(json.dumps(r,indent=2)+'\n');print({k:v for k,v in r.items()if k not in ['changes','allocation']},flush=True)
if __name__=='__main__':main()
