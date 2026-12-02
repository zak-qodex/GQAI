#!/usr/bin/env python3
"""Park an exactly redundant carry while the sparse-tail AND needs its slot.

At both accepted boundaries q40 = 1+q4+q56+q4*q56+q58*q52 over GF(2).
The four parents and q40 are unused by the tail. A random HMR with only
NEG/Z/CZ repair retires q40; its slot runs the original q64 lifetime, including
the original measurement and correction. Two Toffolis restore q40 afterward.
"""
from pathlib import Path
import argparse, gzip, hashlib, json, re, sys

ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path[:0]=[str(ROOT/d)for d in ['round6_root','radical_phase','radical_norm','official/kickmix']]
import phase_cone as P
from address_probe import states_at
import borrow_allocator as B
import kickmix as km

FROZEN='bbf283ec8be5892e957e5935a3d0c9edf4d520c38b286d0c9291f128815d7e69'
PARENTS={4,56,58,52}


def value(state):
    return P.MASK ^ state[4] ^ state[56] ^ (state[4]&state[56]) ^ (state[58]&state[52])


def simulate(entry, lines, fresh):
    state=entry[:];phase={};symbols={};stack=[]
    for line in lines:
        p=line.split();op=p[0];q=B.qs(line)
        if op=='PUSH_CONDITION':stack.append((symbols[p[2]],state[:]));continue
        if op=='POP_CONDITION':assert stack.pop()[1]==state;continue
        label=symbols[p[-1]]if' if 'in line else stack[-1][0]if stack else None
        if op=='HMR':
            assert label is None
            label='fresh'if p[2]==fresh else 'original'
            symbols[p[2]]=label;phase[label]=phase.get(label,0)^state[q[0]]
        elif op in ['NEG','Z','CZ']:
            v=P.MASK
            for a in q:v &= state[a]
            phase[label]=phase.get(label,0)^v
        P.basis_step(state,line)
    assert not stack
    return state,{k:v for k,v in phase.items()if v}


def transform(lines, require_frozen=True):
    source='\n'.join(lines)+'\n';sha=hashlib.sha256(source.encode()).hexdigest()
    if require_frozen:assert sha==FROZEN,sha
    hits=[i for i in range(len(lines)-1)if lines[i:i+2]==['R q64','CCX q48 q16 q64']]
    assert len(hits)==2,hits
    nextbit=1+max(map(int,re.findall(r'\bb(\d+)\b',source)))
    replacements={};records=[]
    for n,start in enumerate(hits):
        h=next(i for i in range(start+2,len(lines))if lines[i]=='HMR q64 b341')
        assert lines[h+1]=='CZ q48 q16 if b341'
        stop=h+2;old=lines[start:stop]
        assert not ({40}|PARENTS)&set(B.qs('\n'.join(old)))
        assert not any(l.startswith('SWAP ')for l in lines[:start]),'Legacy collector requires expanded SWAP'
        entry=states_at(lines,start)
        assert not entry[64] and entry[40]==value(entry)
        bit=f'b{nextbit+n}'
        erase=['HMR q40 '+bit,'PUSH_CONDITION if '+bit,'NEG','Z q4','Z q56','CZ q4 q56','CZ q58 q52','POP_CONDITION']
        reused=[re.sub(r'\bq64\b','q40',l)for l in old]
        restore=['R q40','X q40','CX q4 q40','CX q56 q40','CCX q4 q56 q40','CCX q58 q52 q40']
        new=erase+reused+restore
        oldstate,oldphase=simulate(entry,old,bit)
        newstate,newphase=simulate(entry,new,bit)
        assert oldstate==newstate and oldphase==newphase=={}
        replacements[start]=(stop,new)
        records.append(dict(start=start,stop=stop,parked_wire=40,reused_lifetime_wire=64,
            parents=sorted(PARENTS),fresh_random_bit=nextbit+n,
            full_domain_inputs=P.N,exact_reconstruction_identity=True,
            exact_all_wire_endpoint=True,all_independent_measurement_phase_coefficients_zero=True,
            original_measurement_and_repair_preserved=True,added_unconditional_toffolis=2))
    out=[];i=0
    while i<len(lines):
        if i in replacements:i,new=replacements[i];out+=new
        else:out.append(lines[i]);i+=1
    original=km.Circuit(source).operation_statistics();new=km.Circuit('\n'.join(out)+'\n').operation_statistics()
    assert new.num_toffoli_like==original.num_toffoli_like+4
    return out,dict(status='EXACT_FULL_DOMAIN_PASS',records=records,
        source_sha256=sha,output_sha256=hashlib.sha256(('\n'.join(out)+'\n').encode()).hexdigest(),
        added_unconditional_toffolis=4,old_static_toffolis=original.num_toffoli_like,
        new_static_toffolis=new.num_toffoli_like,old_peak=max(B.live_count(lines)),new_peak=max(B.live_count(out)))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input',type=Path);ap.add_argument('output',type=Path)
    a=ap.parse_args();raw=a.input.read_bytes()
    source=gzip.decompress(raw).decode()if a.input.suffix=='.gz'else raw.decode()
    out,proof=transform(source.splitlines());text='\n'.join(out)+'\n'
    a.output.with_suffix('.raw.kmx.gz').write_bytes(gzip.compress(text.encode(),mtime=0))
    a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n')
    print(json.dumps(proof,indent=2),flush=True)


if __name__=='__main__':main()
