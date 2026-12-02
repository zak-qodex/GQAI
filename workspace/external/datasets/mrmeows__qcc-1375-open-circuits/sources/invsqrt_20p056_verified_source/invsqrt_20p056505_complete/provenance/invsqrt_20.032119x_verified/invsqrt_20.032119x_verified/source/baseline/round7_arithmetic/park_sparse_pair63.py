#!/usr/bin/env python3
"""Erase two redundant sparse carries and reconstruct them jointly in4T.

The measured values are retained only as deferred phase obligations. Their
slots implement the two original AND lifetimes, with original measurements
and corrections. Once both lifetimes end, a four-Toffoli reconstruction
restores both old values, and Z repairs cancel the two new random outcomes.
"""
from pathlib import Path
import argparse,gzip,hashlib,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path[:0]=[str(ROOT/d)for d in ['round6_root','radical_phase','radical_norm','official/kickmix']]
import phase_cone as P
from address_probe import states_at
import borrow_allocator as B
import kickmix as km

FROZEN='e3f62715c81f59478b437aa73f669fb8ff2e6c621fd5e12aa0b79ba34e012f56'
RESTORE=['R q53','CCX q43 q25 q53','CX q52 q53',
         'R q47','X q4','X q53','CCX q4 q53 q47','X q53','X q4',
         'CCX q26 q52 q53','CX q47 q53','CCX q58 q53 q47']


def simulate(entry,lines):
    state=entry[:];symbols={};counts={};phase={};stack=[]
    for line in lines:
        p=line.split();op=p[0];q=B.qs(line)
        if op=='PUSH_CONDITION':stack.append((symbols.get(p[2],p[2]),state[:]));continue
        if op=='POP_CONDITION':assert stack.pop()[1]==state;continue
        label=symbols.get(p[-1],p[-1])if' if 'in line else stack[-1][0]if stack else None
        if op=='HMR':
            assert label is None
            bit=p[2];event=counts.get(bit,0);counts[bit]=event+1
            label=f'{bit}:{event}';symbols[bit]=label
            phase[label]=phase.get(label,0)^state[q[0]]
        elif op in ['NEG','Z','CZ','CCZ']:
            v=P.MASK
            for a in q:v &= state[a]
            phase[label]=phase.get(label,0)^v
        P.basis_step(state,line)
    assert not stack
    return state,{k:v for k,v in phase.items()if v}


def transform(lines):
    source='\n'.join(lines)+'\n';sha=hashlib.sha256(source.encode()).hexdigest();assert sha==FROZEN,sha
    hits=[i for i in range(len(lines)-1)if lines[i:i+2]==['R q63','CCX q47 q44 q63']]
    assert len(hits)==2,hits
    fresh=1+max(map(int,re.findall(r'\bb(\d+)\b',source)))
    replacements={};records=[]
    for k,start in enumerate(hits):
        second=next(i for i in range(start+2,len(lines))if lines[i]=='R q64')
        assert lines[second+1]=='CCX q49 q15 q64'
        h=next(i for i in range(second,len(lines))if lines[i]=='HMR q63 b341')
        assert lines[h+1]=='CZ q47 q44 if b341'
        stop=h+2;old=lines[start:stop]
        assert not any(53 in B.qs(line)for line in old)
        uses47=[i for i in range(start,stop)if 47 in B.qs(lines[i])]
        assert uses47==[start+1,h+1],uses47
        assert not any({4,43,25,52,26,58}&set(B.qs(l))for l in old)
        b0,b1=fresh+2*k,fresh+2*k+1
        new=[f'HMR q53 b{b0}']
        for i in range(start,h+1):
            if i==second:new.append(f'HMR q47 b{b1}')
            new.append(re.sub(r'\bq(63|64)\b',lambda m:'q53'if m[1]=='63'else'q47',lines[i]))
        new+=RESTORE+[f'Z q53 if b{b0}',f'Z q47 if b{b1}',lines[h+1]]
        assert not any(l.startswith('SWAP ')for l in lines[:start])
        entry=states_at(lines,start)
        assert not entry[63]and not entry[64]
        oldstate,oldphase=simulate(entry,old);newstate,newphase=simulate(entry,new)
        assert oldstate==newstate,[(q,(a^b).bit_count())for q,(a,b)in enumerate(zip(oldstate,newstate))if a!=b]
        assert oldphase==newphase=={},list(newphase)
        replacements[start]=(stop,new)
        records.append(dict(start=start,stop=stop,second_carry=second,
            parked_wires=[53,47],reused_original_carry_wires=[63,64],fresh_random_bits=[b0,b1],
            full_domain_inputs=P.N,all_wire_endpoints_equal=True,
            all_independent_measurement_phase_coefficients_zero=True,
            original_measurements_preserved=True,original_first_carry_repair_deferred=True,
            joint_restore_toffolis=4))
    out=[];i=0
    while i<len(lines):
        if i in replacements:i,new=replacements[i];out+=new
        else:out.append(lines[i]);i+=1
    oldc=km.Circuit(source);newc=km.Circuit('\n'.join(out)+'\n')
    oldstats=oldc.operation_statistics();newstats=newc.operation_statistics()
    assert newstats.num_toffoli_like==oldstats.num_toffoli_like+8
    count=B.live_count(out);segments=[];a=None
    for i,c in enumerate(count+[0]):
        if c>63 and a is None:a=i
        if c<=63 and a is not None:segments.append([a,i,max(count[a:i])]);a=None
    return out,dict(status='EXACT_FULL_DOMAIN_PASS',source_sha256=sha,
        output_sha256=hashlib.sha256(('\n'.join(out)+'\n').encode()).hexdigest(),records=records,
        added_unconditional_toffolis=8,added_conditional_toffolis=0,
        old_static_toffolis=oldstats.num_toffoli_like,new_static_toffolis=newstats.num_toffoli_like,
        peak_intervals_above63=segments)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input',type=Path);ap.add_argument('output',type=Path)
    a=ap.parse_args();raw=a.input.read_bytes();source=gzip.decompress(raw).decode()if a.input.suffix=='.gz'else raw.decode()
    out,proof=transform(source.splitlines());text='\n'.join(out)+'\n'
    a.output.with_suffix('.raw.kmx.gz').write_bytes(gzip.compress(text.encode(),mtime=0))
    a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n')
    print(json.dumps(proof,indent=2),flush=True)


if __name__=='__main__':main()
