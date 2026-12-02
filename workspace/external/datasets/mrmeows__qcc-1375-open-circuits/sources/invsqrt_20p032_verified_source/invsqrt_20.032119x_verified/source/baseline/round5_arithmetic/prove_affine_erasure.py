#!/usr/bin/env python3
"""Replay the affine erasure certificate and prove its local Kraus rules."""
from pathlib import Path
import argparse
import hashlib
import itertools
import json
import re
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'radical_phase')]
from address_probe import states_at,N
QRE=re.compile(r'\bq(\d+)\b');BRE=re.compile(r'\bb(\d+)\b')


def local_cases():
    cases=0
    for op in ('X','CX','CCX'):
        nc={'X':0,'CX':1,'CCX':2}[op]
        for controls in itertools.product((0,1),repeat=nc):
            for q,m,enabled in itertools.product((0,1),repeat=3):
                f=enabled*int(all(controls))
                assert (-1)**(m*(q^f))==(-1)**(m*q)*(-1)**(m*f)
                cases+=1
    for a,b,ma,mb,enabled in itertools.product((0,1),repeat=5):
        # Early outcomes (ma,mb) become final (ma^mb,mb) under CX(a,b).
        afinal=a;bfinal=b^(enabled*a)
        finalma=ma^(enabled*mb)
        assert (-1)**(ma*a+mb*b)==(-1)**(finalma*afinal+mb*bfinal)
        cases+=1
        if enabled:afinal,bfinal=b,a;finalma,finalmb=mb,ma
        else:afinal,bfinal=a,b;finalma,finalmb=ma,mb
        assert (-1)**(ma*a+mb*b)==(-1)**(finalma*afinal+finalmb*bfinal)
        cases+=1
    for q,m,enabled in itertools.product((0,1),repeat=3):
        assert (-1)**(m*q)==(-1)**((m^enabled)*q)*(-1)**(enabled*q)
        cases+=1
    return cases


def proof(source,report,expected):
    assert hashlib.sha256(source.encode()).hexdigest()==report['source_sha256']
    lines=source.splitlines();total=0
    for change in report['changes']:
        start,end=change['start'],change['end']
        ends={int(q):p for q,p in change['erasures'].items()}
        bits={int(q):b for q,b in change['measurement_bits'].items()}
        assert set(ends)==set(bits)==set(change['targets'])
        assert set(bits.values()).isdisjoint(map(int,BRE.findall('\n'.join(lines))))
        depth=0
        for i,line in enumerate(lines[:end+1]):
            if i==start or i in ends.values():assert depth==0
            if line.startswith('PUSH_CONDITION'):depth+=1
            elif line=='POP_CONDITION':depth-=1
        events={c['line']:c for c in change['converted']}
        output=lines[:start]+[f'HMR q{q} b{bits[q]}'for q in change['targets']]
        classical={};seen=set();count=0
        def rename(line):return BRE.sub(lambda m:f'b{classical.get(int(m[1]),int(m[1]))}',line)
        for i in range(start,len(lines)):
            original=lines[i];q=list(map(int,QRE.findall(original)));op=original.split()[0]
            active={wire for wire,p in ends.items()if i<=p}
            if op=='HMR':
                old=int(BRE.search(original)[1])
                if q[0]in active:
                    assert ends[q[0]]==i and events[i]['source']==original
                    assert events[i]['replacement']==[]
                    classical[old]=bits[q[0]];seen.add(i);continue
                classical.pop(old,None);output.append(original);continue
            line=rename(original)
            if not active.intersection(q):
                assert i not in events
                output.append(line);continue
            assert events[i]['source']==original
            cond=line.split(' if ',1)[1]if' if 'in line else None
            if op=='Z':
                assert report.get('allow_z') and q[0]in active
                replacement=[f'BIT_INVERT b{bits[q[0]]}']
            elif op=='CX'and q[0]in active:
                assert q[1]in active
                replacement=[f'BIT_INVERT b{bits[q[0]]} if b{bits[q[1]]}']
            elif op=='SWAP':
                assert set(q)<=active
                a,b=[bits[w]for w in q]
                replacement=[f'BIT_INVERT b{a} if b{b}',f'BIT_INVERT b{b} if b{a}',f'BIT_INVERT b{a} if b{b}']
            else:
                assert op in ('X','CX','CCX')and q[-1]in active
                m=bits[q[-1]]
                if op=='X':replacement=[f'PUSH_CONDITION if b{m}','NEG','POP_CONDITION']
                elif op=='CX':
                    assert q[0]not in active
                    replacement=[f'Z q{q[0]} if b{m}']
                else:
                    assert not active.intersection(q[:-1])
                    replacement=[f'CZ q{q[0]} q{q[1]} if b{m}'];count+=1
            if cond:replacement=['PUSH_CONDITION if '+cond]+replacement+['POP_CONDITION']
            assert replacement==events[i]['replacement'],(i,replacement,events[i])
            output+=replacement;seen.add(i)
        assert seen==set(events)
        assert count==change['removed_toffolis']
        total+=count;lines=output
    assert total==report['removed_static_toffolis']
    assert '\n'.join(lines)+'\n'==expected
    initial_lines=source.splitlines()
    assert states_at(initial_lines,len(initial_lines))==states_at(lines,len(lines))
    return dict(status='PASS',local_kraus_sign_cases=local_cases(),rewrites=len(report['changes']),
                removed_static_toffolis=total,exact_full_domain_restoration_inputs=N,
                source_sha256=report['source_sha256'],
                transformed_logical_sha256=hashlib.sha256(expected.encode()).hexdigest(),
                legality='External X/CX/CCX writes become random-outcome phase corrections. Internal CNOT/SWAP gates act only on the classical X-measurement outcome frame. No input-dependent function is measured in the computational basis or used for classical branching.',
                outcome_distribution='The internal frame is an invertible affine permutation of the original independent random X-measurement outcomes.',
                official_default_shot_verification='Separate verifier run required.')


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input',type=Path);ap.add_argument('prefix',type=Path)
    args=ap.parse_args()
    result=proof(args.input.read_text(),json.loads(args.prefix.with_suffix('.json').read_text()),
                 args.prefix.with_suffix('.logical.kmx').read_text())
    args.prefix.with_suffix('.proof.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
