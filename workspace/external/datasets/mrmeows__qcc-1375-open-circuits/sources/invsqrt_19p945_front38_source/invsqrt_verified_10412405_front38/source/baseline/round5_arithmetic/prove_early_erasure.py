#!/usr/bin/env python3
"""Independently replay and certify the single-target erasure rewrite."""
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

QRE=re.compile(r'\bq(\d+)\b')
BRE=re.compile(r'\bb(\d+)\b')


def proof(source,certificate,expected):
    assert hashlib.sha256(source.encode()).hexdigest()==certificate['source_sha256']
    lines=source.splitlines()
    cases=0
    # Unnormalized X-measurement Kraus amplitudes are exactly +/-1.
    # Include both execution values of any pre-existing classical condition.
    for op in ('X','CX','CCX'):
        nc={'X':0,'CX':1,'CCX':2}[op]
        for controls in itertools.product((0,1),repeat=nc):
            f=int(all(controls))
            for q,m,enabled in itertools.product((0,1),repeat=3):
                lhs=(-1)**(m*(q^(enabled*f)))
                rhs=(-1)**(m*q)*(-1)**(enabled*m*f)
                assert lhs==rhs
                cases+=1
    total=0
    for change in certificate['changes']:
        start,end,target,old,new=(change[k]for k in ('start','end','target','old_bit','new_bit'))
        assert lines[end]==f'HMR q{target} b{old}'
        assert new not in map(int,BRE.findall('\n'.join(lines)))
        depth=0
        for i,line in enumerate(lines[:end+1]):
            if i in (start,end):assert depth==0
            if line.startswith('PUSH_CONDITION'):depth+=1
            elif line=='POP_CONDITION':depth-=1
        converted={c['source_index']:c for c in change['converted']}
        assert set(converted)==set(change['writes'])
        count=0;body=[]
        for i in range(start,end):
            line=lines[i];qs=list(map(int,QRE.findall(line)))
            if target not in qs:
                assert i not in converted
                body.append(line);continue
            op=line.split()[0]
            assert op in ('X','CX','CCX') and qs[-1]==target
            assert i in converted and converted[i]['source']==line
            phase={'X':'NEG','CX':f'Z q{qs[0]}','CCX':f'CZ q{qs[0]} q{qs[1]}'if len(qs)>1 else ''}[op]
            cond=line.split(' if ',1)[1]if' if 'in line else None
            if op=='X':
                replacement=[f'PUSH_CONDITION if b{new}']
                replacement+=['PUSH_CONDITION if '+cond,'NEG','POP_CONDITION']if cond else['NEG']
                replacement+=['POP_CONDITION']
            elif cond:
                replacement=[f'PUSH_CONDITION if b{new}',phase+' if '+cond,'POP_CONDITION']
            else:replacement=[phase+f' if b{new}']
            assert replacement==converted[i]['replacement']
            body+=replacement
            count+=op=='CCX'
        assert count==change['removed_toffolis']
        stop=next((i for i in range(end+1,len(lines))if lines[i].startswith('HMR ')and
                   int(BRE.search(lines[i])[1])==old),len(lines))
        assert stop==change['rename_until']
        pat=re.compile(r'\bb'+str(old)+r'\b')
        tail=[pat.sub(f'b{new}',line)for line in lines[end+1:stop]]
        lines=lines[:start]+[f'HMR q{target} b{new}']+body+tail+lines[stop:]
        total+=count
    assert '\n'.join(lines)+'\n'==expected
    assert total==certificate['removed_static_toffolis']
    before=states_at(source.splitlines(),len(source.splitlines()))
    after=states_at(lines,len(lines))
    assert before==after
    return dict(status='PASS',local_kraus_sign_cases=cases,rewrites=len(certificate['changes']),
                removed_static_toffolis=total,exact_full_domain_restoration_inputs=N,
                source_sha256=hashlib.sha256(source.encode()).hexdigest(),
                transformed_logical_sha256=hashlib.sha256(expected.encode()).hexdigest(),
                legality='Each existing X-basis measurement is commuted only through gates commuting with its X observable. Its outcome distribution is unchanged. Added corrections are phase-only and conditioned solely on random measurement outcomes.',
                mathematical_scope='Exact branchwise Kraus identity; no numerical approximation or new angle.',
                official_default_shot_verification='Separate verifier run required.')


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input',type=Path);ap.add_argument('prefix',type=Path)
    a=ap.parse_args()
    result=proof(a.input.read_text(),json.loads(a.prefix.with_suffix('.json').read_text()),
                 a.prefix.with_suffix('.logical.kmx').read_text())
    a.prefix.with_suffix('.proof.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
