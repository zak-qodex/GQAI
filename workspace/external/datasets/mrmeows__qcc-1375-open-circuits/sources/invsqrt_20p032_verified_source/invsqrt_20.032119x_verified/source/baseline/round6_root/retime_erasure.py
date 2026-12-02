#!/usr/bin/env python3
"""Move a phase repair and random HMR ahead of independent carry creation.

The only accepted relation is r = d XOR (g AND t), proved at the original
measurement on every legal input.  Carry creation changes neither d nor r,
so the existing diagonal phase can commute before it.  Erase r immediately
after that phase, then create g and perform the original HMR corrections.
No gate is added.  Both independent measurement phase coefficients and all
quantum outputs are certified exactly.
"""
from pathlib import Path
import argparse
import gzip
import hashlib
import json
import re
import sys
import time
import numpy as np
import phase_cone as P

ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path[:0] = [str(ROOT / 'radical_norm'), str(ROOT / 'official/kickmix')]
import borrow_allocator as B
import kickmix as km


def identify(lines, h):
    if h < 9 or h + 2 >= len(lines):
        return None
    z = [line.split() for line in lines[h-9:h+3]]
    if [p[0] for p in z] != ['R','CCX','CX','PUSH_CONDITION','NEG',
                            'Z','Z','CZ','POP_CONDITION','HMR','Z','CZ']:
        return None
    if [len(p) for p in z] != [2,4,3,3,1,2,2,3,1,3,4,5]:
        return None
    g = z[0][1]
    d, r = z[5][1], z[6][1]
    if z[1][-1] != g or z[2][-1] != g or z[3][1] != 'if':
        return None
    if set(z[7][1:]) != {d,r} or z[9][1] != r:
        return None
    m, mr = z[3][2], z[9][2]
    if z[10] != ['Z',d,'if',mr] or z[11][-2:] != ['if',mr]:
        return None
    if g not in z[11][1:3]:
        return None
    t = next(q for q in z[11][1:3] if q != g)
    if len({g,d,t,r}) != 4 or m == mr:
        return None
    if r in z[1][1:3] + z[2][1:2]:
        return None
    return dict(g=g,d=d,r=r,t=t,m=m,mr=mr)


def check_and_rewrite(lines, first, entry, v):
    old = lines[first:first+12]
    g,d,r,t = [int(v[k][1:]) for k in ['g','d','r','t']]
    carry = entry.copy()
    for line in old[:3]:
        P.basis_step(carry,line)
    assert carry[r] == entry[r]
    if carry[r] != (carry[d] ^ (carry[g] & carry[t])):
        return None, dict(reason='relation failed')
    # Original outer random predicate has precisely this phase coefficient.
    original_phase = P.MASK ^ carry[d] ^ carry[r] ^ (carry[d] & carry[r])
    substitute_phase = P.MASK ^ carry[d] ^ (carry[g] & carry[t] & (P.MASK ^ carry[d]))
    assert original_phase == substitute_phase
    assert entry[d] == carry[d] and entry[r] == carry[r]
    earlier_phase = P.MASK ^ entry[d] ^ entry[r] ^ (entry[d] & entry[r])
    assert earlier_phase == original_phase
    out = old[3:9] + [old[9]] + old[:3] + old[10:12]
    # HMR contributes its new random symbol times the erased function.  The
    # function is unchanged by carry creation; all repair operands match.
    original_measurement = carry[r] ^ carry[d] ^ (carry[g] & carry[t])
    retimed = entry.copy()
    P.basis_step(retimed,old[9])
    for line in old[:3]:
        P.basis_step(retimed,line)
    new_measurement = entry[r] ^ retimed[d] ^ (retimed[g] & retimed[t])
    assert original_measurement == new_measurement == 0
    P.basis_step(carry,old[9])
    assert carry == retimed
    return out, dict(full_domain_inputs=P.N, relation='r=d XOR (g AND t)',
                     exact_basis_identity=True, exact_outer_phase_identity=True,
                     exact_random_measurement_phase_identity=True,
                     added_conditional_ccz=0, variables=v)


def transform(lines, min_live=0):
    maxq = max(P.qs('\n'.join(lines)))
    x = np.arange(1,P.N+1,dtype=np.uint32)
    state = [0]*(maxq+1)
    for j in range(22):
        state[j] = int.from_bytes(np.packbits(((x>>j)&1).astype(np.uint8),bitorder='little').tobytes(),'little')
    initial = state.copy()
    candidates = {}
    counts = B.live_count(lines)
    depth = 0
    for i,line in enumerate(lines):
        if depth == 0 and line.startswith('R '):
            v = identify(lines,i+9)
            if v is not None and max(counts[i:i+12]) >= min_live:
                candidates[i] = v
        if line.startswith('PUSH_CONDITION'):
            depth += 1
        elif line.startswith('POP_CONDITION'):
            depth -= 1
    assert depth == 0
    replacements = {}
    records = []
    stack = []
    for i,line in enumerate(lines):
        if i in candidates:
            output,proof = check_and_rewrite(lines,i,state,candidates[i])
            records.append(dict(first=i,replaced=output is not None,**proof))
            if output is not None:
                replacements[i] = output
        op = line.split()[0]
        if op == 'PUSH_CONDITION':
            stack.append(state.copy())
        elif op == 'POP_CONDITION':
            assert stack.pop() == state, ('conditional basis not closed',i)
        else:
            if ' if ' in line and op in ['X','CX','CCX','CSWAP','SWAP','R','HMR']:
                raise AssertionError(('conditional basis unsupported',i,line))
            P.basis_step(state,line)
    assert not stack and state == initial
    out=[]
    i=0
    while i<len(lines):
        if i in replacements:
            out.extend(replacements[i])
            i+=12
        else:
            out.append(lines[i])
            i+=1
    return out,dict(changed=len(replacements),records=records)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input',type=Path)
    ap.add_argument('output',type=Path)
    ap.add_argument('--min-live',type=int,default=0)
    a=ap.parse_args()
    raw=a.input.read_bytes()
    source=gzip.decompress(raw).decode() if a.input.suffix=='.gz' else raw.decode()
    started=time.monotonic()
    out,proof=transform(source.splitlines(),a.min_live)
    out,recolor_info=B.recolor(out)
    text='\n'.join(out)+'\n'
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.with_suffix('.kmx').write_text(text)
    c=km.Circuit(text)
    c.to_file(a.output.with_suffix('.kmb'),format='kmb')
    stats=c.operation_statistics()
    report=dict(source_sha256=hashlib.sha256(source.encode()).hexdigest(),
                circuit_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest(),
                Q=c.num_qubits,static_toffolis=stats.num_toffoli_like,
                fine_rotations=stats.num_z_pow(min_clifford_hierarchy_level=4),
                seconds=time.monotonic()-started,
                recolor={k:v for k,v in recolor_info.items() if k!='allocations'},**proof)
    a.output.with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2),flush=True)


if __name__=='__main__':
    main()
