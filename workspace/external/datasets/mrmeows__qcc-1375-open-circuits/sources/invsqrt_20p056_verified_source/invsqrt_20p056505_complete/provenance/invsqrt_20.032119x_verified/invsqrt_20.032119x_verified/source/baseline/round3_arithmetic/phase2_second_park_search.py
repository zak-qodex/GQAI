#!/usr/bin/env python3
"""Find cheap exact stationary-wire decoders across the second phase pass.

The sampled quotient search enumerates sparse nested products modulo every
available affine function. A positive candidate is certified on all legal x.
No sampled fit is emitted as a usable decoder. Inputs and output files are
explicit; existing generators and certificates are never modified.
"""
from pathlib import Path
import argparse
import hashlib
import itertools
import json
import re
import sys
import time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT/'radical_phase'), str(ROOT/'radical_norm')]
from address_probe import states_at, N
import borrow_allocator as B


def run(path, output, quartic=False, include_existing=False):
    lines = path.read_text().splitlines()
    start = lines.index('CCX q64 q58 q69')
    stop = lines.index('CZ q64 q58 if b0', start) + 1
    before, after = states_at(lines,start), states_at(lines,stop)
    touched = {q for line in lines[start:stop] for q in B.qs(line)}
    eligible = [q for q in range(len(before)) if before[q] and before[q] == after[q]
                and (include_existing or q != 68)]
    targets = [q for q in eligible if q not in touched and q != 68]
    const = len(before)
    full = (1 << N) - 1
    sample = np.unique(np.r_[np.arange(1,1025),
        np.random.default_rng(2026102603).integers(1,N+1,size=4096)]) - 1
    ix, bit = sample//8, sample%8
    mask = (1 << len(sample)) - 1
    signatures = {}
    for q in eligible:
        buf = np.frombuffer(before[q].to_bytes((N+7)//8,'little'), dtype=np.uint8)
        signatures[q] = int.from_bytes(np.packbits((buf[ix]>>bit)&1,
                                      bitorder='little').tobytes(),'little')
    signatures[const] = mask
    full_values = before + [full]
    targetmask = sum(1 << q for q in targets)
    basis = {}
    results = []
    candidates = 0

    def reduce(value):
        combo = 0
        while value:
            pivot = value.bit_length()-1
            record = basis.get(pivot)
            if record is None:
                # Uneliminated pivots are not necessarily above all remaining
                # basis pivots, so reduce each existing pivot in order.
                for k in sorted(basis, reverse=True):
                    if value >> k & 1:
                        v,c = basis[k]; value ^= v; combo ^= c
                break
            v,c = record; value ^= v; combo ^= c
        return value,combo

    def certify(combo, factors, degree_cost):
        nonlocal candidates
        support = {q for product in factors for q,negative in product}
        removable = combo & targetmask
        for q in support: removable &= ~(1 << q)
        if not removable: return
        candidates += 1
        value = 0
        for q in range(len(full_values)):
            if combo >> q & 1: value ^= full_values[q]
        for product in factors:
            v = full
            for q,negative in product: v &= before[q] ^ (full if negative else 0)
            value ^= v
        if value: return
        while removable:
            low = removable & -removable; target = low.bit_length()-1; removable ^= low
            linear = [-1 if q==const else q for q in range(len(full_values))
                      if q != target and combo >> q & 1]
            record = dict(target=target,linear=linear,products=factors,
                          forward_toffolis=degree_cost,verified_inputs=N,
                          exact=True,start=start,stop=stop)
            if record not in results:
                results.append(record)
                print('FOUND',json.dumps(record),flush=True)

    for q in [const]+eligible:
        value,combo = reduce(signatures[q]); combo ^= 1 << q
        if value: basis[value.bit_length()-1] = (value,combo)
        else: certify(combo,[],0)
    print('STATE',dict(start=start,stop=stop,eligible=eligible,targets=targets,
                      affine_rank=len(basis),sample_inputs=len(sample)),flush=True)
    pairs = {}
    pair_by_residual = {}
    for a,b in itertools.combinations(eligible,2):
        residual,combo = reduce(signatures[a] & signatures[b])
        pairs[a,b] = residual,combo
        item = (a,b,combo)
        if not residual: certify(combo,[[(a,False),(b,False)]],1)
        for c,d,previous in pair_by_residual.get(residual,[]):
            certify(combo ^ previous,[[(a,False),(b,False)],[(c,False),(d,False)]],2)
        pair_by_residual.setdefault(residual,[]).append(item)
    print('PAIRS',len(pairs),'candidates',candidates,'exact',len(results),flush=True)
    triples = {}
    began = time.time()
    for n,qs in enumerate(itertools.combinations(eligible,3),1):
        a,b,c = qs
        residual,combo = reduce(signatures[a]&signatures[b]&signatures[c])
        if quartic: triples[qs] = residual,combo
        for signs in range(8):
            rr,cc = residual,combo
            for j,q in enumerate(qs):
                if signs >> j & 1:
                    others = tuple(p for p in qs if p!=q)
                    r,v = pairs[others]; rr ^= r; cc ^= v
            for j,q in enumerate(qs):
                if all(signs >> k & 1 for k in range(3) if k!=j): cc ^= 1 << q
            if signs == 7: cc ^= 1 << const
            product = [(q,bool(signs>>j&1)) for j,q in enumerate(qs)]
            if not rr: certify(cc,[product],2)
            for u,v,pc in pair_by_residual.get(rr,[]):
                certify(cc^pc,[product,[(u,False),(v,False)]],3)
        if n % 10000 == 0:
            print('TRIPLES',n,'seconds',round(time.time()-began,2),
                  'candidates',candidates,'exact',len(results),flush=True)
    print('TRIPLES_DONE',n,'seconds',round(time.time()-began,2),flush=True)
    quad_count = 0
    if quartic:
        began = time.time()
        for qs in itertools.combinations(eligible,4):
            quad_count += 1
            value = mask
            for q in qs: value &= signatures[q]
            residual,combo = reduce(value)
            for signs in range(16):
                rr,cc = residual,combo
                flipped = [j for j in range(4) if signs>>j&1]
                for j in flipped:
                    r,v=triples[tuple(q for k,q in enumerate(qs) if k!=j)]
                    rr ^= r; cc ^= v
                for j,k in itertools.combinations(flipped,2):
                    r,v=pairs[tuple(q for ix,q in enumerate(qs) if ix not in (j,k))]
                    rr ^= r; cc ^= v
                for omit in itertools.combinations(flipped,3):
                    keep=next(q for j,q in enumerate(qs) if j not in omit);cc ^= 1 << keep
                if signs==15:cc ^= 1 << const
                if not rr:
                    certify(cc,[[(q,bool(signs>>j&1))for j,q in enumerate(qs)]],3)
            if quad_count % 50000 == 0:
                print('QUADS',quad_count,'seconds',round(time.time()-began,2),
                      'candidates',candidates,'exact',len(results),flush=True)
    report=dict(source=str(path),source_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        start=start,stop=stop,eligible=eligible,targets=targets,affine_rank=len(basis),
        sample_inputs=len(sample),pair_count=len(pairs),triple_count=n,quad_count=quad_count,
        candidates_checked_on_full_domain=candidates,relations=results,
        search_scope='All affine functions; one/two 2-bit products; all complemented '
          '3-bit products optionally XOR one 2-bit product; '
          +('all complemented 4-bit products.' if quartic else 'quartics not searched.'),
        limitation='This sparse nested-product search does not exhaust arbitrary '
                   'nested products of affine parities.')
    output.write_text(json.dumps(report,indent=2)+'\n')
    print('DONE',dict(relations=len(results),report=str(output)),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path);parser.add_argument('output',type=Path)
    parser.add_argument('--quartic',action='store_true')
    parser.add_argument('--include-existing',action='store_true')
    args=parser.parse_args()
    run(args.input,args.output,args.quartic,args.include_existing)
