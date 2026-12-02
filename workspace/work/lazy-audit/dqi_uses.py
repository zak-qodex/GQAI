"""Streaming dataflow over a large kmx: for every unconditional Toffoli-like gate, follow its output
wire(s) until the wire is next reset (HMR/R) or overwritten, and classify every read as
unconditional or classically conditioned. Outputs consumed ONLY under conditions are lazy candidates.
Also reports, per HMR bit, how many reads and whether the conditioned reads use Toffoli outputs.

    run.sh work/lazy-audit/dqi_uses.py IN.kmx OUT.json
"""
import json
import sys
from collections import Counter

TOF = {'CCX', 'CCZ', 'CSWAP'}


def main():
    src, outp = sys.argv[1], sys.argv[2]
    # live[t] = [line, ureads, creads, condbits(set), op]
    live = {}
    depth = 0
    done = []
    stats = Counter()
    for n, line in enumerate(open(src), 1):
        p = line.split()
        if not p:
            continue
        op = p[0]
        if op == 'PUSH_CONDITION':
            depth += 1
            continue
        if op == 'POP_CONDITION':
            depth -= 1
            continue
        if op in ('APPEND_TO_REGISTER', 'REGISTER', 'INFO_TAG') or op.startswith('BIT_'):
            continue
        cond = depth > 0 or 'if' in p
        cb = p[p.index('if') + 1] if 'if' in p else ('push' if depth else None)
        qs = [int(t[1:]) for t in p[1:] if t[0] == 'q']
        if op in ('HMR', 'R'):
            t = qs[0]
            if t in live and not cond:
                done.append(live.pop(t) + ['reset'])
            elif t in live:
                live[t][2] += 1  # conditional reset: treat as conditional use
            continue
        # reads / writes
        if op == 'CCX':
            rd, wr = qs[:2], [qs[2]]
        elif op == 'CX':
            rd, wr = qs[:1], [qs[1]]
        elif op == 'CSWAP':
            rd, wr = qs, qs[1:]
        elif op in ('CZ', 'Z', 'CCZ'):
            rd, wr = qs, []
        elif op == 'X':
            rd, wr = [], qs
        elif op == 'SWAP':
            rd, wr = qs, qs
        elif op == 'NEG':
            rd, wr = [], []
        else:
            stats['other_' + op] += 1
            rd, wr = qs, qs
        for t in rd:
            e = live.get(t)
            if e is None:
                continue
            if cond:
                e[2] += 1
                e[3].add(cb)
            else:
                e[1] += 1
        for t in wr:
            e = live.get(t)
            if e is None:
                continue
            if op == 'X' and not cond:
                continue  # X just complements; keep tracking
            if cond:
                e[2] += 1; e[3].add(cb)
                continue
            done.append(live.pop(t) + ['overwritten'])
        if op in TOF and not cond and op != 'CCZ':
            outs = [qs[2]] if op == 'CCX' else qs[1:]
            for t in outs:
                if t in live:
                    done.append(live.pop(t) + ['retarget'])
                live[t] = [n, 0, 0, set(), op]
        if n % 5_000_000 == 0:
            print('line', n, 'live', len(live), 'done', len(done), flush=True)
    for t, e in live.items():
        done.append(e + ['eof'])
    cands = [d for d in done if d[1] == 0 and d[2] > 0]
    nouse = [d for d in done if d[1] == 0 and d[2] == 0]
    print('tracked', len(done), 'only-conditional reads', len(cands), 'no reads', len(nouse))
    ends = Counter(d[5] for d in cands)
    print('candidate end kinds', ends)
    bits = Counter(len(d[3]) for d in cands)
    print('candidate number of distinct condition sources', sorted(bits.items())[:20])
    json.dump(dict(cands=[[d[0], d[2], sorted(d[3])[:10], d[4], d[5]] for d in cands],
                   nouse=[[d[0], d[4], d[5]] for d in nouse][:2000]), open(outp, 'w'))
    for d in cands[:40]:
        print('  ', d[0], d[4], 'creads', d[2], sorted(d[3])[:6], d[5])
    print(stats)


if __name__ == '__main__':
    main()
