"""Remove every op guarded by the outcome of an HMR of an always-|0> qubit (outcome kicks no phase,
so the guarded fixup must be the identity on every reachable state). Guarded = inline 'if b' or
inside PUSH_CONDITION if b (the PUSH/POP pair is removed too), within that bit's lifetime.

    run.sh work/lazy-audit/dropzero.py IN.kmx OUT.kmx LINE1,LINE2,...   (1-based HMR lines)
"""
import sys

sys.path.insert(0, 'work/lazy-audit')
from inv_skel import parse  # noqa


def main():
    src, out, hl = sys.argv[1], sys.argv[2], [int(x) - 1 for x in sys.argv[3].split(',')]
    lines = open(src).read().splitlines()
    ins = parse(lines)
    drop = set()
    for h in hl:
        assert ins[h][0] == 'HMR', lines[h]
        bit = ins[h][2][0]
        depth_drop = []  # stack of booleans: is this PUSH dropped
        stack = []
        for j in range(h + 1, len(ins)):
            o, q, b, c = ins[j]
            if o in ('HMR', 'BIT_STORE0', 'BIT_STORE1', 'BIT_INVERT') and b and b[-1] == bit:
                assert not stack, 'bit rewritten inside a block'
                break
            assert not (o == 'BIT_INVERT' and c == bit), 'derived bit'
            if o == 'PUSH_CONDITION':
                d = bool(c == bit or (stack and stack[-1]))
                stack.append(d)
                if d:
                    drop.add(j)
                continue
            if o == 'POP_CONDITION':
                if stack:
                    if stack.pop():
                        drop.add(j)
                continue
            if c == bit or (bool(stack) and stack[-1]):
                drop.add(j)
    print('dropping', len(drop), 'lines; ops:', sorted({lines[j].split()[0] for j in drop}))
    open(out, 'w').write('\n'.join(l for k, l in enumerate(lines) if k not in drop) + '\n')


if __name__ == '__main__':
    main()
