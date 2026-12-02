"""Find 'skip when bit b = v' intervals: code between the measurement of b and its last read that
acts as the identity (basis state AND phase, on every sampled x and measurement branch) in the
world where b = v. Such an interval can be wrapped in PUSH_CONDITION on b (or on a negated copy),
so its Toffolis run only on shots where b != v.

    run.sh work/lazy-audit/lazyscan.py IN.kmx OUT.json [--nx 65536] [--branches 3] [--maxspan 20000]

Model: every wire is a bitset over a random sample of legal x (plus x = 1 and max) and B
measurement branches (branch 0: all other outcomes 0; others random). Phase = XOR bitset of every
Z, CZ, CCZ, NEG and HMR kick (outcome AND erased value). Any executed Z_POW that is not a
multiple of 1 half turn is tracked as an opaque event (intervals containing one are rejected).
An interval [i, j) qualifies if the state hash and cumulative phase hash at i and j agree, the
condition stack is the same at i and j and never shallower in between, it executes at least
one Toffoli-like gate, and no classical bit written inside it is read after j before being
rewritten (checked statically on the original stream).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys

import numpy as np

sys.path.insert(0, 'work/lazy-audit')
from inv_skel import parse  # noqa: E402
from inv_bitspan import contexts, lifetimes  # noqa: E402

TOF = ('CCX', 'CCZ', 'CSWAP')
NMAX = 3133452


def hsh(a, k=0):
    return int.from_bytes(hashlib.blake2b(a.tobytes(), digest_size=8, salt=k.to_bytes(16, 'little')).digest(), 'little')


class W:
    """World: wires, bits, phase over (B, nw) uint64 bitsets."""

    def __init__(self, nq, xs, B, seed):
        self.B = B
        nw = (len(xs) + 63) // 64
        self.nw = nw
        pad = nw * 64 - len(xs)
        self.M = np.full((B, nw), ~np.uint64(0), np.uint64)
        if pad:
            self.M[:, -1] = np.uint64((1 << (64 - pad)) - 1)
        self.q = [np.zeros((B, nw), np.uint64) for _ in range(nq)]
        for j in range(22):
            bits = ((xs >> np.uint64(j)) & np.uint64(1)).astype(np.uint8)
            v = np.packbits(np.concatenate([bits, np.zeros(pad, np.uint8)]), bitorder='little').view(np.uint64)
            self.q[j] = np.broadcast_to(v, (B, nw)).copy()
        self.bits = {}
        self.stack = [None]
        self.phase = np.zeros((B, nw), np.uint64)
        self.rng = np.random.default_rng(seed)
        self.zpow_events = 0
        self.force = {}  # bit -> forced value array for its next HMR write
        self.hq = [hsh(x, k) for k, x in enumerate(self.q)]
        self.H = 0
        for h in self.hq:
            self.H ^= h

    def copy(self):
        n = W.__new__(W)
        n.B, n.nw, n.M = self.B, self.nw, self.M
        n.q = [x.copy() for x in self.q]
        n.bits = {k: v.copy() for k, v in self.bits.items()}
        n.stack = [None if s is None else s.copy() for s in self.stack]
        n.phase = self.phase.copy()
        n.rng = np.random.default_rng(self.rng.integers(2**62))
        n.zpow_events = self.zpow_events
        n.force = dict(self.force)
        n.hq = list(self.hq)
        n.H = self.H
        return n

    def bit(self, k):
        v = self.bits.get(k)
        return np.zeros((self.B, self.nw), np.uint64) if v is None else v

    def mask(self, cond):
        m = self.stack[-1]
        if cond is not None:
            c = self.bit(cond)
            m = c if m is None else (m & c)
        return m

    def upd(self, k):
        h = hsh(self.q[k], k)
        self.H ^= self.hq[k] ^ h
        self.hq[k] = h

    def state_hash(self):
        return self.H

    def step(self, it, line):
        op, q, b, cond = it
        Q = self.q
        if op in ('', 'APPEND_TO_REGISTER', 'REGISTER'):
            return
        if op == 'PUSH_CONDITION':
            self.stack.append(self.mask(cond)); return
        if op == 'POP_CONDITION':
            self.stack.pop(); return
        m = self.mask(cond)
        mm = self.M if m is None else m
        if not mm.any():
            return
        if op == 'X':
            Q[q[0]] ^= mm; self.upd(q[0])
        elif op == 'CX':
            Q[q[1]] ^= Q[q[0]] & mm; self.upd(q[1])
        elif op == 'CCX':
            Q[q[2]] ^= Q[q[0]] & Q[q[1]] & mm; self.upd(q[2])
        elif op == 'SWAP':
            v = (Q[q[0]] ^ Q[q[1]]) & mm
            Q[q[0]] ^= v; Q[q[1]] ^= v; self.upd(q[0]); self.upd(q[1])
        elif op == 'CSWAP':
            v = Q[q[0]] & (Q[q[1]] ^ Q[q[2]]) & mm
            Q[q[1]] ^= v; Q[q[2]] ^= v; self.upd(q[1]); self.upd(q[2])
        elif op == 'Z':
            self.phase ^= Q[q[0]] & mm
        elif op == 'CZ':
            self.phase ^= Q[q[0]] & Q[q[1]] & mm
        elif op == 'CCZ':
            self.phase ^= Q[q[0]] & Q[q[1]] & Q[q[2]] & mm
        elif op == 'NEG':
            self.phase ^= mm
        elif op == 'Z_POW':
            ang = float(line.split()[2])
            if abs(ang - round(ang)) > 1e-12:
                self.zpow_events += 1
            elif int(round(ang)) % 2:
                self.phase ^= Q[q[0]] & mm
        elif op == 'R':
            Q[q[0]] &= ~mm; self.upd(q[0])
        elif op == 'HMR':
            bb = b[0]
            if bb in self.force:
                r = self.force.pop(bb).copy()
            else:
                r = self.rng.integers(0, 2**63, size=(self.B, self.nw), dtype=np.uint64) * np.uint64(2) + \
                    self.rng.integers(0, 2, size=(self.B, self.nw), dtype=np.uint64)
                r[0] = 0
            r &= mm
            self.phase ^= r & Q[q[0]]
            Q[q[0]] &= ~mm; self.upd(q[0])
            self.bits[bb] = (self.bit(bb) & ~mm) | r
        elif op == 'BIT_STORE0':
            self.bits[b[0]] = self.bit(b[0]) & ~mm
        elif op == 'BIT_STORE1':
            self.bits[b[0]] = self.bit(b[0]) | mm
        elif op == 'BIT_INVERT':
            self.bits[b[0]] = self.bit(b[0]) ^ mm
        else:
            raise ValueError(op)


def bit_read_after(ins):
    """For static side-effect check: for each line j and bit k, is k read at some line > j before an
    unconditional rewrite? Returns a function."""
    n = len(ins)
    reads = {}
    writes_unc = {}
    for i, (o, q, b, c) in enumerate(ins):
        rd = []
        if c is not None:
            rd.append(c)
        if o == 'BIT_INVERT':
            rd.append(b[-1])
        for k in rd:
            reads.setdefault(k, []).append(i)
        if o in ('HMR', 'BIT_STORE0', 'BIT_STORE1') and c is None:
            writes_unc.setdefault(b[-1], []).append(i)
    import bisect

    def read_after(k, j, ctx):
        r = reads.get(k, [])
        p = bisect.bisect_left(r, j)
        if p == len(r):
            return False
        nxt = r[p]
        w = [x for x in writes_unc.get(k, []) if x >= j and not ctx[x]]
        return not (w and w[0] <= nxt and ins[w[0]][0] != 'BIT_INVERT')
    return read_after


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('src')
    ap.add_argument('out')
    ap.add_argument('--nx', type=int, default=65536)
    ap.add_argument('--branches', type=int, default=3)
    ap.add_argument('--maxspan', type=int, default=20000)
    ap.add_argument('--bits', default='')
    args = ap.parse_args()
    lines = open(args.src).read().splitlines()
    ins = parse(lines)
    ctx = contexts(ins)
    nq = 1 + max(max(i[1]) for i in ins if i[1])
    rng = np.random.default_rng(12345)
    xs = np.unique(np.concatenate([[1, 2, 3, NMAX], rng.integers(1, NMAX + 1, args.nx - 4)])).astype(np.uint64)
    lt = lifetimes(ins, ctx)
    want = {}
    only = {int(x) for x in args.bits.split(',') if x}
    for bit, m, last, r in lt:
        if last is None or last - m > args.maxspan:
            continue
        if only and bit not in only:
            continue
        tof = sum(1 for k in range(m, last + 1) if ins[k][0] in TOF and bit not in ctx[k])
        if tof:
            want[m] = (bit, last, tof)
    print('bit lifetimes to scan', len(want), flush=True)
    read_after = bit_read_after(ins)
    base = W(nq, xs, args.branches, 7)
    found = []
    for i, it in enumerate(ins):
        if i in want:
            bit, last, tof = want[i]
            for val in (0, 1):
                w = base.copy()
                w.force[bit] = np.zeros_like(w.M) if val == 0 else w.M.copy()
                res = scan_region(w, ins, lines, ctx, i, last, bit, read_after)
                for r in res:
                    r.update(bit=bit, world=val, hmr_line=i + 1)
                    found.append(r)
                    print(json.dumps(r), flush=True)
        base.step(it, lines[i])
    json.dump(found, open(args.out, 'w'), indent=1)
    print('intervals', len(found), 'toffolis', sum(r['tof'] for r in found))


def scan_region(w, ins, lines, ctx, m, last, bit, read_after):
    """Simulate lines m..last in world w; return maximal qualifying intervals (greedy, disjoint)."""
    keys = []  # (line index before executing, key)
    depth_seq = []
    tof_exec = []
    for k in range(m, last + 1):
        if k > m:
            keys.append((k, (w.state_hash(), hsh(w.phase), len(w.stack), w.zpow_events)))
        st = w.stack[-1]
        o = ins[k][0]
        executed = False
        if o in TOF:
            mm = w.mask(ins[k][3])
            executed = (w.M if mm is None else mm).any()
        tof_exec.append(executed)
        depth_seq.append(len(w.stack))
        w.step(ins[k], lines[k])
    # depth bookkeeping: an interval [i, j) must keep depth >= depth at i and have same stack contents
    # (approximation: same depth and min depth in between >= that depth; stack content equality is
    # implied by same line context ctx).
    first = {}
    pos = {k: idx for idx, (k, _) in enumerate(keys)}
    best = []
    by_key = {}
    for k, key in keys:
        by_key.setdefault(key, []).append(k)
    cand = []
    for key, ks in by_key.items():
        if len(ks) < 2:
            continue
        i0, j0 = ks[0], ks[-1]
        cand.append((i0, j0))
        # also consecutive pairs (finer intervals)
        for a, b in zip(ks, ks[1:]):
            cand.append((a, b))
    out = []
    for a, b in cand:
        # depth check on the static stream: ins[a..b) balanced and never below start
        d = 0
        ok = True
        for k in range(a, b):
            o = ins[k][0]
            if o == 'PUSH_CONDITION':
                d += 1
            elif o == 'POP_CONDITION':
                d -= 1
                if d < 0:
                    ok = False; break
        if not ok or d != 0:
            continue
        nt = sum(1 for k in range(a, b) if tof_exec[k - m])
        if nt == 0:
            continue
        # static Toffolis not already conditioned on bit
        st = sum(1 for k in range(a, b) if ins[k][0] in TOF and bit not in ctx[k])
        written = {ins[k][2][-1] for k in range(a, b)
                   if ins[k][0] in ('HMR', 'BIT_STORE0', 'BIT_STORE1', 'BIT_INVERT')}
        bad = [x for x in written if read_after(x, b, ctx)]
        out.append(dict(a=a + 1, b=b + 1, tof=st, tof_exec=nt, bad_bits=bad[:5], first=lines[a], last=lines[b - 1]))
    # keep good ones, greedy disjoint by toffoli count
    good = [r for r in out if not r['bad_bits']]
    good.sort(key=lambda r: (-r['tof'], r['a']))
    chosen = []
    for r in good:
        if all(r['b'] <= c['a'] or r['a'] >= c['b'] for c in chosen):
            chosen.append(r)
    badbest = sorted([r for r in out if r['bad_bits']], key=lambda r: -r['tof'])[:2]
    for r in badbest:
        r['rejected'] = True
    return chosen + badbest


if __name__ == '__main__':
    main()

