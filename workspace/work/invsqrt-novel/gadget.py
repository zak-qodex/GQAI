"""Gadget prototype: the 14 LSB-first unsigned Horner rows (S = 13 preload), built with kickmix and
simulated on random (R, delta, k0lo). Checks A_out == k0lo + sum_i [(a_i^d_i) + (c_i^d_i) + (!d_i) 2^w_i]
and counts Toffolis. Uses the round-1 builder's Gidney adder (copied semantics)."""
import numpy as np, kickmix as km
W1, DB, S = 18, 14, 13
sh = {i: 13 - i for i in range(DB)}; w = {i: W1 - sh[i] for i in range(DB)}
# result widths per row from lsb_model.py (S=13)
widths = [14, 14, 14, 14, 14, 14, 14, 15, 16, 17, 18, 19, 20, 20]
b = km.CircuitBuilder()
Rr = b.create_quantum_register(W1, name='R'); D = b.create_quantum_register(DB, name='d')
A = b.create_quantum_register(20, name='A')
tmp = b.alloc_qubits(1)[0]

def gadd(a, t, cin=None):
    a = list(a); t = list(t); o = len(a); n = len(t); assert o <= n
    c = list(b.alloc_qubits(n - 1)) if n > 1 else []
    C = lambda i: cin if i == 0 else c[i - 1]
    live = [False] * n; live[0] = cin is not None
    for i in range(n - 1):
        if i < o:
            if live[i]:
                b.cx(C(i), a[i]); b.cx(C(i), t[i]); b.init_and(a[i], t[i], C(i + 1)); b.cx(C(i), C(i + 1))
            else:
                b.init_and(a[i], t[i], C(i + 1))
            live[i + 1] = True
        elif live[i]:
            b.init_and(C(i), t[i], C(i + 1)); live[i + 1] = True
    if n - 1 < o: b.cx(a[n - 1], t[n - 1])
    if live[n - 1]: b.cx(C(n - 1), t[n - 1])
    for i in reversed(range(n - 1)):
        if i < o:
            if live[i]:
                b.cx(C(i), C(i + 1)); b.del_and(a[i], t[i], C(i + 1)); b.cx(C(i), a[i]); b.cx(a[i], t[i])
            else:
                b.del_and(a[i], t[i], C(i + 1)); b.cx(a[i], t[i])
        elif live[i]:
            b.del_and(C(i), t[i], C(i + 1)); b.cx(C(i), t[i])
    if c: b.free(km.array(c))

for i in range(DB):
    s = sh[i]
    span = list(Rr[max(s - 1, 0):W1])
    for q in span: b.cx(D[i], q)                     # a^d and c^d
    b.cx(D[i], tmp); b.x(tmp)                         # tmp = !d_i (top addend bit at position w_i)
    cin = Rr[s - 1] if s >= 1 else D[i]               # row 13: c = 0 so c^d = d
    gadd(list(Rr[s:W1]) + [tmp], A[0:widths[i]], cin)
    b.x(tmp); b.cx(D[i], tmp)
    for q in span: b.cx(D[i], q)
c = b.finish_circuit()
print('static Toffoli-like', c.operation_statistics().num_toffoli_like, ' qubits', c.num_qubits)
N = 4096; rng = np.random.default_rng(7)
R = rng.integers(0, 2 ** W1, N); d = rng.integers(0, 2 ** DB, N); k0 = rng.integers(0, 2 ** S, N)
# keep inputs where the bound holds (R from real tables is < 2^18 and sums fit 20 bits; random R may exceed)
exp = k0.copy()
for i in range(DB):
    s = sh[i]; a = R >> s; cc = (R >> (s - 1)) & 1 if s >= 1 else 0; di = (d >> i) & 1
    exp = exp + (a ^ (di * ((1 << w[i]) - 1))) + (cc ^ di) + ((1 - di) << w[i])
sim = km.Simulator(batch_size=N, counting_operations=True, seed=3)
sim.clear_for_shot()
bits = lambda v, n: ((v.astype(np.uint64)[None, :] >> np.arange(n, dtype=np.uint64)[:, None]) & 1) == 1
sim.write_across_shots(km.array(list(Rr)), bits(R, W1)); sim.write_across_shots(km.array(list(D)), bits(d, DB))
sim.write_across_shots(km.array(list(A)), bits(k0, 20))
sim.do(c)
out = (sim.read_across_shots(km.array(list(A))).astype(np.uint64) << np.arange(20, dtype=np.uint64)[:, None]).sum(0)
fits = exp < (1 << 20)
print('shots', N, 'in range', int(fits.sum()), 'match', int((out[fits] == (exp[fits] % (1 << 20))).sum()),
      ' (out-of-range random R overflow the real-table widths; those are wrapped mod 2^20:',
      int((out == exp % (1 << 20)).sum()), 'match mod 2^20)')
print('mean Toffoli per shot', sim.operation_statistics().num_toffoli_like / N)
