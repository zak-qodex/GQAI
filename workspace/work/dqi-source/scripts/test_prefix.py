"""dqi-source: simulate original forward chains vs (prefix batch + chains without head-1..P L-products) for groups
FIRST..16 on random words; compare all words, D registers and that the batch scratch returns to zero."""
import sys, random, importlib.util
import numpy as np
import srcenv
import kickmix as km
from final_decoder import decode as ref
spec = importlib.util.spec_from_file_location('dqs_prefix', sys.argv[1]); dp = importlib.util.module_from_spec(spec); spec.loader.exec_module(dp)
FIRST = int(sys.argv[2]) if len(sys.argv) > 2 else 6; S = int(sys.argv[3]) if len(sys.argv) > 3 else 64
def build(use):
    b = km.CircuitBuilder(); words = [b.alloc_qubits(12) for _ in range(70)]; Ds = []
    for gi in range(FIRST, 17):
        gn = ref.groups[gi]
        N = ref.combine(words[gn['word']:gn['word'] + 2]); L = ref.combine(words[gn['word'] + 2:gn['word'] + 4])
        heads = [words[2 * i:2 * i + 2] for i in range(2 * gi)]
        params = []; c = 0
        for i in range(2 * gi):
            q = ref.ks[i] ^ gn['kap']; params.append((q, c)); c ^= ref.inv(q)
        if use: dp.maybe_batch(b, words, gi)
        D = b.alloc_qubits(24); b.x(D[0]); Ds.append(D)
        for i, (head, (q, c)) in enumerate(zip(heads, params)):
            if use and dp.skip(b, gi, i): dp.step_noL(b, head, N, D, L, q, gn['c'])
            else: ref.external_chain_step(b, head, N, D, L, q, gn['c'], c, first=i == 0)
    return b.finish_circuit(), words, Ds
rng = np.random.default_rng(3)
init = rng.integers(0, 2, size=(840, S), dtype=np.uint8).astype(bool)
outs = []
for use in (False, True):
    c, words, Ds = build(use)
    st = c.operation_statistics()
    sim = km.Simulator(batch_size=S, seed=1)
    allq = km.array([q for w in words for q in w])
    sim.write_across_shots(allq, init); sim.do(c)
    o = np.vstack([sim.read_across_shots(allq)] + [sim.read_across_shots(D) for D in Ds])
    outs.append(o); print('variant', 'batch' if use else 'orig', 'toffolis', st.num_toffoli_like, 'qubits', c.num_qubits)
    if use:
        ph = sim.read_phase_flipped_across_shots(); print('phase flips', int(ph.sum()))
print('mismatching shots', int((outs[0] != outs[1]).any(axis=0).sum()), 'of', S)
