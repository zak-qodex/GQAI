"""Per-qubit liveness map of a .kmx circuit (simulated on random x), to read the peak's composition.
usage: lifetimes.py FILE.kmx [chunk]"""
import sys, numpy as np, kickmix as km
path = sys.argv[1]; chunk = int(sys.argv[2]) if len(sys.argv) > 2 else 150
txt = open(path).read().splitlines()
hdr = [l for l in txt if l.startswith(('APPEND_TO_REGISTER', 'REGISTER'))]
body = [l for l in txt if not l.startswith(('APPEND_TO_REGISTER', 'REGISTER'))]
nq = km.Circuit.from_file(path, format='kmx').num_qubits
B = 2048
rng = np.random.default_rng(1)
xs = np.concatenate([rng.integers(1, 3133453, B - 64), np.arange(1, 65)]).astype(np.uint64)
sim = km.Simulator(batch_size=B, counting_operations=True, seed=5)
allq = km.array([km.q(i) for i in range(nq)])
sim.clear_for_shot()
xr = km.array([km.q(i) for i in range(22)])
sim.write_across_shots(xr, ((xs[None, :] >> np.arange(22, dtype=np.uint64)[:, None]) & 1) == 1)
snaps = []
for s in range(0, len(body), chunk):
    # conditions need bits: kmx chunks keep bit ids global, fine
    sim.do(km.Circuit('\n'.join(hdr + body[s:s + chunk])))
    st = sim.operation_statistics()
    v = sim.read_across_shots(allq)
    snaps.append((s, v[22:].any(axis=1).copy(), st.num_toffoli_like / B,
                  st.num_z_pow(min_clifford_hierarchy_level=4) / B))
np.savez(path + '.life.npz', live=np.array([x[1] for x in snaps]), line=np.array([x[0] for x in snaps]),
         tof=np.array([x[2] for x in snaps]), rot=np.array([x[3] for x in snaps]))
for s, live, tof, rot in snaps:
    print(f'{s:6d} {int(live.sum()):3d} tof={tof:7.1f} rot={rot:5.1f} ' +
          ''.join('#' if b else '.' for b in live))
