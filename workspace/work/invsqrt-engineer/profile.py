"""Live-qubit and Toffoli profile of a circuit, by chunked simulation over random x."""
import sys, numpy as np, kickmix as km
path = sys.argv[1]; chunk = int(sys.argv[2]) if len(sys.argv) > 2 else 200
txt = open(path).read().splitlines()
hdr = [l for l in txt if l.startswith(('APPEND_TO_REGISTER', 'REGISTER'))]
body = [l for l in txt if not l.startswith(('APPEND_TO_REGISTER', 'REGISTER'))]
full = km.Circuit.from_file(path, format='kmx')
nq = full.num_qubits
B = 1024
rng = np.random.default_rng(1)
xs = rng.integers(1, 3133453, B).astype(np.uint64)
sim = km.Simulator(batch_size=B, counting_operations=True, seed=5)
first = km.Circuit('\n'.join(hdr))
allq = km.array([km.q(i) for i in range(nq)])
# simulate chunks
started = False
prev_t = 0
rows = []
for s in range(0, len(body), chunk):
    part = '\n'.join(hdr + body[s:s+chunk])
    c = km.Circuit(part)
    if not started:
        sim.clear_for_shot()
        xr = km.array([km.q(i) for i in range(22)])
        bits = ((xs[None, :] >> np.arange(22, dtype=np.uint64)[:, None]) & 1) == 1
        sim.write_across_shots(xr, bits)
        started = True
    sim.do(c)
    st = sim.operation_statistics()
    v = sim.read_across_shots(allq)
    live = int(v[22:].any(axis=1).sum())
    tof = st.num_toffoli_like / B
    nrot = st.num_z_pow(min_clifford_hierarchy_level=4) / B
    rows.append((s, live, tof, nrot))
for s, live, tof, nrot in rows:
    print(f'{s:6d} live_scratch={live:3d} tof={tof:8.1f} rot={nrot:5.1f}')
