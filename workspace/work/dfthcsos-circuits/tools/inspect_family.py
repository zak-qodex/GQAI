"""Inspect an ANGLE_k family: per-circuit qubits, static Toffolis, op histogram."""
import sys, collections
from pathlib import Path
import kickmix as km
d = Path(sys.argv[1])
for k in range(100):
    p = d / f"angle_k_{k}.kmb"
    if not p.exists(): break
    c = km.Circuit.from_file(str(p), format="kmb")
    text = str(c)
    ops = collections.Counter(line.split()[0] for line in text.splitlines() if line and not line.startswith('#'))
    st = c.operation_statistics()
    print(k, "qubits", c.num_qubits, "toff", st.num_toffoli_like, dict(ops.most_common(12)))
    if k == int(sys.argv[2]) if len(sys.argv) > 2 else -1:
        Path(sys.argv[3]).write_text(text)
