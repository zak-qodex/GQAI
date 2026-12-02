# Static audit of the public best files: qubit-id gaps, conditional rotations, op mix.
import re, sys, collections, glob
import kickmix as km
D = 'external/datasets/heliosli__qcc-circuits-live/'

def ids_from_text(text):
    qs = set(int(m) for m in re.findall(r'\bq(\d+)\b', text))
    bs = set(int(m) for m in re.findall(r'\bb(\d+)\b', text))
    return qs, bs

def audit(path, label):
    c = km.Circuit.from_file(path)
    t = str(c)
    qs, bs = ids_from_text(t)
    st = c.operation_statistics()
    lines = t.splitlines()
    zpow = [l for l in lines if l.startswith('Z_POW')]
    zpow_if = [l for l in zpow if ' if ' in l]
    ccx_if = sum(1 for l in lines if l.startswith(('CCX', 'CCZ', 'CSWAP')) and ' if ' in l)
    pushes = sum(1 for l in lines if l.startswith('PUSH_CONDITION'))
    gaps = sorted(set(range(c.num_qubits)) - qs)
    print(f'== {label}: num_qubits={c.num_qubits} used qubit ids={len(qs)} gaps={gaps[:20]} num_bits={c.num_bits} used bits={len(bs)}')
    print(f'   static: {dict(st)} toff={st.num_toffoli_like} t={st.num_t_like} rot4+={st.num_z_pow(min_clifford_hierarchy_level=4)} levels={st.z_pow_clifford_hierarchy_counts}')
    print(f'   Z_POW lines={len(zpow)} conditional Z_POW={len(zpow_if)} conditional Toffoli-like lines={ccx_if} PUSH_CONDITION={pushes}')
    angs = collections.Counter(l.split()[2] for l in zpow if not ' if ' in l)
    return c, zpow

c, zp = audit(D + 'invsqrt.kmb', 'invsqrt')
for l in zp[:50]:
    print('   ', l)
for k in range(15):
    audit(D + f'dfthcsos__angle_k_{k}.kmb', f'dfthcsos angle_k_{k}')
    if k == 1: break
