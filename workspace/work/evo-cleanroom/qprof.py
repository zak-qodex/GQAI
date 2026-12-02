"""Track qubit allocation peak per mark: python qprof.py builder_module [args to main skipped]"""
import sys, importlib, kickmix as km
class Proxy:
    def __init__(s, b): s._b=b; s.n=0; s.peak=0; s.stack=['-']; s.peaks={}
    def __getattr__(s, k): return getattr(s._b, k)
    def _upd(s):
        s.peak=max(s.peak,s.n); k=s.stack[-1]; s.peaks[k]=max(s.peaks.get(k,0),s.n)
    def create_quantum_register(s, n, name): s.n+=n; s._upd(); return s._b.create_quantum_register(n, name=name)
    def alloc_qubits(s, n): s.n+=n; s._upd(); return s._b.alloc_qubits(n)
    def free(s, a):
        try:
            if len(a) and isinstance(a[0], km.q): s.n-=len(a)
        except TypeError:
            if isinstance(a, km.q): s.n-=1
        return s._b.free(a)
    def mark(s, name):
        p=s
        class M:
            def __enter__(m): p.stack.append(name); return p._b.mark(name).__enter__()
            def __exit__(m,*e): p.stack.pop()
        return M()
orig=km.CircuitBuilder
P=[None]
def mk(*a,**k):
    P[0]=Proxy(orig(*a,**k)); return P[0]
km.CircuitBuilder=mk
sys.path.insert(0,'.')
mod=importlib.import_module(sys.argv[1])
cfg=mod.parse_cfg(sys.argv[2:]) if hasattr(mod,"parse_cfg") else mod.Cfg(); tabs,_=mod.build_tables(cfg)
c=mod.build_circuit(cfg,tabs)
print('num_qubits',c.num_qubits,'tracked peak',P[0].peak)
for k,v in P[0].peaks.items(): print(f"  {k:12s} {v}")
if hasattr(mod,"layouts"): print("layout", [ (len(str(v)) if isinstance(v,dict) else v) for v in mod.layouts(cfg,tabs)])
