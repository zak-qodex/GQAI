"""sweep.py MODULE 'k=v k=v' 'k=v ...' ... : model check + static estimate per config"""
import sys, math, importlib; sys.path.insert(0,'.')
mod=importlib.import_module(sys.argv[1])
for spec in sys.argv[2:]:
    cfg=mod.parse_cfg(spec.split())
    try:
        tabs,w=mod.build_tables(cfg); r,xw,margin=mod.check(cfg,tabs)
        if r>=1: print(f'{spec:50s} FAIL model r={r:.3f}'); continue
        c=mod.build_circuit(cfg,tabs); st=c.operation_statistics()
        nr=st.num_z_pow(min_clifford_hierarchy_level=4); tc=st.num_toffoli_like
        cond=getattr(mod,'COND',0)
        rt=nr*(0.56*math.log2(nr/(math.pi*margin))+5.3)/4 if nr else 0
        C=tc+rt; Q=c.num_qubits
        print(f'{spec:50s} r={r:.3f} Q={Q} tof={tc} rot={nr} C~{C:.0f} score~{Q*C:.0f}',flush=True)
    except Exception as e:
        print(f'{spec:50s} ERR {type(e).__name__}: {e}')
