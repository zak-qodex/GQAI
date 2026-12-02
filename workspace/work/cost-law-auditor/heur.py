import importlib.util, sys
p = "google-verifiable-quantum-circuit-compilation/verifiers/dfthcsos/scoreinfra/costs_prepare.py"
spec = importlib.util.spec_from_file_location("cp", p); cp = importlib.util.module_from_spec(spec); sys.modules["cp"] = cp; spec.loader.exec_module(cp)
SpinFreeData_V1 = cp.SpinFreeData_V1
def show(R, B, C, brot, J=5):
    m = SpinFreeData_V1(R=R, B=B, C=C, N=76, chi=10, beta=brot)
    o = m.outer_state_prep_qubit_cost(); i = m.inner_state_prep_qubit_cost()
    pers = o['persistent'] + i['persistent']; temp = max(o['temporary'], i['temporary'])
    print((R, B, C, brot), 'outerT', m.outer_state_prep(), 'innerT', m.inner_state_prep(), 'giv', m.givens_rotations(),
          'pers o/i', o['persistent'], i['persistent'], 'temp o/i', o['temporary'], i['temporary'],
          'Q(J=%d)' % J, pers + J * brot + temp, 'max angle temp free =', temp)
for a in [(9,143,39,8),(9,143,40,8),(9,127,40,7),(9,143,39,7),(9,143,39,9),(18,143,20,8),(3,143,117,8),(1,143,351,8),(9,143,39,6)]:
    try: show(*a)
    except Exception as e: print(a, e)
