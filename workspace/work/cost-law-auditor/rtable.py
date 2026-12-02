import math, importlib.util, sys
spec = importlib.util.spec_from_file_location("v", "google-verifiable-quantum-circuit-compilation/verifiers/dqi/verify_submission_dqi.py")
v = importlib.util.module_from_spec(spec); sys.modules['v'] = v; spec.loader.exec_module(v)
N = 102400
R0 = v.repetition_overhead(v.clopper_pearson_upper_bound(0, N))
print('k  p=k/N  eps+  R  R/R0  breakeven T-saving needed')
for k in [0,1,2,5,10,20,50,100,200,500,1000]:
    e = v.clopper_pearson_upper_bound(k, N); R = v.repetition_overhead(e)
    print(k, f'{k/N:.1e}', f'{e:.3e}', f'{R:.5f}', f'{R/R0:.4f}', f'{1-R0/R:.2%}')
# invsqrt rotation price vs margin
T = lambda eps: 0.56*math.log2(1/eps)+5.3
tolmax = 2**-24/math.sqrt(3133452)
for frac in [0.094, 0.25, 0.5, 1.0]:
    eps = math.pi*frac*tolmax/41
    print('invsqrt margin=%.3f tol(max_x): eps %.3e, T/rot %.2f, 41 rot = %.1f Toff-eq' % (frac, eps, T(eps), 41*T(eps)/4))
