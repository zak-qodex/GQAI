"""Run the shipped verifier with 1 shot per x (all x) and 4 workers. Screening only."""
import sys, json, kickmix as km
from invsqrt import verify_submission_invsqrt as iv
spec = iv.ProblemSpecInvSqrt.for_n_p(10, shots_per_x=int(sys.argv[2]) if len(sys.argv) > 2 else 1)
c = km.Circuit.from_file(sys.argv[1], format='kmb')
try:
    r = iv.verify(c, spec, salt='screen', max_workers=4, batch_size=4)
    print(json.dumps({k: r[k] for k in ['score','toffoli_equivalent','toffoli_count','t_count','rotation_count','rotation_eps','num_qubits','worst_error_over_tolerance','worst_x']}, indent=1))
except Exception as ex:
    print('FAIL', ex)
