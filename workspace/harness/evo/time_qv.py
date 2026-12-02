import sys, time, kickmix as km
from invsqrt import verify_submission_invsqrt as iv
spec = iv.ProblemSpecInvSqrt.for_n_p(10, shots_per_x=1)
c = km.Circuit.from_file(sys.argv[1], format='kmb')
for b, w in [(876, 4), (876, 8)]:
    t = time.time(); r = iv.verify(c, spec, salt='screen', max_workers=w, batch_size=b)
    print(f'batch {b} workers {w}: {time.time()-t:.1f}s score {r["score"]:.1f}')
