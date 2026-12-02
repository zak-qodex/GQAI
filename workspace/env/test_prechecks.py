import tempfile, numpy as np
from pathlib import Path
from score_submission import DATA
from metric_checks import check_npz
src = DATA / 'sample_submission' / 'dfthcsos' / 'submission.npz'
check_npz(src); print('sample npz passes')
with tempfile.TemporaryDirectory() as t:
    a = dict(np.load(src)); a['tree_edges'] = a['tree_edges'].astype('>i8')
    np.savez(Path(t) / 'bad.npz', **a)
    try: check_npz(Path(t) / 'bad.npz'); print('BAD: passed')
    except ValueError as e: print('big-endian tree_edges rejected:', e)
