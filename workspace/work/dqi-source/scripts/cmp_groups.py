"""Compare two profile_groups outputs: per stage and group, mean T. Usage: cmp_groups.py A.json B.json STAGE..."""
import json, sys
a, b = json.load(open(sys.argv[1]))['rows'], json.load(open(sys.argv[2]))['rows']
for st in sys.argv[3:]:
    print(f'== {st}: group  meanA  meanB  B-A')
    ta = tb = 0
    for g in range(-1, 18):
        k = f'{st}|{g}'; ma = a.get(k, {}).get('mean', 0); mb = b.get(k, {}).get('mean', 0); ta += ma; tb += mb
        if ma or mb: print(f'  {g:3d} {ma:9.1f} {mb:9.1f} {mb - ma:8.1f}')
    print(f'  tot {ta:9.1f} {tb:9.1f} {tb - ta:8.1f}')
