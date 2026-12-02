import json
from collections import Counter
d=json.load(open('work/lazy-audit/dqi_uses.json'))
c=d['cands']
for k in (1,2,6,24):
    s=[x for x in c if len(x[2])==k or (k==24 and len(x[2])==10)]
    print(k, len(s)); [print('   ',x) for x in s[:6]]
print(Counter(tuple(x[2][:2]) for x in c if len(x[2])==10).most_common(5))
