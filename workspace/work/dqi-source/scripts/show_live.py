import json, sys
r = json.load(open(sys.argv[1]))
for e in r['live_at_peak']:
    print('==', e['alloc'], e['trigger'][:160])
    for s, c in e['live']: print('   ', c, s[:170])
