import sys, json, numpy as np
from dfthcsos.verify import load_inputs, evaluate_words
for p in sys.argv[1:]:
    z = np.load(p); brot = int(z['brot']) if 'brot' in z.files else 8
    inp = load_inputs({k: z[k] for k in ('U','W','H2_I','H1_I','Hsym_lower')})
    m = evaluate_words(inp, z['angle_words'], z['tree_edges'], brot)
    print(p, z['W'].shape, 'brot', brot, json.dumps({k: round(float(m[k]), 7) for k in ('error_1','error_2','Lambda','E_gap','lambda_eff')}))
