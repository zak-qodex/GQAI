"""dqi-source patch: shared chain-prefix batch (dqs_prefix.py, P=2) in the homogeneous forward chains."""
from pathlib import Path
import shutil

HERE = Path(__file__).resolve().parent


def apply(work):
    src = work / 'blocks/dqi/pro-q18-900/source/exp/r-main/narrow240'
    shutil.copyfile(HERE / 'dqs_prefix.py', src / 'dqs_prefix.py')
    p = src / 'frozen_chart.py'
    t = p.read_text()
    edits = [
        ("from final_decoder.conversion import clear_flag\n",
         "from final_decoder.conversion import clear_flag\nimport dqs_prefix\n"),
        (" if not reverse:\n  D=b.alloc_qubits(24);b.x(D[0])\n"
         "  for i,(head,(q,c))in enumerate(zip(heads,params)):\n"
         "   ref.external_chain_step(b,head,N,D,L,q,gnode['c'],c,first=i==0)\n",
         " if not reverse:\n  dqs_prefix.maybe_batch(b,words,gi)\n  D=b.alloc_qubits(24);b.x(D[0])\n"
         "  for i,(head,(q,c))in enumerate(zip(heads,params)):\n"
         "   if dqs_prefix.skip(b,gi,i):dqs_prefix.step_noL(b,head,N,D,L,q,gnode['c'])\n"
         "   else:ref.external_chain_step(b,head,N,D,L,q,gnode['c'],c,first=i==0)\n"),
    ]
    for a, b in edits:
        assert t.count(a) == 1, a
        t = t.replace(a, b)
    p.write_text(t)
