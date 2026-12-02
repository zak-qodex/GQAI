"""Install a parity-frame L decoder and prove exact complete-domain identity."""
from pathlib import Path
import copy,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/d) for d in ['radical_linear','radical_phase','qubit']]
import phase_lword_delay as D
from address_probe import states_at,N

def run(q,lines):
 q=list(q);mask=(1<<N)-1
 for line in lines:
  op=line.split()[0];w=list(map(int,re.findall(r'\bq(\d+)\b',line)))
  if op=='X':q[w[0]]^=mask
  elif op=='CX':q[w[1]]^=q[w[0]]
  elif op=='CCX':q[w[2]]^=q[w[0]]&q[w[1]]
  else:raise AssertionError(line)
 return q

def transform(lines,old,certificate,relabel=None):
 cert=copy.deepcopy(certificate);relabel={int(k):v for k,v in (relabel or {}).items()}
 for r in cert['relations']:
  r['linear']=[relabel.get(q,q) for q in r['linear']]
  r['products']=[[[relabel.get(q,q) for q in side] for side in product] for product in r['products']]
 oldgates=D.decoder_gates(old);gates=D.decoder_gates(cert)+cert['unmix_gates']
 hits=[i for i in range(len(lines)-len(oldgates)+1) if lines[i:i+len(oldgates)]==oldgates];assert len(hits)==1,hits
 start=hits[0];before=states_at(lines,start);assert run(before,oldgates)==run(before,gates)
 out=lines[:start]+gates+lines[start+len(oldgates):]
 return out,dict(start=start,old_ops=len(oldgates),new_ops=len(gates),old_toffolis=sum(g.startswith('CCX ') for g in oldgates),new_toffolis=sum(g.startswith('CCX ') for g in gates),verified_inputs=N,all_wires_equal=True,extra_qubits=0,new_measurements=0,certificate=cert)
