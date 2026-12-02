"""Omit selected primary-lookup high-word bits; reconstruct at five CCX each.
Works on baseline or implicit_curv74/73 before phase/carry rewrites/recoloring.
Preserves lookup outputs, original high-word measurement repair and all angles.
"""
from pathlib import Path
import re,json,sys,argparse
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'qubit'))
from implicit_curvature import parity_product_gates
UPPER={39,40,76};QRE=re.compile(r'\bq(\d+)\b')

def simulate(lines):
 mask=(1<<256)-1;q=[0]*78
 for j in range(8):q[14+j]=sum(1<<i for i in range(256) if i>>j&1)
 for l in lines:
  op=l.split()[0];v=list(map(int,QRE.findall(l)))
  if op=='X':q[v[0]]^=mask
  elif op=='CX':q[v[1]]^=q[v[0]]
  elif op=='CCX':q[v[2]]^=q[v[0]]&q[v[1]]
  elif op in ['R','HMR']:q[v[0]]=0
  elif op not in ['CZ','Z','INFO_TAG']:raise ValueError(l)
 return q

def transform(L,selected=(38,67,37,58,57)):
 s=L.index('X q22',200);e=next(i for i in range(s,len(L)-1) if L[i]=='R q59' and L[i+1]=='CX q41 q59')
 relations=json.loads((ROOT/'radical_newton/highword_parity_products.json').read_text())['relations'];chosen=[r for r in relations if r['target'] in selected]
 assert set(r['target'] for r in chosen)==set(selected)
 omitted=UPPER|set(selected);out=[];removed=[]
 for i,l in enumerate(L[s:e],s):
  op=l.split()[0];v=list(map(int,QRE.findall(l)))
  if op in ['X','CX','CCX','R'] and v[-1] in omitted:
   # Primary lookup only has linear output writes; existing two-CCX upper
   # reconstruction is also removed and re-emitted after the low bits.
   if op=='CCX':assert v[-1] in UPPER,l
   removed.append((i,l))
  else:
   assert not any(q in omitted for q in v),l
   out.append(l)
 gates=[]
 for r in chosen:
  for j,(a,b) in enumerate(r['products']):gates+=parity_product_gates(r['target'],a,b,r['linear'] if j==0 else [])
 gates+=['X q39','CX q20 q39','CCX q38 q19 q39','CX q21 q76','CCX q39 q20 q76','X q40']
 assert simulate(L[s:e])==simulate(out+gates),'Exact256-address state mismatch'
 result=L[:s]+out+gates+L[e:]
 assert [l for l in result if l.startswith('Z_POW')]==[l for l in L if l.startswith('Z_POW')]
 return result,{'omitted':sorted(omitted),'reconstruction_toffolis':2+sum(r['toffolis'] for r in chosen),'removed_lookup_ops':len(removed),'verified_addresses':256,'all_angles_unchanged':True}
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('input');p.add_argument('output');p.add_argument('--omit',type=int,nargs='+',default=[38,67,37,58,57]);a=p.parse_args();L,r=transform(Path(a.input).read_text().splitlines(),a.omit);Path(a.output).write_text('\n'.join(L)+'\n');Path(a.output+'.json').write_text(json.dumps(r,indent=2));print(r)
 import kickmix as km
 c=km.Circuit.from_file(a.output);c.to_file(str(Path(a.output).with_suffix('.kmb')),format='kmb');print('Q',c.num_qubits,'staticToff',c.operation_statistics().num_toffoli_like)
