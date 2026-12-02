#!/usr/bin/env python3
"""Store three high-word bits implicitly during the coefficient lookup.

The following identities are certified exhaustively over the 256 lookup
addresses before changing the circuit:
    h6 (q39) = 1 XOR x6 (q20) XOR (h5 (q38) AND x5 (q19))
    h7 (q76) = e (q21) XOR (h6 (q39) AND x6 (q20))
    h8 (q40) = 1
Reconstructing all three requires only two Toffolis. Their original lookup
writes are removed, shortening their live intervals without changing any
phase or arithmetic approximation.
"""
from pathlib import Path
import re,argparse,json,hashlib,sys
p=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(p/'qrom'),str(p/'gate')]
from dirty_leaf import transform as leaf_transform
from dirty_complement import transform as complement_transform

def transform(L,fourth=False,delay48=False):
 start=L.index('X q22',200)
 stop=next(i for i in range(start,len(L)-1) if L[i]=='R q59' and L[i+1]=='CX q41 q59')
 full=(1<<256)-1;q=[0]*78
 for a in range(8):q[14+a]=sum(1<<i for i in range(256) if i>>a&1)
 for line in L[start:stop]:
  op=line.split()[0];v=list(map(int,re.findall(r'\bq(\d+)\b',line)))
  if op=='X':q[v[0]]^=full
  elif op=='CX':q[v[1]]^=q[v[0]]
  elif op=='CCX':q[v[2]]^=q[v[0]]&q[v[1]]
  elif op in ['R','HMR']:q[v[0]]=0
  elif op not in ['CZ','Z']:raise ValueError(line)
 assert q[39]==(full^q[20]^(q[38]&q[19]))
 assert q[76]==(q[21]^(q[39]&q[20]))
 assert q[40]==full
 assert q[48]==(((q[39]^q[73])&(q[73]^q[76]))^q[39]^q[73]^q[76])
 omitted=[39,40,76]+([48] if fourth or delay48 else [])
 removed=[];lookup=[]
 for i,line in enumerate(L[start:stop],start):
  op=line.split()[0];v=list(map(int,re.findall(r'\bq(\d+)\b',line)))
  if op in ['X','CX'] and v[-1] in omitted:removed.append((i,line))
  else:
   assert not any(x in omitted for x in v),line
   lookup.append(line)
 reconstruct=['X q39','CX q20 q39','CCX q38 q19 q39','CX q21 q76','CCX q39 q20 q76','X q40']
 if fourth and not delay48:reconstruct += ['CX q73 q39','CX q73 q76','CCX q39 q76 q48','CX q73 q76','CX q73 q39','CX q39 q48','CX q73 q48','CX q76 q48']
 out=L[:start]+lookup+reconstruct+L[stop:]
 out,leaves=leaf_transform(out,stop=start+len(lookup))
 out,complement=complement_transform(out)
 return out,dict(verified_addresses=256,identities={'q39':'1 XOR q20 XOR (q38 AND q19)','q76':'q21 XOR (q39 AND q20)','q40':'1'},removed=removed,leaf_rewrites=len(leaves),complement_rewrites=len(complement),extra_toffolis=2+int(fourth and not delay48),fourth_bit=fourth,delayed_q48=delay48)

def main():
 ap=argparse.ArgumentParser();ap.add_argument('input',nargs='?',default=str(p/'baseline.kmx'));ap.add_argument('output',nargs='?',default=str(p/'qubit'/'implicit_lookup.kmx'));ap.add_argument('--fourth',action='store_true');args=ap.parse_args()
 src=Path(args.input).read_text();out,report=transform(src.splitlines(),args.fourth);report['source_sha256']=hashlib.sha256(src.encode()).hexdigest()
 Path(args.output).write_text('\n'.join(out)+'\n');Path(args.output+'.json').write_text(json.dumps(report,indent=2))
 print({k:v for k,v in report.items() if k!='removed'},'removed_writes',len(report['removed']))
 import kickmix as km
 c=km.Circuit.from_file(args.output);c.to_file(str(Path(args.output).with_suffix('.kmb')),format='kmb');print(c.num_qubits,c.operation_statistics().num_toffoli_like)
if __name__=='__main__':main()
