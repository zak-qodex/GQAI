#!/usr/bin/env python3
"""Exact address-parity span with one coded L-word direction absent."""
import hashlib,itertools,json
import pool_lookup as L
from address_probe import LW
A,F,ROOT=L.A,L.F,L.ROOT
CURRENT_L=[61,46,62,57,22,23,47,48,24,25,66,49,63,50,26,27,51,52,28,58]

def main():
    raw=ROOT/'qubit/tables.json';data=json.loads(raw.read_text());old={q:sum(int(v)<<i for i,v in enumerate(data[str(q)]['values']))for q in LW}
    values={now:old[previous]for previous,now in zip(LW,CURRENT_L)}
    helpers=json.loads((ROOT/'radical_newton/address_helper_scratch.json').read_text())['helpers']
    def parity(keys):
        value=0
        for q in keys:value^=old[q]
        return value
    for h in helpers:values[h['target']]=parity(h['left'])&parity(h['right'])
    address=[L.D.INPUTS[q]for q in range(14,22)];report=[]
    for a,b in [(46,48),(62,50),(57,23)]:
        encoded=dict(values);encoded.pop(a);encoded[b]=values[a]^values[b]
        variables,base,pairs,quad,kernel=L.D.quadratic_problem(encoded)
        represented=[]
        for mask in range(1,256):
            goal=L.P.mask_value(mask,address);residual,_=A.reduce(base,goal);residual,pm=A.reduce(quad,residual)
            if not residual:represented.append(dict(mask=mask,initial_rank=A.rank(A.matrix(pm,pairs,len(variables)))))
        row=dict(omitted=a,encoded=b,variables=variables,affine_rank=len(base),quadratic_rank=len(quad),kernel_dimension=len(kernel),represented_address_parities=represented)
        report.append(row);print('ADDRESS',a,b,'span',len(base)+len(quad),'parities',len(represented),'best_initial_rank',min((r['initial_rank']for r in represented),default=None),flush=True)
    result=dict(table_source_sha256=hashlib.sha256(raw.read_bytes()).hexdigest(),existing_three_helpers_retained=True,construction_note='Probe assumes helpers computed before inverse L recoding; their later phase repair still requires separate handling.',results=report)
    (ROOT/'round6_memory/l7_address_span.json').write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__':main()
