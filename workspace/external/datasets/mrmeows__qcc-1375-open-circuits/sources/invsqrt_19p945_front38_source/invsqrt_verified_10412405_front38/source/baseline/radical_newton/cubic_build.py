"""Construct a concrete staged cubic fixed-point inverse-square-root phase circuit.

Cubic is the expansion through order three of the Newton correction to the
midpoint tangent seed.  Lookup coefficients are integer tuned; all arithmetic
and measurement repair have exact integer/Boolean semantics.
"""
from pathlib import Path
from fractions import Fraction
import argparse,json,math,sys
import numpy as np
import kickmix as km
from cubic_model import Config,pipeline
import signed_digit_helpers as A
import deferred_lookup as D
from phase_fused import phase_fused,normalize,unnormalize
import carry_save as CS

def layout(c,rows,ranges,carrysave=False):
    widths=[max(r[j] for r in rows).bit_length() for j in range(3)]
    widths[1]=max(widths[1],max(z['r2'][1] for z in ranges).bit_length())
    widths[2]=max(widths[2],max(z['r1'][1] for z in ranges).bit_length())
    splits=[]
    for col,key,w in ((1,'r2',widths[1]),(2,'r1',widths[2])):
        for block in range(1,w+1):
            bases=[min(row[col],rg[key][0])>>block for row,rg in zip(rows,ranges)]
            if all(max(row[col],rg[key][1])-(base<<block)<(1<<(block+1)) for row,rg,base in zip(rows,ranges,bases)):break
        splits.append({'block':block,'rw':block+1,'cw':max(1,w-block),'bases':bases,
                       'res':[row[col]-(base<<block) for row,base in zip(rows,bases)]})
    outer_plan=CS.plan(c,max(z['r1'][1] for z in ranges)) if carrysave else []
    offset=sum(1<<p['k'] for p in outer_plan[1:])
    first_bound=outer_plan[0]['absmax'] if outer_plan else 0
    S=c.fy-c.addr-(2 if carrysave else 1)
    lows=[];highs=[];LB=0
    for row,rg in zip(rows,ranges):
        qmin,qmax=rg['q'];base=(row[3]-offset)%(1<<S)
        while base+offset-qmax<0 or base<first_bound:base+=1<<S
        lows.append(base);highs.append((row[3]-base-offset)>>S);LB=max(LB,(base+offset-qmin).bit_length(),base.bit_length())
    return {'widths':widths,'splits':splits,'S':S,'LB':LB,'highw':max(highs).bit_length(),'lows':lows,'highs':highs,'outer_plan':outer_plan,'outer_offset':offset}

def pack(arrays,widths):
    out=[]
    for vals in zip(*arrays):
        v=0;s=0
        for a,w in zip(vals,widths):assert 0<=a<1<<w;v|=int(a)<<s;s+=w
        out.append(v)
    return out

def build(data,evict=False,late=False,carrysave=False):
    c=Config(**data['config']);rows=data['rows'];N=len(rows);lay=layout(c,rows,data['ranges'],carrysave);s2,s1=lay['splits']
    b=km.CircuitBuilder();x=b.create_quantum_register(22,name='x');f=normalize(b,x);addr=km.array(list(x[c.db:21])+[x[21]]);delta=x[:c.db]
    delayed=[]
    def demolish(reg,table):
        ms=D.demolish(b,reg);delayed.append((table,list(ms),len(reg)));b.free(reg)
    def add(a,t,cin=None,sub=False):return A.folded_gadd(b,a,t,cin,sub)
    def rowpass(source,target,fs,ft,inverse,rows=None):
        seq=list(reversed(range(c.db))) if rows is None else list(rows)
        if inverse:seq.reverse()
        for i in seq:
            sh=fs+22-i-ft
            if sh>len(source):continue
            if sh>=0:a=source[sh:];t=target;cin=source[sh-1] if sh else None
            else:a=source;t=target[-sh:];cin=None
            if not len(a) and cin is None:continue
            b.cx(delta[i],t);add(a,t,cin,sub=inverse);b.cx(delta[i],t)
    def phase(reg,lowbit):phase_fused(b,reg,f,lowbit-c.fy-10)
    r1=b.alloc_qubits(s1['rw']);h1=b.alloc_qubits(s1['cw']);yh=b.alloc_qubits(lay['highw'])
    r1tab=pack([s1['res'],s1['bases']],[s1['rw'],s1['cw']]);r1reg=km.array(list(r1)+list(h1))
    low=b.alloc_qubits(lay['LB']) if not late else None
    r2=b.alloc_qubits(s2['rw']);h2=b.alloc_qubits(s2['cw']);c3=b.alloc_qubits(lay['widths'][0])
    curvreg=km.array(list(r2)+list(h2)+list(c3));curvtab=pack([s2['res'],s2['bases'],[r[0] for r in rows]],[s2['rw'],s2['cw'],len(c3)])
    arrays=[r1tab,lay['highs'],curvtab];widths=[len(r1reg),len(yh),len(curvreg)];regs=[r1reg,yh,curvreg]
    if not late:arrays.append(lay['lows']);widths.append(len(low));regs.append(low)
    table=pack(arrays,widths);whole=km.array([q for reg in regs for q in reg]);b.init_lookup(table=table,address=addr,target=whole)
    phase(yh,lay['S']);demolish(yh,lay['highs'])
    def curv_forward():
        rowpass(c3,r2,c.f3,c.f2,False);add(r2[s2['block']:],h2)
    def curv_reverse():
        add(r2[s2['block']:],h2,sub=True);rowpass(c3,r2,c.f3,c.f2,True)
    curv_forward();deriv2=km.array(list(r2[:s2['block']])+list(h2))
    rowpass(deriv2,r1,c.f2,c.f1,False);add(r1[s1['block']:],h1)
    checkpoint=None
    if evict:
        checkpoint=D.demolish(b,km.array(list(r2)+list(h2)))
        demolish(c3,[r[0] for r in rows]);b.free(r2);b.free(h2)
    if late:
        low=b.alloc_qubits(lay['LB']);b.init_lookup(table=lay['lows'],address=addr,target=low)
    deriv1=km.array(list(r1[:s1['block']])+list(h1))
    if carrysave:
        saves=[]
        for j,p in enumerate(lay['outer_plan']):
            if j:
                carry=b.alloc_qubits(2);b.x(carry[0]);active=km.array(list(low[:p['k']])+list(carry));saves.append((p,carry))
            else:active=low
            rowpass(deriv1,active,c.f1,c.fy,False,p['rows'])
        min_k=min(p['k'] for p,ca in saves);terms={p['k']+j-min_k:q for p,ca in saves for j,q in enumerate(ca)}
        assert len(terms)==2*len(saves),'Carry word positions must not overlap'
        CS.sparse_add(b,terms,low[min_k:]);phase(low[c.gy:],c.gy);CS.sparse_add(b,terms,low[min_k:],sub=True)
        for p,ca in reversed(saves):
            active=km.array(list(low[:p['k']])+list(ca));rowpass(deriv1,active,c.f1,c.fy,True,p['rows']);b.x(ca[0]);b.free(ca)
        rowpass(deriv1,low,c.f1,c.fy,True,lay['outer_plan'][0]['rows'])
    else:
        rowpass(deriv1,low,c.f1,c.fy,False);phase(low[c.gy:],c.gy);rowpass(deriv1,low,c.f1,c.fy,True)
    demolish(low,lay['lows'])
    if evict:
        r2=b.alloc_qubits(s2['rw']);h2=b.alloc_qubits(s2['cw']);c3=b.alloc_qubits(lay['widths'][0]);curvreg=km.array(list(r2)+list(h2)+list(c3))
        b.init_lookup(table=curvtab,address=addr,target=curvreg);curv_forward();deriv2=km.array(list(r2[:s2['block']])+list(h2))
        for q,m in zip(list(r2)+list(h2),checkpoint):b.push_condition(m);b.z(q);b.pop_condition();b.free(m)
    add(r1[s1['block']:],h1,sub=True);rowpass(deriv2,r1,c.f2,c.f1,True);curv_reverse()
    demolish(curvreg,curvtab);demolish(r1reg,r1tab)
    repairtab=pack([a for a,_,_ in delayed],[w for _,_,w in delayed]);repairbits=[m for _,ms,_ in delayed for m in ms]
    D.repair(b,addr,repairtab,repairbits,low_bits=len(addr)//2,anf=True)
    unnormalize(b,x,f)
    return b.finish_circuit(),lay

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('tables');ap.add_argument('output');ap.add_argument('--evict-curve',action='store_true');ap.add_argument('--late-low',action='store_true');ap.add_argument('--carry-save',action='store_true');args=ap.parse_args()
    data=json.loads(Path(args.tables).read_text());c,lay=build(data,args.evict_curve,args.late_low,args.carry_save);p=Path(args.output);c.to_file(p,format='kmb');c.to_file(p.with_suffix('.kmx'),format='kmx');st=c.operation_statistics();report={'qubits':c.num_qubits,'static_toffoli':st.num_toffoli_like,'rotations':st.num_z_pow(min_clifford_hierarchy_level=4),'table_worst_ratio':data['worst_ratio'],'layout':lay,'evict_curve':args.evict_curve,'late_low':args.late_low,'carry_save':args.carry_save};p.with_suffix('.json').write_text(json.dumps(report,indent=2));print(json.dumps({k:v for k,v in report.items() if k!='layout'},indent=2));print('layout',{k:v for k,v in lay.items() if k not in ['lows','highs','splits']},[{k:v for k,v in s.items() if k not in ['bases','res']} for s in lay['splits']])
