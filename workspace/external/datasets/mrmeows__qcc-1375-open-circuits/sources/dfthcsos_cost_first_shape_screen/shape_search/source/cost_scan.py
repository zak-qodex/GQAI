"""Cost-first screen. Official preparation costs plus a constructive ANGLE bound.
No physics fitting occurs here. The bound is NOT a prediction of the optimized
batch-dependent compiler. Four words/call, two passes, exact signed gauge.
"""
from __future__ import annotations
import sys,json,math,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
BASE=(ROOT/'compiler') if (ROOT/'compiler/official').is_dir() else ROOT.parent
OFF=BASE/'official'
sys.path[:0]=[str(OFF/'kickmix'),str(OFF)]
from dfthcsos.verify import heuristic_costs
COST=395_271_006.94
LAM=47.68
NUM=3_355_599_588.3155365

def lookup_bound(D,b,J=4,lowbits=4):
    A=(D+(1<<lowbits)-1)//(1<<lowbits)
    high=A-1-(A-1).bit_length()
    low=(1<<lowbits)-1-lowbits
    low_live=7 if lowbits==4 else low
    n=(D-1).bit_length()
    m=J*(b-1)
    # Pair up all mixed low functions separately for each output function.
    # Two mixed terms per unconditional CCX, with same-side Clifford correction.
    per=high+low+m*(1<<(lowbits-1))
    return dict(angle_T_per_call_bound=per,angle_T_bound=2*math.ceil(75/J)*per,
                angle_width=n+J*b+high+low_live,angle_temporary=high+low_live,
                lowbits=lowbits,J=J,K=math.ceil(75/J),high_cache=high,low_cache_computations=low,lookup_method='paired_universal')

def cost(R,B,C,b,J=4):
    h=heuristic_costs(76,R,B,C,b)
    D=76+R*B
    options=[lookup_bound(D,b,J,l) for l in (2,3,4,5,6)]
    n=(D-1).bit_length(); per=D-1-n
    options.append(dict(angle_T_per_call_bound=per,angle_T_bound=2*math.ceil(75/J)*per,
        angle_width=n+J*b+n-1,angle_temporary=n-1,lowbits=None,J=J,K=math.ceil(75/J),
        high_cache=0,low_cache_computations=per,lookup_method='prefix_ANF_DFS'))
    options=[x for x in options if x['angle_width']<=128]
    if not options:return None
    x=min(options,key=lambda x: x['angle_T_bound'])
    Q=h['persistent_qubits']+J*b+max(h['temporary_qubits'],x['angle_temporary'])
    T=h['toffoli']+x['angle_T_bound']
    rankcap=R*min(B,C)
    return dict(R=R,B=B,C=C,brot=b,V=R*B,angle_rows=D,effective_rank_upper=rankcap,
       fixed_T=h['toffoli'],Q=Q,T_budget=T,lambda_req=COST/(T*Q),
       ratio_at_47p68=NUM/(LAM*T*Q),inner_temp=h['inner_state_prep_temporary_qubits'],
       outer_temp=h['outer_state_prep_temporary_qubits'],persistent=h['persistent_qubits'],
       **x, status='RANK_EXCLUDED' if rankcap<290 else 'RESOURCE_SCREEN_ONLY')

def main():
    Bs=[16,24,31,32,33,48,57,63,64,65,80,95,96,97,112,127,128,129,135,144,152,160,176,191,192,200,224,237,240,255,256,257,287,303,333,400,496]
    Cs=[16,19,20,24,28,30,32,40,48,54,56,57,58,59,60,64,72,84,96,112,120,127,128,129,136,160,176,192,256,384,512]
    rows=[]
    for R in range(1,21):
      for B in Bs:
       if R*B>1800:continue
       for C in Cs:
        if R*C>800 or R*C<256:continue
        for b in (7,8):
         r=cost(R,B,C,b)
         if r is not None: rows.append(r)
    extras=[(65,60,30),(24,60,30),(6,144,127),(1,496,384),(4,200,128),(4,191,136),
      (4,303,128),(4,303,129),(4,303,130),(4,303,132),(4,303,136),(4,333,128),(4,400,128),
      (4,328,128),(4,351,128),(4,367,136),(10,120,54),(10,129,60),(10,129,59),(10,129,58),
      (10,129,56),(15,64,32),(15,57,19),(8,160,64),(8,152,64),(8,176,64),(8,192,64),(8,240,64),
      (8,128,64),(8,129,64),(16,96,32),(4,287,136),(4,303,127),(4,303,120),(4,303,112),
      (4,237,160),(6,129,84),(7,135,72),(6,158,84),(1,200,512),(8,128,72),(8,128,80)]
    seen={(x['R'],x['B'],x['C'],x['brot']) for x in rows}
    for triple in extras:
      for bits in (7,8):
        if (*triple,bits) not in seen:
          rec=cost(*triple,bits)
          if rec:rows.append(rec);seen.add((*triple,bits))
    (ROOT/'results/all_previously_measured_shapes.json').write_text(json.dumps([cost(*sh,b) for sh in extras for b in (7,8)],indent=2)+'\n')
    rows.sort(key=lambda x:(-x['lambda_req'],x['R'],x['B'],x['C'],x['brot']))
    viable=[x for x in rows if x['status']!='RANK_EXCLUDED']
    for i,r in enumerate(viable,1):r['budget_rank']=i
    selected=[(15,64,32),(10,129,60),(10,128,60),(10,127,60),(8,152,64),(8,160,64),(8,129,64),(7,135,72),(6,158,84),(4,237,160),(6,129,84),(4,303,128),(4,287,136),(4,200,128),(8,192,64),(16,96,32),(1,496,384),(10,120,54),(8,128,64),(4,333,128),(4,400,128)]
    summary=[cost(*s,b) for s in selected for b in (7,8)]
    (ROOT/'results/shape_costs.json').write_text(json.dumps(dict(status='COST_ONLY_NO_FITTING',reference_cost=COST,normalization_for_projection=LAM,
      lookup_model='Constructive worst-case exact XOR oracle after projective sign gauge; NOT measured chemistry ANGLE cost',
      batch_words=4,n_enumerated=len(rows),n_rank_not_excluded=len(viable),rank_filter='R*min(B,C)>=290, based on supplied fixed-target spectral audit; necessary not sufficient',
      ranked_shapes=viable,rank_excluded=[x for x in rows if x['status']=='RANK_EXCLUDED']),indent=2)+'\n')
    (ROOT/'results/previous_shapes.json').write_text(json.dumps(summary,indent=2)+'\n')
    print('count',len(rows),'rank viable',len(viable))
    print('TOP 15')
    for x in viable[:15]:print(x['budget_rank'],(x['R'],x['B'],x['C'],x['brot']),x['fixed_T'],x['angle_T_bound'],x['T_budget'],x['Q'],round(x['lambda_req'],5),round(x['ratio_at_47p68'],5))
    print('PREVIOUSLY MEASURED SHAPES')
    for x in summary: print((x['R'],x['B'],x['C'],x['brot']),x['fixed_T'],x['angle_T_bound'],x['T_budget'],x['Q'],round(x['lambda_req'],5),round(x['ratio_at_47p68'],5))
if __name__=='__main__':main()
