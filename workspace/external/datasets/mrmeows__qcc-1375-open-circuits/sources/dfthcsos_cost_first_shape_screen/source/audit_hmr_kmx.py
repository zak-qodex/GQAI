"""Exact bitset oracle proof, with every arbitrary target and every HMR outcome."""
from pathlib import Path
import json,sys
import numpy as np

def packed(bits):
    return int.from_bytes(np.packbits(np.asarray(bits,dtype=np.uint8),bitorder='little').tobytes(),'little')

def audit(text,delta,nq):
    D,J=delta.shape;n=(D-1).bit_length();m=J*8
    full=(1<<D)-1; values=[0]*nq; symbols=[0]*nq
    for i in range(n):values[i]=packed((np.arange(D)>>i)&1)
    for i in range(m): symbols[n+i]=1<<i
    expected_address=values[:n].copy(); phase=[]; classical={}; ccx=0
    for line in text.splitlines():
        fields=line.split()
        if not fields:continue
        name=fields[0]
        if name in ['REGISTER','APPEND_TO_REGISTER']:continue
        cond=None
        if 'if' in fields:
            index=fields.index('if');cond=fields[index+1];fields=fields[:index]
        ids=[int(q[1:]) for q in fields[1:] if q.startswith('q')]
        if name!='CZ':assert cond is None,('conditioned nonphase gate',line)
        if name=='R':
            q,=ids;assert values[q]==symbols[q]==0,('reset discards information',line)
        elif name=='X':
            q,=ids;values[q]^=full
        elif name=='CX':
            a,b=ids;values[b]^=values[a];symbols[b]^=symbols[a]
        elif name=='CCX':
            a,b,c=ids;assert symbols[a]==symbols[b]==0,('nonlinear target dependence',line)
            values[c]^=values[a]&values[b];ccx+=1
        elif name=='HMR':
            q,=ids;assert symbols[q]==0,('measurement of unknown target',line)
            cb=next(b for b in fields[1:] if b.startswith('b'))
            classical[cb]=len(phase);phase.append(values[q]);values[q]=0
        elif name=='CZ':
            a,b=ids;assert symbols[a]==symbols[b]==0
            assert cond in classical;phase[classical[cond]]^=values[a]&values[b]
        else:raise AssertionError(('unhandled instruction',line))
    assert values[:n]==expected_address and not any(symbols[:n]),'address changed'
    for j in range(J):
        for b in range(8):
            q=n+8*j+b
            assert values[q]==packed((delta[:,j]>>b)&1),('wrong delta',j,b)
            assert symbols[q]==1<<(8*j+b),('wrong target linear map',j,b)
    assert not any(values[n+m:]) and not any(symbols[n+m:]),'dirty scratch'
    assert not any(phase),'nonzero measurement phase polynomial'
    return {'status':'PASS','all_addresses':D,'arbitrary_target_bits':m,
            'all_target_assignments':f'2^{m}','independent_HMR_outcomes':len(phase),
            'all_HMR_assignments':f'2^{len(phase)}','zero_phase_for_every_outcome':True,
            'all_scratch_zero':True,'CCX_unconditional':True,'CCX':ccx,'Q':nq}
