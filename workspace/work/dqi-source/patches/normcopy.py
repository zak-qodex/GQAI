"""dqi-source patch: forward normalisation with copied inverses (same deferred-mask contract, two fewer inversions).

frozen_chart.normalize inverts g in place, uses 1/g, inverts back (transcript 'i' = debt on 1/g), and does the same
for g*q (transcript 't' = debt on 1/(g q); 'h' = debts on g*q). normalize_fwd copies g (resp. g*q) into 12 fresh
qubits, inverts the copy once, pays the copy's transcript at once (debt on g, resp. g*q, which stay live: one CZ
layer), uses the copy, and X-measures it at the end: that measurement is exactly a debt on 1/g (resp. 1/(g q)), so
the masks returned (g, i, h, t, r, f) carry the same debts as before and the reverse code is unchanged.
"""
NEW = '''

def normalize_fwd(b,N,D,L):
 # dqi-source: copied-inverse forward normalisation (same mask contract as normalize).
 ref.external_square24(b,L,True)
 r,g=D[:12],D[12:]
 F=ref.guarded.fresh_zero_flag(b,g);b.cswap(F,r,g)
 c=b.alloc_qubits(12);b.cx(g,c)
 oc=inverse_stream_noscratch(b,c) # c=1/g
 b.cz(g,oc);b.free(oc)
 olda=scale_defer(b,r,c)
 for x in (N,L):correct_subfield(b,x,F)
 for x in (N,L):ar.mul_xor0(b,r,x[12:],x[:12])
 half_masks=[scale_defer(b,x[12:],c)for x in (N,L)]
 ar.phase_product(b,r,g,olda);b.free(olda)
 for x,m in zip((N,L),half_masks):ar.phase_product(b,x[12:],g,m);b.free(m)
 im=b.alloc_bits(12);b.hmr(c,im);b.free(c)
 h=b.alloc_qubits(1)[0];chart_norm(b,r,F,h)
 gm=scale_defer(b,g,r) # g*q
 chart_norm(b,r,F,h,True);b.free(h)
 c=b.alloc_qubits(12);b.cx(g,c)
 oc=inverse_stream_noscratch(b,c) # c=1/(g*q)
 b.cz(g,oc);b.free(oc)
 half_masks=[scale_defer(b,x[:12],c)for x in (N,L)]
 for x,m in zip((N,L),half_masks):ar.phase_product(b,x[:12],g,m);b.free(m)
 tm=b.alloc_bits(12);b.hmr(c,tm);b.free(c)
 b.x(r[0]);b.cx(F,r[0])
 for x in (N,L):ar.mul_xor0(b,r,x[:12],x[12:]);b.swap(x[:12],x[12:])
 b.cx(F,r[0]);b.x(r[0]);ref.external_square24(b,L)
 rm=b.alloc_bits(12);gg=b.alloc_bits(12);fm=b.alloc_bits(1)
 b.hmr(r,rm);b.hmr(g,gg);b.free(D);b.hmr(F,fm[0]);b.free(F)
 return dict(g=gm,i=im,h=gg,t=tm,r=rm,f=fm)
'''


def apply(work):
    p = work / 'blocks/dqi/pro-q18-900/source/exp/r-main/narrow240/frozen_chart.py'
    t = p.read_text()
    anchor = "\n\ndef pay_charts(b,D,forward,reverse):"
    assert t.count(anchor) == 1
    t = t.replace(anchor, NEW + anchor)
    old = "  pole=zero_flag24(b,D);b.cswap(pole,N,D)\n  norm=normalize(b,N,D,L)\n  return dict(pole=pole,norm=norm)"
    assert t.count(old) == 1, 'forward call'
    t = t.replace(old, old.replace('norm=normalize(b,N,D,L)', 'norm=normalize_fwd(b,N,D,L)'))
    p.write_text(t)
