"""Fused phase-by-word with binary exponent s=flags[0]+2f1+4f2+8f3 <=10.
Two physical low shifts, then one-qubit virtual reads with Clifford HMR repair.
The word is restored and all temporary qubits are cleared.
"""
from fractions import Fraction
import kickmix as km

def phase_fused(b,reg,flags,base_exponent,sign=1):
    reg=list(reg);flags=list(flags);ext=b.alloc_qubits(3);word=reg+list(ext)
    stages=[];n=len(reg)
    for f,d in zip(flags[:2],(1,2)):
        stage=[]
        for i in reversed(range(n)):
            a,c=word[i],word[i+d];zero=i+d>=n
            if zero:b.init_and(f,a,c);b.cx(c,a)
            else:b.cswap(f,a,c)
            stage.append((f,a,c,zero))
        stages.append(stage);n+=d
    tmp=b.alloc_qubits(1)[0];m=b.alloc_bits(1)[0]
    for j in range(len(word)+8):
        exponent=base_exponent+j
        if exponent>=0:continue
        terms=[];direct=word[j] if 0<=j<len(word) else None
        if direct is not None:b.cx(direct,tmp)
        for f,d in zip(flags[2:],(4,8)):
            inputs=[word[k] for k in (j,j-d) if 0<=k<len(word)]
            if not inputs:continue
            if len(inputs)==2:b.cx(inputs[0],inputs[1])
            b.ccx(f,inputs[-1],tmp)
            if len(inputs)==2:b.cx(inputs[0],inputs[1])
            terms.append((f,inputs))
        b.z_pow(tmp,sign*Fraction(2)**(exponent+1));b.hmr(tmp,m)
        b.push_condition(m)
        if direct is not None:b.z(direct)
        for f,inputs in terms:
            for q in inputs:b.cz(f,q)
        b.pop_condition()
    b.free(tmp);b.free(m)
    for stage in reversed(stages):
        for f,a,c,zero in reversed(stage):
            if zero:b.cx(c,a);b.del_and(f,a,c)
            else:b.cswap(f,a,c)
    b.free(ext)

def normalize(b,x):
    """Leading-zero pair ladder and final parity carried in x[21]."""
    flags=b.alloc_qubits(4)
    b.x(x[2:22]);prefix=b.alloc_qubits(19)
    b.x(prefix[0]);b.cx(x[20],prefix[0]);b.cx(x[21],prefix[0])
    for i in range(1,19):b.init_and(prefix[i-1],x[20-i],prefix[i])
    for n in range(1,11):
        q=prefix[2*(n-1)]
        for j in range(4):
            if n%(1<<j)==0:b.cx(q,flags[j])
    for i in reversed(range(1,19)):b.del_and(prefix[i-1],x[20-i],prefix[i])
    b.cx(x[21],prefix[0]);b.cx(x[20],prefix[0]);b.x(prefix[0]);b.free(prefix);b.x(x[2:22])
    for j,d in reversed(list(enumerate((2,4,8,16)))):
        for i in reversed(range(22-d)):b.cswap(flags[j],x[i],x[i+d])
    b.x(x[21]);b.left_rotate(x[:21],1,control=x[21]);b.cx(x[21],x[0])
    return flags

def unnormalize(b,x,flags):
    b.cx(x[21],x[0]);b.right_rotate(x[:21],1,control=x[21]);b.x(x[21])
    for j,d in enumerate((2,4,8,16)):
        for i in range(22-d):b.cswap(flags[j],x[i],x[i+d])
    ms=b.alloc_bits(4)
    for q,m in zip(flags,ms):b.hmr(q,m)
    b.free(flags)
    b.x(x[2:22]);prefix=b.alloc_qubits(19)
    b.x(prefix[0]);b.cx(x[20],prefix[0]);b.cx(x[21],prefix[0])
    for i in range(1,19):b.init_and(prefix[i-1],x[20-i],prefix[i])
    for n in range(1,11):
        q=prefix[2*(n-1)]
        for j in range(4):
            if n%(1<<j)==0:
                b.push_condition(ms[j]);b.z(q);b.pop_condition()
    for i in reversed(range(1,19)):b.del_and(prefix[i-1],x[20-i],prefix[i])
    b.cx(x[21],prefix[0]);b.cx(x[20],prefix[0]);b.x(prefix[0]);b.free(prefix);b.x(x[2:22]);b.free(ms)
