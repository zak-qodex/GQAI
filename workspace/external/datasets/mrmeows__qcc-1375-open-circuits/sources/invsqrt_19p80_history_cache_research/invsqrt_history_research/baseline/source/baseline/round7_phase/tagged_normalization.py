#!/usr/bin/env python3
"""Exact address-preserving23-wire normalized input encoding component.

This is a normalization/untag component, not a complete invsqrt submission.
The coefficient address remains clean at the packed checkpoint. A one-hot
exponent marker occupies known-zero residual bits, plus F=[e>0]. The decoder
uses nine prefix ANDs. All decoder HMR repairs share one cubic monomial.
"""
from pathlib import Path
import argparse,hashlib,itertools,json,re,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path[:0]=[str(ROOT/d)for d in('round6_root','radical_norm','radical_phase','official/kickmix')]
import phase_cone as P
import borrow_allocator as B
import address_quadratic as A
import kickmix as km

def pack_bits(v):return int.from_bytes(np.packbits(v.astype(np.uint8),bitorder='little').tobytes(),'little')

def states(lines,points):
 xs=np.arange(1,P.N+1,dtype=np.uint32);q=[0]*(max(P.qs('\n'.join(lines)))+1)
 for i in range(22):q[i]=pack_bits((xs>>i)&1)
 stack=[];out={}
 for i,line in enumerate(lines[:max(points)]):
  if i in points:assert not stack;out[i]=q.copy()
  if line.startswith('PUSH_CONDITION'):stack.append(q.copy())
  elif line.startswith('POP_CONDITION'):assert q==stack.pop()
  else:P.basis_step(q,line)
 out[max(points)]=q.copy();return out

def apply(q,gates):
 for l in gates:P.basis_step(q,l)
 return q

def reflection(flags,before,axis):
 q=before.copy();out=[];axes=[axis]
 for w in (1,2,4,8,16):axes.append(axes[-1]+w)
 for j in range(6):
  c=flags[0]if j==0 else flags[-1]if j==5 else flags[j]
  toggle=flags[j-1]if 0<j<5 else None
  if toggle is not None:out.append(f'CX q{toggle} q{c}');P.basis_step(q,out[-1])
  for a in range(22):
   b=(axes[j]-a)%22
   if a>=b:continue
   diff=q[a]^q[b];delta=q[c]&diff
   if not delta:continue
   if delta==diff:gs=[f'SWAP q{a} q{b}']
   elif delta==q[c]:gs=[f'CX q{c} q{a}',f'CX q{c} q{b}']
   else:gs=[f'CSWAP q{c} q{a} q{b}']
   out+=gs;apply(q,gs)
  if toggle is not None:out.append(f'CX q{toggle} q{c}');P.basis_step(q,out[-1])
 return out,q

def insert_marker(highstart):
 # Before the variable rotation, bit20-p rotates to2e-2. For e>=8,
 # bit(highstart+6-p) rotates to highstart+2*(e-8).
 h=highstart+6
 return ['CX q44 q22','CX q22 q20','CCX q22 q45 q46',
  'CX q46 q20','CX q46 q19','HMR q46 b500','CZ q22 q45 if b500','CX q44 q22',
  f'CX q44 q{h}','CCX q44 q45 q46',f'CX q46 q{h}',f'CX q46 q{h-1}',
  'HMR q46 b501','CZ q44 q45 if b501']

def phase_proof(lines,nq):
 xs=np.arange(1,P.N+1,dtype=np.uint32);q=[0]*nq
 for j in range(22):q[j]=pack_bits((xs>>j)&1)
 bits={};phase={};serial=0;hmrs=0
 def add_phase(symbols,value):
  for sym in symbols:phase[sym]=phase.get(sym,0)^value
 for l in lines:
  op=l.split()[0];w=P.qs(l);bs=list(map(int,P.BRE.findall(l)))
  if op=='HMR':
   assert ' if 'not in l;serial+=1;hmrs+=1;bits[bs[0]]={serial};add_phase({serial},q[w[0]]);P.basis_step(q,l)
  elif op=='BIT_INVERT':
   bits.setdefault(bs[0],set());bits[bs[0]]=bits[bs[0]]^(bits[bs[1]]if len(bs)>1 else{0})
  elif op in('Z','CZ','CCZ','NEG'):
   value=P.MASK
   for v in w:value&=q[v]
   add_phase(bits[bs[0]]if bs else{0},value)
  else:
   assert ' if 'not in l and op not in('PUSH_CONDITION','POP_CONDITION'),l
   P.basis_step(q,l)
 assert not any(phase.values()),[(s,v.bit_count())for s,v in phase.items()if v]
 return q,dict(full_domain_inputs=P.N,independent_measurements=hmrs,
  all_measurement_phase_coefficients_zero=True,all_measurements_unconditional=True,
  classical_conditions_used_only_by_diagonal_phase_gates=True)

def decoder(positions,stream=False):
 order=sorted(range(1,11),key=lambda e:positions[e]);loc=[positions[e]for e in order]
 pref=[22]+list(range(23,32));out=[];measurement_bits=list(range(520,530))
 if stream:
  current,nxt=22,23;previous=0
  for i,(e,bit)in enumerate(zip(order,loc)):
   for j,flag in enumerate(range(41,45)):
    if(e^previous)>>j&1:out.append(f'CX q{current} q{flag}')
   previous=e
   if i+1<len(order):out += [f'X q{bit}',f'CCX q{current} q{bit} q{nxt}',f'X q{bit}']
   out.append(f'CX q{current} q{bit}')
   if i+1<len(order):out.append(f'CX q{nxt} q{bit}')
   out.append(f'HMR q{current} b{measurement_bits[i]}');current,nxt=nxt,current
 else:
  for i,bit in enumerate(loc[:-1]):out += [f'X q{bit}',f'CCX q{pref[i]} q{bit} q{pref[i+1]}',f'X q{bit}']
  for j,flag in enumerate(range(41,45)):
   previous=0
   for i,e in enumerate(order):
    v=(e>>j)&1
    if v^previous:out.append(f'CX q{pref[i]} q{flag}')
    previous=v
  for i,bit in enumerate(loc):
   out.append(f'CX q{pref[i]} q{bit}')
   if i+1<len(pref):out.append(f'CX q{pref[i+1]} q{bit}')
 # All old exponent HMRs are repaired once the clean flags exist again.
 out += [f'Z q{flag} if b{510+j}'for j,flag in enumerate(range(41,45))]
 if not stream:out += [f'HMR q{wire} b{bit}'for wire,bit in zip(pref,measurement_bits)]
 terms=[()]+[(i,)for i in range(4)]+list(itertools.combinations(range(4),2))+[(0,1,2)]
 truth=lambda term:sum(int(all(e>>j&1 for j in term))<<e for e in range(11))
 basis={}
 for i,t in enumerate(terms):A.add(basis,truth(t),1<<i)
 assert len(basis)==11
 cubics=[];repairs=[]
 for i,bit in enumerate(measurement_bits):
  goal=sum(1<<e for e in order[i:]);rem,comb=A.reduce(basis,goal);assert not rem
  selected=[]
  for k,t in enumerate(terms):
   if not(comb>>k&1):continue
   selected.append(t)
   if len(t)==3:cubics.append(bit);continue
   op=['NEG','Z','CZ'][len(t)];out.append(op+(' '+' '.join(f'q{41+j}'for j in t)if t else'')+f' if b{bit}')
  repairs.append(dict(measurement=bit,exponents=order[i:],terms=selected))
 if cubics:
  pivot=cubics[0];frame=[f'BIT_INVERT b{pivot} if b{bit}'for bit in cubics[1:]]
  out+=frame+[f'CCZ q41 q42 q43 if b{pivot}']+list(reversed(frame))
 return out,dict(marker_order=order,marker_positions=loc,prefix_and_toffolis=9,
  streaming_prefixes=stream,prefix_wire_slots=2 if stream else 10,
  cubic_measurement_parity=cubics,conditional_cubic_mean=.5 if cubics else 0,
  prefix_phase_repairs=repairs)

def parked_decoder(positions):
 """Consume markers before writing the original q0/q1/q2 parked flags."""
 assert positions[1]==0 and positions[2]==2 and positions[8]==5
 order=sorted(range(1,11),key=lambda e:positions[e]);loc=[positions[e]for e in order]
 code=lambda e:(e&1,int(e>=8),(e>>1)&1,int(e>=4))
 destinations=[41,0,1,2];out=[];measured=[];previous=(0,0,0,0)
 current,nxt=22,23
 for i,(e,bit)in enumerate(zip(order,loc)):
  now=code(e)
  for wire,old,new in zip(destinations,previous,now):
   if old^new:
    assert wire not in loc[i:],'A parked flag would corrupt an unconsumed marker'
    out.append(f'CX q{current} q{wire}')
  previous=now
  if i+1<len(order):out += [f'X q{bit}',f'CCX q{current} q{bit} q{nxt}',f'X q{bit}']
  out.append(f'CX q{current} q{bit}')
  if i+1<len(order):out.append(f'CX q{nxt} q{bit}')
  if i==1:
   assert current==22 # This is P1=[e>=2], retained as the original clean flag.
   current,nxt=23,24
  else:
   measurement=520+i;out.append(f'HMR q{current} b{measurement}');measured.append((i,measurement))
   if i==0:
    out.append('SWAP q22 q23');current,nxt=22,23
   else:current,nxt=nxt,current
 # Repair the four old exponent measurements using the parked representation.
 out += ['Z q41 if b510','CZ q22 q1 if b511','CZ q22 q2 if b512',
         'CZ q22 q0 if b512','CZ q22 q0 if b513']
 # Eight free quadratic functions and two cubic functions span all ten
 # nonzero-exponent indicators, while vanishing on arbitrary e=0 residuals.
 terms=[(22,),(41,),(22,41),(22,0),(22,1),(22,2),(41,0),(41,1),(22,0,1),(41,1,2)]
 def truth(term):
  result=0
  for e in range(11):
   values={22:int(e>=2),41:e&1,0:int(e>=8),1:(e>>1)&1,2:int(e>=4)}
   if all(values[w]for w in term):result|=1<<e
  return result
 basis={}
 for i,t in enumerate(terms):A.add(basis,truth(t),1<<i)
 assert len(basis)==10
 cubic={};repairs=[]
 for i,bit in measured:
  goal=sum(1<<e for e in order[i:]);rem,comb=A.reduce(basis,goal);assert not rem
  selected=[]
  for k,t in enumerate(terms):
   if not(comb>>k&1):continue
   selected.append(t)
   if len(t)==3:cubic.setdefault(t,[]).append(bit)
   else:out.append(('Z'if len(t)==1 else'CZ')+' '+' '.join(f'q{w}'for w in t)+f' if b{bit}')
  repairs.append(dict(measurement=bit,exponents=order[i:],terms=selected))
 for term,bits in cubic.items():
  pivot=bits[0];frame=[f'BIT_INVERT b{pivot} if b{b}'for b in bits[1:]]
  out+=frame+['CCZ '+' '.join(f'q{w}'for w in term)+f' if b{pivot}']+list(reversed(frame))
 return out,dict(marker_order=order,marker_positions=loc,prefix_and_toffolis=9,
  streaming_prefixes=True,transient_prefix_wire_slots=2,retained_prefix_is_e_ge2=True,
  original_low_bit_parked_flags=True,all_marker_writes_after_their_last_prefix_read=True,
  conditional_cubic_count=len(cubic),conditional_cubic_mean=.5*len(cubic),
  cubic_measurement_parities=[dict(wires=t,bits=b)for t,b in cubic.items()],
  prefix_phase_repairs=repairs)

def main():
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument('--input',type=Path,default=ROOT/'round7_arithmetic/overlap63_joint17.kmx')
 ap.add_argument('--output',type=Path,default=ROOT/'round7_phase/tagged_norm23')
 ap.add_argument('--probe-axes',action='store_true')
 ap.add_argument('--axis',type=int,default=5);ap.add_argument('--high-start',type=int,default=7)
 ap.add_argument('--stream-decoder',action='store_true');ap.add_argument('--parked-output',action='store_true');a=ap.parse_args()
 source=a.input.read_text();ls=source.splitlines();shift_start=next(i for i,l in enumerate(ls)if l.startswith('CSWAP '))
 old_end=ls.index('HMR q45 b317',shift_start)+2
 xs=np.arange(1,P.N+1,dtype=np.uint32);s=(22-np.frexp(xs)[1]).astype(np.uint32);e=s//2;p=s&1
 v=xs<<s;m=v&((1<<21)-1);address=((m>>14)&127)|(p<<7)
 expected=[pack_bits(((m|(p<<21))>>j)&1)for j in range(22)]
 original=states(ls,[old_end,253]);assert original[old_end][:22]==expected
 lookup=original[253]
 flag_tests={
  'q41_is_e_bit0':lookup[41]==pack_bits(e&1),
  'q22_is_e_ge2':lookup[22]==pack_bits(e>=2),
  'q0_is_m0_xor_e_ge8':lookup[0]==pack_bits((m&1)^(e>=8)),
  'q1_is_m1_xor_e_bit1':lookup[1]==pack_bits(((m>>1)&1)^((e>>1)&1)),
  'q2_is_m2_xor_e_ge4':lookup[2]==pack_bits(((m>>2)&1)^(e>=4)),
  'q21_is_normalization_parity':lookup[21]==pack_bits(p)}
 assert all(flag_tests.values())
 counts=np.bincount(address,minlength=256);max_count=int(counts.max())
 fulltag=v.copy();sel=s>0;fulltag[sel]|=np.left_shift(np.uint32(1),s[sel]-1);fulltag[~sel]^=np.uint32(1<<21)
 assert np.unique(fulltag).size==P.N
 audit=dict(source_sha256=hashlib.sha256(source.encode()).hexdigest(),lookup_start=253,
  non_pool_wires=list(range(22))+[22,41],non_pool_live=24,full_domain_flags=flag_tests,
  maximum_legal_inputs_per_coefficient_address=max_count,
  addresses_attaining_maximum=np.flatnonzero(counts==max_count).tolist(),
  minimum_non_pool_qubits_with_clean8bit_address=8+(max_count-1).bit_length(),
  full22bit_tag_is_injective=True,full_tag_marker_changes_address_for_inputs=int((s>=15).sum()),
  full_tag_requires_decoding_address_parity=True)
 prefix=ls[:shift_start];at=prefix.index('HMR q22 b0');assert prefix[at+1]=='CZ q21 q20 if b0'
 prefix=prefix[:at]+prefix[at+2:]
 initial=[0]*47
 for j in range(22):initial[j]=pack_bits((xs>>j)&1)
 base=apply(initial.copy(),prefix);assert base[22]==pack_bits(e>0)
 choices=[];best=None
 axes=range(22)if a.probe_axes else[a.axis]
 highstarts=[1,3,5,7,9]if a.probe_axes else[a.high_start]
 for hs in highstarts:
  insertion=insert_marker(hs);marked=apply(base.copy(),insertion)
  positions=[0]+[2*k-2 for k in range(1,8)]+[hs,hs+2,hs+4]
  tagged=m.copy();tagged[e>0]|=np.left_shift(np.uint32(1),np.take(positions,e[e>0]).astype(np.uint32))
  packed_value=tagged|(p<<21)|((e>0).astype(np.uint32)<<22)
  assert np.unique(packed_value).size==P.N
  for axis in axes:
   net,normalized=reflection([45,41,42,43,44],marked,axis)
   want_full=(tagged|(1<<21))
   assert normalized[:22]==[pack_bits((want_full>>j)&1)for j in range(22)],(hs,axis)
   cost=sum(l.startswith('CSWAP ')for l in net)
   rec=dict(high_marker_start=hs,axis=axis,controlled_swaps=cost,ops=len(net))
   choices.append(rec)
   if best is None or(cost,len(net))<best[0]:best=((cost,len(net)),insertion,net,positions,rec)
 _,insertion,net,positions,choice=best
 close=['X q21','CX q45 q21','HMR q45 b502','Z q21 if b502']
 erase=[f'HMR q{flag} b{510+j}'for j,flag in enumerate(range(41,45))]
 pack=prefix+insertion+net+close+erase
 packed=apply(initial.copy(),pack)
 assert [j for j,vv in enumerate(packed)if vv]==list(range(23))
 assert all(packed[j]==expected[j]for j in range(14,22))
 unpack,dmeta=parked_decoder(positions)if a.parked_output else decoder(positions,a.stream_decoder);out=pack+unpack
 final,phase=phase_proof(out,47);assert final==original[253 if a.parked_output else old_end][:47]
 text='\n'.join(out)+'\n';a.output.with_suffix('.kmx').write_text(text);c=km.Circuit(text);c.to_file(a.output.with_suffix('.kmb'),format='kmb');stats=c.operation_statistics()
 baseline_prefix_t=sum(l.split()[0]in('CCX','CSWAP','CCZ')for l in ls[:old_end])
 total_mean=stats.num_toffoli_like-dmeta['conditional_cubic_mean']
 baseline_bridge=1 if a.parked_output else 4
 audit.update(status='EXACT_FULL_DOMAIN_COMPONENT_PASS',whole_submission=False,official_verifier=False,
  component_output=('Exact original parked lookup-entry representation'if a.parked_output else'Exact clean normalized input plus four exponent flags'),packed_checkpoint=len(pack),
  decoder_peak_live_without_coefficients=max(B.live_count(out)[len(pack):]),
  packed_live_qubits=23,packed_clean_coefficient_address=True,packed_encoding_injective=True,
  lookup_only_qubit_saving=1,global_peak_reduction_demonstrated=False,
  marker_positions_by_exponent=positions,reflection_choice=choice,reflection_choices=choices,
  decoder=dmeta,phase_proof=phase,Q=c.num_qubits,static_toffolis=stats.num_toffoli_like,
  expected_mean_toffolis=total_mean,T=stats.num_t_like,fine=stats.num_z_pow(min_clifford_hierarchy_level=4),
  original_clean_normalization_prefix_toffolis=baseline_prefix_t,
  existing_lookup_park_and_unpark_toffolis=4,
  existing_bridge_to_selected_output_toffolis=baseline_bridge,
  extra_mean_vs_existing_normalization_and_flag_bridge=total_mean-baseline_prefix_t-baseline_bridge,
  cost_scope=('Forward clean normalization -> packed lookup gap -> original parked output; the old3-Toffoli unpark bridge remains.'if a.parked_output else'Forward clean normalization -> packed lookup gap -> clean normalized output; the final inverse normalization is unchanged.'),
  output_sha256=hashlib.sha256(text.encode()).hexdigest(),
  kmb_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest())
 a.output.with_suffix('.proof.json').write_text(json.dumps(audit,indent=2)+'\n')
 print(json.dumps({k:v for k,v in audit.items()if k not in('reflection_choices','decoder')},indent=2),flush=True)
if __name__=='__main__':main()
