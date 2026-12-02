#!/usr/bin/env python3
"""Balanced23-wire normalization prefix with exact phase-correct decoding.

This emitter is a component. Its fresh temporary wire names must be remapped
around a real coefficient lookup. The two helper functions below accept that
mapping, and the returned clean flags match the original high-phase interface.
"""
from pathlib import Path
import argparse,hashlib,json,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path.insert(0,str(ROOT/'round7_phase'))
from tagged_normalization import P,B,km,states,pack_bits,phase_proof

def make_prefix(source,*,retain_g=True,bit_base=None):
 lines=source.splitlines();shift=next(i for i,l in enumerate(lines)if l.startswith('CSWAP '))
 end=lines.index('HMR q45 b317',shift)+2
 assert lines[end-1]=='Z q21 if b317'
 assert lines[end:253][-1]=='CZ q22 q2 if b328'
 if bit_base is None:bit_base=1+max(map(int,P.BRE.findall(source)))
 bits=dict(g_encoder=bit_base,old_exponent=list(range(bit_base+1,bit_base+5)),
  decode_or=bit_base+5,old_F=bit_base+6,zero_transfer=bit_base+7,g_unpark=bit_base+8)
 prefix=lines[:end];removed=[]
 for wire,fix in[(22,'CZ q21 q20 if b0')]+([(24,'CZ q23 q18 if b0')]if retain_g else[]):
  i=prefix.index(f'HMR q{wire} b0');assert prefix[i+1]==fix
  assert P.next_write_before_read(prefix,i+2,'0')
  removed.append(dict(wire=wire,index=i,old_gates=prefix[i:i+2]));prefix=prefix[:i]+prefix[i+2:]
 # q43 temporarily holds h=b2 XORb3. The low four mantissa bits are
 # zero whenever G=1, so q2 can hold b0*G without changing e=0/1 data.
 encode=['CX q44 q43']
 if not retain_g:encode+=['CX q42 q24','CX q43 q24','CCX q42 q43 q24']
 encode+=['CX q42 q0','CX q43 q1','CCX q41 q24 q2','CX q44 q3',
  f'HMR q24 b{bits["g_encoder"]}',f'Z q42 if b{bits["g_encoder"]}',
  f'Z q43 if b{bits["g_encoder"]}',f'CZ q42 q43 if b{bits["g_encoder"]}',
  'CX q44 q43']
 encode += [f'HMR q{wire} b{bit}'for wire,bit in zip(range(41,45),bits['old_exponent'])]
 return prefix+encode,bits,dict(original_normalization_end=end,original_lookup_start=253,
  replace_original_prefix_range=[0,253],retained_G=retain_g,removed_hmr_pairs=removed,
  old_clean_normalization_toffolis=sum(l.split()[0]in('CCX','CSWAP','CCZ')for l in lines[:end]),
  encoder_toffolis=1 if retain_g else 2,
  packed_functions={'F':22,'low_markers':{'q0':'m0 XOR b1','q1':'m1 XOR (b2 XOR b3)',
   'q2':'m2 XOR (b0 AND G)','q3':'m3 XOR b3'},'clean_address':list(range(14,22))},
  bits=bits)

def decode_gates(bits,*,F=22,or_temp=24,g_work=23,b0_out=41,g_out=22):
 """Three-Toffoli decoder to G,b0 plus markers in data positions0,1,3.

 or_temp and g_work must be initially zero and distinct from all live data.
 b0_out is initially zero. g_out is the just-erased F slot. This uses one
 zero-wire HMR solely to terminate the transferred g_work lifetime.
 """
 assert len({F,or_temp,g_work,b0_out})==4 and g_out==F
 mo,mf,mz=bits['decode_or'],bits['old_F'],bits['zero_transfer']
 return [f'CX q0 q{or_temp}',f'CX q1 q{or_temp}',f'CCX q0 q1 q{or_temp}',
  f'CCX q{F} q{or_temp} q{g_work}',f'HMR q{or_temp} b{mo}',
  f'Z q0 if b{mo}',f'Z q1 if b{mo}',f'CZ q0 q1 if b{mo}',
  f'CX q{F} q{b0_out}',f'CX q{g_work} q{b0_out}',f'CSWAP q{g_work} q2 q{b0_out}',
  f'HMR q{F} b{mf}',f'Z q{g_work} if b{mf}',f'Z q{b0_out} if b{mf}',
  f'CZ q{g_work} q{b0_out} if b{mf}',f'SWAP q{g_work} q{g_out}',f'HMR q{g_work} b{mz}']

def old_exponent_repair(bits,flags):
 return [f'Z q{q} if b{b}'for q,b in zip(flags,bits['old_exponent'])]

def unpark_gates(bits,*,g=22,b0=41,b1=42,h=44,b2=43):
 """Three products; use b1=20,h=21,b2=22 for the original native interface.

 The b2 slot may equal g, because g is HMR-erased before b2 is created.
 At exit h contains b3, so output exponent flags are [b0,b1,b2,h].
 """
 assert len({g,b0,b1,h})==4 and b2 not in{b0,b1,h}
 mg=bits['g_unpark']
 out=[f'CCX q{g} q0 q{b1}',f'CCX q{g} q1 q{h}',f'HMR q{g} b{mg}',
  f'Z q{b1} if b{mg}',f'Z q{h} if b{mg}',f'CZ q{b1} q{h} if b{mg}',
  f'CX q{b1} q0',f'CX q{h} q1','X q3',f'CCX q{h} q3 q{b2}',
  'X q3',f'CX q{b2} q{h}',f'CX q{h} q3']
 return out+old_exponent_repair(bits,[b0,b1,b2,h])

def parked_repair(bits,*,g=22,b0=41):
 b=bits['old_exponent']
 return [f'Z q{b0} if b{b[0]}',f'CZ q{g} q0 if b{b[1]}',
  f'CZ q{g} q1 if b{b[2]}',f'CZ q{g} q3 if b{b[2]}',f'CZ q{g} q3 if b{b[3]}']

def main():
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument('--input',type=Path,default=ROOT/'round7_arithmetic/overlap63_joint17.kmx')
 ap.add_argument('--output',type=Path,default=ROOT/'round7_phase/balanced_norm23')
 ap.add_argument('--recompute-g',action='store_true');ap.add_argument('--parked-output',action='store_true')
 ap.add_argument('--bit-base',type=int);a=ap.parse_args()
 source=a.input.read_text();ls=source.splitlines();pack,bits,interface=make_prefix(source,retain_g=not a.recompute_g,bit_base=a.bit_base)
 before=states(ls,[interface['original_normalization_end']])[interface['original_normalization_end']][:47]
 xs=np.arange(1,P.N+1,dtype=np.uint32);s=(22-np.frexp(xs)[1]).astype(np.uint32);e=s//2;p=s&1;m=(xs<<s)&((1<<21)-1)
 expected=before.copy();expected[22]=pack_bits(e>0)
 for q in range(41,45):expected[q]=0
 expected[0]^=pack_bits((e>>1)&1);expected[1]^=pack_bits(e>=4)
 expected[2]^=pack_bits((e&1)&(e>=2));expected[3]^=pack_bits(e>=8)
 q=states(pack,[len(pack)])[len(pack)];q=q+[0]*(47-len(q));assert q==expected
 assert [w for w,v in enumerate(q)if v]==list(range(23))
 packed_word=m|(p<<21)|((e>0).astype(np.uint32)<<22)
 packed_word^=((e>>1)&1)|((e>=4).astype(np.uint32)<<1)|(((e&1)&(e>=2))<<2)|((e>=8).astype(np.uint32)<<3)
 assert np.unique(packed_word).size==P.N
 decode=decode_gates(bits)
 bridge=parked_repair(bits)if a.parked_output else unpark_gates(bits)
 out=pack+decode+bridge;final,phase=phase_proof(out,47)
 if a.parked_output:
  want=before.copy();want[22]=pack_bits(e>=2)
  for w in(42,43,44):want[w]=0
  want[0]^=pack_bits((e>>1)&1);want[1]^=pack_bits(e>=4);want[3]^=pack_bits(e>=8)
 else:want=before
 assert final==want
 text='\n'.join(out)+'\n';a.output.with_suffix('.kmx').write_text(text);c=km.Circuit(text);c.to_file(a.output.with_suffix('.kmb'),format='kmb');st=c.operation_statistics()
 proof=dict(status='EXACT_FULL_DOMAIN_COMPONENT_PASS',source_sha256=hashlib.sha256(source.encode()).hexdigest(),
  full_domain_inputs=P.N,whole_submission=False,official_verifier=False,interface=interface,
  packed_checkpoint=len(pack),decode_end=len(pack)+len(decode),packed_live_qubits=23,
  packed_encoding_injective=True,packed_clean_address_exact=True,phase_proof=phase,
  component_output='Balanced parked layout'if a.parked_output else'Original clean normalized word and exponent flags',
  decoder_peak_without_coefficients=max(B.live_count(out)[len(pack):len(pack)+len(decode)]),
  complete_bridge_peak_without_coefficients=max(B.live_count(out)[len(pack):]),
  Q=c.num_qubits,static_toffolis=st.num_toffoli_like,expected_mean_toffolis=st.num_toffoli_like,
  T=st.num_t_like,fine=st.num_z_pow(min_clifford_hierarchy_level=4),
  normalization_toffolis=interface['old_clean_normalization_toffolis'],encoder_toffolis=interface['encoder_toffolis'],
  decoder_toffolis=3,unpark_toffolis=0 if a.parked_output else 3,
  all_measurement_repairs_clifford=True,no_additional_fine_angles=True,
  output_sha256=hashlib.sha256(text.encode()).hexdigest(),kmb_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest())
 a.output.with_suffix('.proof.json').write_text(json.dumps(proof,indent=2)+'\n')
 print(json.dumps(proof,indent=2),flush=True)
if __name__=='__main__':main()
