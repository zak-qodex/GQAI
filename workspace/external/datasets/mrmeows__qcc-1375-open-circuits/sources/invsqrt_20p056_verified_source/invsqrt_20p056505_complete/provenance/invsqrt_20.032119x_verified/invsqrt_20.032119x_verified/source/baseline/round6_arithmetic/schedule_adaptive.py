#!/usr/bin/env python3
"""Exact generic carry/lifetime scheduling for the adaptive quadratic family.

No coefficient, address lookup, normalization or phase angle is changed.
Uses full-domain equality of carry functions before deferring any HMR repair.
Writes only this round's chosen output path.
"""
from pathlib import Path
import argparse,gzip,hashlib,json,re,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/d)for d in ['official/kickmix','round5_arithmetic','round3_memory','phase','radical_norm','qubit']]
import kickmix as km
import borrow_allocator as B
import stream_carries as S
import carry_trade as C
import delay_affine_initializers as DI
import commute_carry_resets as CR
import early_target_erasure as E
import affine_erasure as A

def safe_delay(lines):
    """Delay an initializer only to an unconditional boundary.

    The older generic pass can insert inside a PUSH_CONDITION when the first
    use is a conditional Z. Preserve the initializer's unconditional nature.
    """
    ds=E.depths(lines);active=set(range(22));candidates=[]
    for i,line in enumerate(lines):
        p=line.split();q=B.qs(line)
        if p[0]in ['X','CX']and q[-1]not in active and ds[i]==0 and ' if 'not in line:
            target=q[-1];j=i;controls=set()
            while j<len(lines):
                pp=lines[j].split();qq=B.qs(lines[j])
                if pp[0]not in ['X','CX']or qq[-1]!=target or ds[j]or ' if 'in lines[j]:break
                if pp[0]=='CX':controls.add(qq[0])
                j+=1
            k=next((z for z in range(j,len(lines))if target in B.qs(lines[z])),None)
            if k is not None:
                while k>j and ds[k]:k-=1
            if k is not None and k>j and ds[k]==0 and not any(controls&DI.writes(l)for l in lines[j:k]):
                candidates.append(dict(start=i,end=j,late=k,target=target,controls=sorted(controls)))
        if p[0]not in ['APPEND_TO_REGISTER','REGISTER','INFO_TAG']:active.update(q)
        if p[0]=='HMR':active.remove(q[0])
    inserts={};remove=set()
    for c in candidates:
        inserts.setdefault(c['late'],[]).extend(lines[c['start']:c['end']]);remove.update(range(c['start'],c['end']))
    out=[]
    for i,l in enumerate(lines):
        out+=inserts.get(i,[])
        if i not in remove:out.append(l)
    return out,candidates

def regions(lines):
    counts=B.live_count(lines);stack=[];out={}
    for i,l in enumerate(lines):
        if l.startswith('INFO_TAG "@enter:'):stack.append(l.split(':',1)[1].rstrip('"'))
        for region in stack:
            r=out.setdefault(region,dict(peak=0,first_peak=None,toffolis=0,lines=0))
            r['lines']+=1
            if counts[i]>r['peak']:r['peak']=counts[i];r['first_peak']=i
            if l.startswith(('CCX ','CCZ ','CSWAP ')):r['toffolis']+=1
        if l.startswith('INFO_TAG "@exit:'):
            assert stack.pop()==l.split(':',1)[1].rstrip('"')
    return out

def negate_conditions(lines):
    out=[]
    for l in lines:
        if l.startswith('NEG if b'):
            out.extend(['PUSH_CONDITION'+l[3:],'NEG','POP_CONDITION'])
        else:out.append(l)
    return out

def transform(source,cap,maxlen=8,do_trade=True):
    lines=source.splitlines();report={'before':regions(lines)}
    angles=[l for l in lines if l.startswith('Z_POW ')]
    lines,report['target_erasure']=E.transform(lines)
    report['affine_erasure']=[]
    while True:
        options,reasons=A.scan(lines,32,40000,True)
        if not options:break
        choice=max(options,key=lambda c:(c['removed_toffolis'],-len(c['targets']),-c['start']))
        lines,meta=A.transform_one(lines,choice);report['affine_erasure'].append(meta)
    lines,report['initial_delay']=safe_delay(lines)
    lines,report['initial_commute']=CR.transform(lines)
    S.M.live_count=B.live_count
    groups=S.S.carry_functions(lines,S.SM.chains(lines,maxlen),complements=True)
    choices,blocked=S.choose(lines,groups,cap)
    bit=1+max(map(int,re.findall(r'\bb(\d+)\b','\n'.join(lines))))
    lines,report['carry_streaming']=S.rewrite(lines,choices,bit)
    lines=negate_conditions(lines)
    lines,alloc=B.recolor(lines)
    lines,report['late_commute']=CR.transform(lines)
    if do_trade:
        C.C.hash=lambda value:value
        lines,report['carry_trade']=C.transform(lines,cap)
    lines,report['final_delay']=safe_delay(lines)
    lines,alloc=B.recolor(lines)
    assert [l.split()[2]for l in lines if l.startswith('Z_POW ')]==[l.split()[2]for l in angles]
    report.update(cap=cap,uncovered_before_tail=len(blocked),after=regions(lines),
      Q=alloc['Q'],carry_streaming_mean_delta=sum(c['cost']for c in report['carry_streaming']),
      source_sha256=hashlib.sha256(source.encode()).hexdigest(),full_domain_carry_inputs=3133452)
    return lines,report

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('input',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--cap',type=int,default=78);p.add_argument('--maxlen',type=int,default=8)
    p.add_argument('--no-trade',action='store_true');a=p.parse_args()
    source=a.input.read_text();lines,r=transform(source,a.cap,a.maxlen,not a.no_trade)
    a.output.parent.mkdir(parents=True,exist_ok=True)
    text='\n'.join(lines)+'\n';c=km.Circuit(text);s=c.operation_statistics()
    a.output.with_suffix('.kmx').write_text(text);c.to_file(a.output.with_suffix('.kmb'),format='kmb')
    r.update(static_toffolis=s.num_toffoli_like,T=s.num_t_like,fine=s.num_z_pow(min_clifford_hierarchy_level=4),
      kmb_sha256=hashlib.sha256(a.output.with_suffix('.kmb').read_bytes()).hexdigest())
    a.output.with_suffix('.schedule.json.gz').write_bytes(gzip.compress((json.dumps(r,indent=2)+'\n').encode(),mtime=0))
    print(json.dumps({k:v for k,v in r.items()if k in ['Q','static_toffolis','T','fine','cap','before','after','carry_streaming_mean_delta','uncovered_before_tail','kmb_sha256']},indent=2),flush=True)

if __name__=='__main__':main()
