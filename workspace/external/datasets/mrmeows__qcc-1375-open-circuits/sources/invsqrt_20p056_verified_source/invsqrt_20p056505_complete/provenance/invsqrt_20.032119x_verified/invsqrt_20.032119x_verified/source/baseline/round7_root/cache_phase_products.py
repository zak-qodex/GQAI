#!/usr/bin/env python3
"""Cache repeated ANDs whose first use can be a CCZ as well as a CCX.

Each selected product is proved over every legal input. All nested scopes
are basis-closed. A fresh X-basis measurement has a free quadratic repair
in the same common scope in which the cached product was prepared.
"""
from pathlib import Path
from collections import defaultdict
import argparse, copy, hashlib, json, sys, time
ROOT=Path(__file__).resolve().parents[1]
sys.dont_write_bytecode=True
sys.path.insert(0,str(ROOT/'round7_phase'))
import cross_context_cache as C
P,B,km=C.P,C.B,C.km


def analyze(lines):
    n=max(P.qs('\n'.join(lines)))+1
    q=C.initial(n);initial=q.copy();groups=defaultdict(list)
    stack=[];contexts=[];matching={}
    for i,line in enumerate(lines):
        context=tuple(s[0] for s in stack);contexts.append(context)
        op=line.split()[0];w=P.qs(line)
        if op in ('CCX','CCZ'):
            pairs=[(0,1)] if op=='CCX' else [(0,1),(0,2),(1,2)]
            for ai,bi in pairs:
                f=q[w[ai]]&q[w[bi]]
                if f not in (0,P.MASK):
                    groups[f].append(dict(line=i,controls=[w[ai],w[bi]],target=w[3-ai-bi],op=op,context=context,extra_if=' if ' in line))
        if op=='PUSH_CONDITION':stack.append((i,q.copy()))
        elif op=='POP_CONDITION':
            begin,old=stack.pop();assert q==old,('Nonclosed scope',begin,i)
            matching[begin]=i
        else:
            assert not (' if ' in line and op in ('X','CX','CCX','SWAP','CSWAP','HMR','R'))
            P.basis_step(q,line)
    assert not stack and q==initial
    active=set(range(22));pre=[];count=[]
    for line in lines:
        pre.append(len(active))
        if not line.startswith(('APPEND_TO_REGISTER','REGISTER','INFO_TAG')):active.update(P.qs(line))
        count.append(len(active))
        if line.startswith('HMR '):active.remove(P.qs(line)[0])
    pre.append(len(active));contexts.append(())
    return groups,contexts,matching,n,pre,count


def candidates(lines,groups,contexts,matching,pre,count,cap):
    result=[];seen=set()
    for group,(function,uses) in enumerate(groups.items()):
        for ai,first in enumerate(uses):
            context=first['context'];depth=len(context)
            for last in uses[ai+1:]:
                if last['context'][:depth]!=context:continue
                end=last['line']+1 if last['context']==context else matching[last['context'][depth]]+1
                if contexts[end]!=context:continue
                if max(count[first['line']:end],default=cap)>=cap or pre[end]>=cap:continue
                chosen=[u for u in uses[ai:] if u['line']<end and u['context'][:depth]==context]
                chosen=list({u['line']:u for u in chosen}.values())
                if len(chosen)<2:continue
                weight=sum(2**(-len(u['context'])-int(u['extra_if'])) for u in chosen)-2**(-depth)
                if weight<=0:continue
                key=first['line'],end,tuple(u['line'] for u in chosen)
                if key in seen:continue
                seen.add(key)
                result.append(dict(s=first['line'],e=end,group=group,first=first,uses=chosen,context=list(context),weight=weight,cleanup_options=[first['controls'],last['controls']]))
    return result


def verify_selected(lines,chosen):
    n=max(P.qs('\n'.join(lines)))+1;q=C.initial(n);initial=q.copy()
    starts={c['s']:j for j,c in enumerate(chosen)};ends=defaultdict(list);uses={}
    for j,c in enumerate(chosen):
        ends[c['e']].append(j)
        for u in c['uses']:
            assert u['line'] not in uses
            uses[u['line']]=(j,u)
    stack=[];stored={};proof=[]
    for i in range(len(lines)+1):
        context=tuple(s[0] for s in stack)
        for j in ends[i]:
            c=chosen[j];assert context==tuple(c['context'])
            value=0
            for term in c['erase_terms']:
                assert len(term)<=2 and len(set(term))==len(term)
                v=P.MASK
                for w in term:v&=q[w]
                value^=v
            assert value==stored[j]
            digest=hashlib.sha256(value.to_bytes((P.N+7)//8,'little')).hexdigest()
            assert digest==c['product_sha256']
            proof.append(dict(index=j,first=c['s'],erase=i,uses=len(c['uses']),product_sha256=digest,full_domain_inputs=P.N,quadratic_terms=c['erase_terms']))
        if i==len(lines):break
        line=lines[i];op=line.split()[0];w=P.qs(line)
        if i in starts:
            j=starts[i];c=chosen[j]
            assert context==tuple(c['context']) and op==c['first']['op']
            aa,bb=c['first']['controls'];assert aa in w and bb in w
            stored[j]=q[aa]&q[bb]
        if i in uses:
            j,u=uses[i];assert context==tuple(u['context']) and op==u['op']
            assert context[:len(chosen[j]['context'])]==tuple(chosen[j]['context'])
            assert sorted(w)==sorted(u['controls']+[u['target']])
            assert op!='CCX' or w==u['controls']+[u['target']]
            assert (' if ' in line)==u['extra_if']
            aa,bb=u['controls'];assert q[aa]&q[bb]==stored[j]
        if op=='PUSH_CONDITION':stack.append((i,q.copy()))
        elif op=='POP_CONDITION':
            start,old=stack.pop();assert old==q,('Nonclosed scope',start,i)
        else:P.basis_step(q,line)
    assert q==initial and not stack and len(proof)==len(chosen)
    return proof


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',type=Path,required=True)
    ap.add_argument('--output',type=Path,required=True)
    ap.add_argument('--cap',type=int,required=True)
    ap.add_argument('--certificate',type=Path)
    args=ap.parse_args();started=time.monotonic()
    source=args.input.read_text();lines=source.splitlines();certificate=None
    source_hash=hashlib.sha256(source.encode()).hexdigest()
    if args.certificate:
        certificate=json.loads(args.certificate.read_text());assert certificate['source_sha256']==source_hash
        chosen=copy.deepcopy(certificate['selected']);n=max(P.qs(source))+1
        windows=certificate['candidate_windows']
    else:
        groups,contexts,matching,n,pre,count=analyze(lines)
        print('ANALYZED',len(groups),'peak',max(count),flush=True)
        cs=candidates(lines,groups,contexts,matching,pre,count,args.cap)
        print('WINDOWS',len(cs),'phase-first',sum(c['first']['op']=='CCZ' for c in cs),flush=True)
        cs=C.prove_endpoints(lines,groups,cs,n);windows=len(cs)
        chosen=C.select(cs,pre,count,args.cap)
        print('SELECTED',len(chosen),'expected_mean',sum(c['weight'] for c in chosen),flush=True)
    proofs=verify_selected(lines,chosen)
    raw=C.transform(lines,chosen,n);assert max(B.live_count(raw))<=args.cap
    out,allocation=B.recolor(raw);text='\n'.join(out)+'\n';c=km.Circuit(text);stats=c.operation_statistics()
    assert c.num_qubits<=args.cap
    args.output.with_suffix('.kmx').write_text(text);c.to_file(args.output.with_suffix('.kmb'),format='kmb')
    report=dict(status='EXACT_FULL_DOMAIN_PASS',full_domain_inputs=P.N,source_sha256=source_hash,
        kmb_sha256=hashlib.sha256(args.output.with_suffix('.kmb').read_bytes()).hexdigest(),
        text_sha256=hashlib.sha256(text.encode()).hexdigest(),Q=c.num_qubits,static_toffolis=stats.num_toffoli_like,
        T=stats.num_t_like,fine=stats.num_z_pow(min_clifford_hierarchy_level=4),candidate_windows=windows,
        selected=chosen,cache_count=len(chosen),phase_first_count=sum(c['first']['op']=='CCZ' for c in chosen),
        expected_mean_saving=sum(c['weight'] for c in chosen),proofs=proofs,allocation=allocation,seconds=time.monotonic()-started)
    if certificate:assert report['kmb_sha256']==certificate['kmb_sha256']
    args.output.with_suffix('.proof.json').write_text(json.dumps(report,indent=2)+'\n')
    print('RESULT',json.dumps({k:v for k,v in report.items() if k not in ('selected','proofs','allocation')}),flush=True)


if __name__=='__main__':main()
