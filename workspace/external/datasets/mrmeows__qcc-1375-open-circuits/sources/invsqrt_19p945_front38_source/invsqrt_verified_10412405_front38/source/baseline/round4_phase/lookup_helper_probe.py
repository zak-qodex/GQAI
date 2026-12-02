"""Retain a coarse Boolean function already generated during the lookup."""
from probe_common import *
from late_cubic_probe import checks_for,sig
import re

def main():
    data=context();L=SOURCE.read_text().splitlines();xx=np.array(data['samples'],dtype=np.uint64)+1
    nshift=21-np.floor(np.log2(xx)).astype(np.uint64);addr=((((xx<<nshift)>>14)&127)|((nshift&1)<<7)).astype(np.int16)
    amask={a:sum(1<<i for i in np.flatnonzero(addr==a).tolist())for a in range(256)}
    representative={a:(m&-m).bit_length()-1 for a,m in amask.items()if m}
    smask=data['smask'];q=[0]*len(data['early_full']);qr=re.compile(r'\bq(\d+)\b')
    for k in range(22):q[k]=sum(int((x>>k)&1)<<i for i,x in enumerate(xx))
    seen={};depth=0
    for ix,line in enumerate(L[:data['Hcheckpoint']]):
        op=line.split()[0];v=list(map(int,qr.findall(line)));changed=[]
        if op=='X':q[v[0]]^=smask;changed=v
        elif op=='CX':q[v[1]]^=q[v[0]];changed=[v[1]]
        elif op=='CCX':q[v[2]]^=q[v[0]]&q[v[1]];changed=[v[2]]
        elif op=='CSWAP':c,a,b=v;z=q[c]&(q[a]^q[b]);q[a]^=z;q[b]^=z;changed=[a,b]
        elif op in ['R','HMR']:q[v[0]]=0
        elif op=='PUSH_CONDITION':depth+=1
        elif op=='POP_CONDITION':depth-=1
        if depth:continue
        for target in changed:
            value=q[target]
            if value in [0,smask]:continue
            if value in seen:
                seen[value].update(checkpoint=ix+1,wire=target,preceding=line);continue
            table=0;actual=0
            for a,i in representative.items():
                if(value>>i)&1:table |= 1<<a;actual |= amask[a]
            if actual==value:seen[value]=dict(checkpoint=ix+1,wire=target,preceding=line,address_table_hex=hex(table))
    print('coarse lookup helpers',len(seen),flush=True)
    summaries=[];wanted=[f'M{j}'for j in range(18,31)]+[f'H{j}'for j in range(7)]+[f'C{j}'for j in range(19,31)]
    for pt in data['points']:
        t0=time.time();checks,positions=checks_for(pt,len(data['samples']));targets={name:sig(data['target_sig'][name],checks)for name in wanted};eligible=pt['eligible'];qs=pt['sigs'];found=[];survivors=0
        for ix,(hs,meta) in enumerate(seen.items()):
            vals=[hs]+[hs&qs[q]for q in eligible];pb={}
            for j,v in enumerate(vals):add(pb,sig(v,checks),1<<j)
            names=[]
            for name,t in targets.items():
                if hs in [data['target_sig'][name],data['target_sig'][name]^smask]:continue
                if not reduce(t,pb)[0]:names.append(name)
            if names:
                extra=[(['helper'],hs)]+[(['helper',q],hs&qs[q])for q in eligible]
                rb={}
                for j,(_,v) in enumerate(extra):add(rb,reduce(v,pt['basis'])[0],1<<j)
                hits=[]
                for name in names:
                    r,c=reduce(pt['target_reduced'][name],rb)
                    if not r:hits.append((name,c))
                if hits:
                    full=states_at(L,meta['checkpoint'])[meta['wire']];extras_full=[full]+[full&pt['q'][q]for q in eligible]
                    for name,coeff in hits:
                        rec=certify(data,pt,extra,extras_full,name,coeff);rec.update(meta);found.append(rec)
                        print('FOUND',pt['label'],{k:v for k,v in rec.items()if k not in ['quadratic_terms','extra_terms']},'quadratic terms',len(rec['quadratic_terms']),flush=True)
                survivors+=len(names)
            if ix%250==249:print('progress',pt['label'],ix+1,'hits',len(found),'seconds',time.time()-t0,flush=True)
        summaries.append(dict(point=pt['label'],checkpoint=pt['checkpoint'],helper_count=len(seen),samples=len(data['samples']),sieve_survivors=survivors,found=found,seconds=time.time()-t0))
        (ROOT/'round4_phase/lookup_helper_probe.json').write_text(json.dumps(summaries,indent=2))
if __name__=='__main__':main()
