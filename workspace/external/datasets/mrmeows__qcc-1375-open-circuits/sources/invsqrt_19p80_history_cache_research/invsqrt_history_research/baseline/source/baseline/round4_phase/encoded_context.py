from probe_common import *

def context():
    path=ROOT/'round4_phase/encoded_probe_context.pkl'
    if path.exists():return pickle.loads(path.read_bytes())
    from probe_common import context as original
    data=original();data=dict(data);data['points']=[]
    source=ROOT/'round4_memory/encoded_phase.logical.kmx';L=source.read_text().splitlines();cp=14174
    assert L[cp-1]=='HMR q41 b342',(cp,L[cp-1]);data['source']=str(source)
    xs=np.array(data['samples']);idx=xs//8;bit=xs%8
    def sig(v):
        b=np.frombuffer(v.to_bytes((N+7)//8,'little'),dtype=np.uint8)
        return int.from_bytes(np.packbits((b[idx]>>bit)&1,bitorder='little').tobytes(),'little')
    q=states_at(L,cp);eligible=[i for i,v in enumerate(q)if v];qs={i:sig(q[i])for i in eligible}
    columns=[([-1],data['smask'])]+[([i],qs[i])for i in eligible];columns += [([a,b],qs[a]&qs[b])for j,a in enumerate(eligible)for b in eligible[:j]];basis={}
    for k,(_,v)in enumerate(columns):add(basis,v,1<<k)
    data['points'].append(dict(label='encoded',checkpoint=cp,q=q,eligible=eligible,sigs=qs,columns=columns,basis=basis,target_reduced={k:reduce(v,basis)[0]for k,v in data['target_sig'].items()},flags=[62,46,60,65]))
    path.write_bytes(pickle.dumps(data));return data
