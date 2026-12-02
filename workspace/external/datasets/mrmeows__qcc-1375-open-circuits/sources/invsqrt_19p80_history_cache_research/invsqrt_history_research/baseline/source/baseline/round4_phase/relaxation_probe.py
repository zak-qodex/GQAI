from probe_common import *
data=context();records=[]
for pt in data['points']:
    print('POINT',pt['label'],'rank',len(pt['basis']),'live',len(pt['eligible']),flush=True)
    for label,hs,hf in [('all_H',data['Hsig'],data['Hfull']),('all_L_seed',data['Lsig'],data['Lfull']),('all_early_live',[v for v in data['early_sig']if v],[v for v in data['early_full']if v])]:
        for with_pairs in ([False,True] if label=='all_H' else [False]):
            base=dict(pt['basis']);start=len(pt['columns']);extras=[]
            for a,h in enumerate(hs):
                extras.append((['h',a],h))
                extras.extend((['mix',a,q],h&pt['sigs'][q])for q in pt['eligible'])
            if with_pairs:extras.extend((['hh',a,b],hs[a]&hs[b])for a in range(len(hs))for b in range(a))
            for j,(name,v) in enumerate(extras,start):add(base,v,1<<j)
            found=[]
            for name,t in data['target_sig'].items():
                r,c=reduce(t,base)
                if not r:found.append(name)
            record=dict(point=pt['label'],helpers=label,with_helper_pairs=with_pairs,rank=len(base),found=found)
            print(record,flush=True);records.append(record)
(ROOT/'round4_phase/relaxation_probe.json').write_text(json.dumps(records,indent=2))
