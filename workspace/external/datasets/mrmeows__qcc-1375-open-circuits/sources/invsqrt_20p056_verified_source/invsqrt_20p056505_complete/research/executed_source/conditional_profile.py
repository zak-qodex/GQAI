from pathlib import Path
import re,json,collections
R=Path('/mnt/data/plateau_break');B=R/'recovered/invsqrt_20.032119x_verified/invsqrt_20.032119x_verified';L=(B/'invsqrt.kmx').read_text().splitlines();stack=[];blocks=[]
for i,l in enumerate(L):
 if l.startswith('PUSH_CONDITION'):
  if not stack:start=i
  stack.append(i)
 elif l.startswith('POP_CONDITION'):
  stack.pop()
  if not stack:
   gates=L[start:i+1];t=sum(x.startswith(('CCX ','CSWAP ','CCZ '))for x in gates)
   blocks.append(dict(start=start,end=i+1,toff=t,conditions=sorted(set(re.findall(r'\bb\d+\b','\n'.join(gates)))),wires=sorted(set(map(int,re.findall(r'\bq(\d+)\b','\n'.join(gates)))))))
stand=[(i,l)for i,l in enumerate(L)if l.startswith(('CCZ ','CCX ','CSWAP '))and 'if'in l]
(R/'conditional_profile.json').write_text(json.dumps(dict(blocks=blocks,inline=stand),indent=2))
print('blocks',len(blocks),'sumT',sum(x['toff']for x in blocks),'nonzero',len([x for x in blocks if x['toff']]),'inline',len(stand));print('toff blocks',[(x['start'],x['end'],x['toff'],x['conditions'],len(x['wires']))for x in blocks if x['toff']]);print('inline',stand[:100])
