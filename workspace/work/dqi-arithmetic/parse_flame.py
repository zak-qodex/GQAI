import re,sys
svg=open(sys.argv[1]).read()
tot=float(sys.argv[2]); thr=float(sys.argv[3]) if len(sys.argv)>3 else 300
items=re.findall(r'<rect x="([-\d.e]+)" y="(\d+)" width="([\d.e-]+)" height="10"[^>]*/>\s*<text[^>]*>([^<]*)</text>',svg)
items=[(float(x),int(y)//10,float(w)/1000*tot,n) for x,y,w,n in items]
items.sort(key=lambda t:(t[0],t[1]))
for x,d,t,name in items:
    m=re.search(r'\(x(\d+)\)',name); k=int(m.group(1)) if m else 1
    if t>thr: print(f"{'  '*d}{name:55s} {t:9.0f} per={t/k:8.1f}")
