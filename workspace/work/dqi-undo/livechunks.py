import numpy as np, sys
tof,live=np.load(sys.argv[1])
# stage boundaries by cumulative Toffoli counts from census
st=[('extract',59595),('synthesis',31637),('convert',60796),('scan',44275),('unconvert',62711),('unsynthesis',40556),('unextract',97624)]
o=0
for name,n in st:
    seg=live[o:o+n]; o+=n
    k=20; ch=np.array_split(seg,k)
    print(f'{name:12s}', ' '.join(f'{int(c.min())-840:2d}/{int(np.median(c))-840:2d}/{int(c.max())-840:2d}' for c in ch))
