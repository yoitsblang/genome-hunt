import numpy as np,collections,json,re
from seed import fa
C=[(n,s) for n,s in fa('horse.fa')]
G=np.array([(s.count('G')+s.count('C'))/len(s) for _,s in C]); L=np.array([len(s) for _,s in C])
D=np.array([float(n.split('ka:f:')[1].split()[0]) for n,_ in C])
H=collections.Counter()
for g,l in zip(G,L): H[round(g/.02)]+=l
print('GC profile of the long pieces (Mb per 2% band):')
for k in sorted(H):
    if H[k]>20000: print(f'  {k*.02:.2f} {"#"*int(H[k]/1e5)} {H[k]/1e6:.2f}')
m=(G>=0.64)&(G<=0.78)
print(f'high-GC part: {m.sum()} pieces, {L[m].sum()/1e6:.2f} Mb, depth median {np.median(D[m]):.1f}, rest {L[~m].sum()/1e6:.2f} Mb depth median {np.median(D[~m]):.1f}')
with open('dom.fa','w',newline='\n') as o:
    for (n,s),x in zip(C,m):
        if x: o.write('>'+n.split()[0]+'\n'+s+'\n')
