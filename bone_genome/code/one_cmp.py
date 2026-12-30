import sys,json,urllib.request,gzip,random,numpy as np
from sw import ident
from seed import fa,rc
acc,an=sys.argv[1],sys.argv[2]; K=18
D=[(n.split()[0],s) for n,s in fa('dom.fa')]
T={n:s for n,s in D}; H={}
for n,s in D:
    for i in range(0,len(s)-K+1,3):
        w=s[i:i+K]
        if w not in H: H[w]=(n,i)
def anch(q):
    best=(0,0)
    for i in range(0,len(q)-K+1,9):
        h=H.get(q[i:i+K])
        if not h: continue
        n,p=h; t=T[n]; a=max(0,i-150); b=max(0,p-150)
        r=ident(q[a:a+700],t[b:b+700],60)
        if r[1]>best[1]: best=r
        if best[1]>400: break
    return best
p='/'.join([acc[:3],acc[4:7],acc[7:10],acc[10:13],acc+'_'+an])
q=urllib.request.Request(f'https://ftp.ncbi.nlm.nih.gov/genomes/all/{p}/{acc}_{an}_genomic.fna.gz',headers={'User-Agent':'research script'})
b=urllib.request.urlopen(q,timeout=150).read()
t=gzip.decompress(b).decode() if b[:2]==b'\x1f\x8b' else b.decode()
S=[''.join(x.split('\n')[1:]).upper() for x in t.split('>')[1:]]
tot=sum(map(len,S)); P=[]; anchored=0; wins=0
for s in S:
    for st in range(0,max(1,len(s)-700),4000):
        w=s[st:st+700]
        if len(w)<400: continue
        wins+=1
        r=anch(w)
        if r[1]<250: r=anch(rc(w))
        if r[1]>=250: P.append(r[0]); anchored+=1
print(f'{acc} {tot/1e6:.2f} Mb: {anchored} of {wins} windows found a match, identity median {100*np.median(P) if P else 0:.1f}%')
