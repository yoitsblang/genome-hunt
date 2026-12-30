# is the bone organism one of the named, grown species of its family?
import json,urllib.request,gzip,io,random,numpy as np,sys
from sw import ident
from seed import fa,rc
K=18
D=[(n.split()[0],s) for n,s in fa('dom.fa')]
T={n:s for n,s in D}; H={}
for n,s in D:
    for i in range(0,len(s)-K+1,4):
        w=s[i:i+K]
        if w not in H: H[w]=(n,i)
print('index of the bone organism:',len(H),'words',flush=True)
def anchored(q):
    best=(0,0)
    for i in range(0,len(q)-K+1,9):
        h=H.get(q[i:i+K])
        if not h: continue
        n,p=h; t=T[n]
        a=max(0,i-150); b=max(0,p-150)
        r=ident(q[a:a+700],t[b:b+700],60)
        if r[1]>best[1]: best=r
        if best[1]>400: break
    return best
R=json.load(open('fam_list.json'))
pick=[r for r in R if r[1].split()[0] in ('Streptosporangium','Microbispora','Herbidospora','Planomonospora','Planobispora','Microtetraspora','Sphaerisporangium','Thermopolyspora')]
print(len(pick),'named species to compare',flush=True)
out=[]
for acc,name,L,an in pick:
    try:
        p='/'.join([acc[:3],acc[4:7],acc[7:10],acc[10:13],acc+'_'+an])
        q=urllib.request.Request(f'https://ftp.ncbi.nlm.nih.gov/genomes/all/{p}/{acc}_{an}_genomic.fna.gz',headers={'User-Agent':'research script'})
        b=urllib.request.urlopen(q,timeout=120).read()
        t=gzip.decompress(b).decode() if b[:2]==b'\x1f\x8b' else b.decode()
        S=[''.join(x.split('\n')[1:]).upper() for x in t.split('>')[1:]]
        random.seed(2); P=[]
        for s in S:
            for st in range(0,max(1,len(s)-700),max(20000,len(s)//60)):
                w=s[st:st+700]
                if len(w)<400: continue
                r=anchored(w)
                if r[1]<250: r=anchored(rc(w))
                if r[1]>=250: P.append(r[0])
        m=100*np.median(P) if P else 0
        print(f'{name[:42]:42s} {acc} {len(P):4d} regions  identity {m:5.1f}%',flush=True)
        out.append((name,acc,len(P),round(m,1)))
    except Exception as e: print(name,'failed',repr(e)[:50],flush=True)
json.dump(out,open('known.json','w'))
