# control A: does the same recipe pick out a KNOWN organism in the same sample?
# known organism = the horse itself (Equus caballus), whose genome is public.
import numpy as np,glob,os,json,collections,urllib.request,gzip
from seed import fa,rc
S=json.load(open('meta.json')); F=sorted(glob.glob('profh/*.npy')); R=[os.path.basename(f)[:-4] for f in F]
N=[];L=[];GC=[];SEQ={}
for n,s in fa('horse.fa'):
    if len(s)>=1000:
        x=n.split()[0]; N.append(x); L.append(len(s)); GC.append((s.count('G')+s.count('C'))/len(s)); SEQ[x]=s
L=np.array(L); GC=np.array(GC)
D=np.zeros((len(F),len(N))); B=np.zeros((len(F),len(N)))
for i,f in enumerate(F):
    a=np.load(f); w=np.maximum(a[0],1); D[i]=a[1]/w; B[i]=a[2]/w
g=collections.defaultdict(list)
for i,r in enumerate(R): g[S[r]['sample_accession']].append(i)
sm=sorted(g); Ds=np.array([D[g[k]].mean(0) for k in sm]); Bs=np.array([B[g[k]].mean(0) for k in sm])
Ds=Ds*(Bs>0.5); med=np.array([np.median(r[r>0]) if (r>0).sum()>20 else 1 for r in Ds])[:,None]
X=np.log1p(Ds/med)
# horse mitochondrial genome as the known seed (NC_001640.1)
u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_001640.1&rettype=fasta&retmode=text'
mt=''.join(urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'research script'}),timeout=60).read().decode().split('\n')[1:]).upper()
K=18; W=set()
for x in (mt,rc(mt)):
    for i in range(len(x)-K+1): W.add(x[i:i+K])
hits=[(sum(SEQ[n][j:j+K] in W for j in range(0,len(SEQ[n])-K+1,5)),i) for i,n in enumerate(N)]
hits.sort(reverse=True); seeds=[i for h,i in hits[:9] if h>=10]
print('pieces matching the horse mitochondrial genome:',sum(1 for h,_ in hits if h>=10),'seeds',len(seeds),'their GC',np.round(GC[seeds],3))
p=X[:,seeds].mean(1); p=p-p.mean(); sd=X.std(0)+1e-9
c=((X-X.mean(0))*p[:,None]).sum(0)/(len(sm)*sd*p.std()+1e-9)
lo,hi=GC[seeds].min()-.03,GC[seeds].max()+.03
k=np.where((c>=0.9)&(GC>=lo)&(GC<=hi)&(Bs.max(0)>0.5))[0]
print(f'control A bin: {len(k)} pieces, {L[k].sum()/1e6:.2f} Mb, GC {np.average(GC[k],weights=L[k]) if len(k) else 0:.3f}')
with open('binA_horse.fa','w',newline='\n') as o:
    for i in k: o.write('>'+N[i]+'\n'+SEQ[N[i]]+'\n')
# does the control A bin really belong to the horse? compare with the horse nuclear genome words is heavy;
# instead: how many of its pieces share words with the horse mitochondrion, and how many with our bone organism?
Db={n.split()[0] for n,_ in fa('dom.fa')}
print('pieces of control A that are also in the bone-organism set:',sum(1 for i in k if N[i] in Db),'of',len(k))
