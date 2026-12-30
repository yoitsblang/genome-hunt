import numpy as np,glob,os,json,collections,sys
from seed import fa
S=json.load(open('meta.json')); F=sorted(glob.glob('profh/*.npy')); R=[os.path.basename(f)[:-4] for f in F]
N=[];L=[];GC=[];SEQ={}
for n,s in fa('horse.fa'):
    if len(s)>=1000: N.append(n); L.append(len(s)); GC.append((s.count('G')+s.count('C'))/len(s)); SEQ[n]=s
L=np.array(L); GC=np.array(GC); nc=len(N)
D=np.zeros((len(F),nc)); B=np.zeros((len(F),nc))
for i,f in enumerate(F):
    a=np.load(f); w=np.maximum(a[0],1); D[i]=a[1]/w; B[i]=a[2]/w
g=collections.defaultdict(list)
for i,r in enumerate(R): g[S[r]['sample_accession']].append(i)
sm=sorted(g); Ds=np.array([D[g[k]].mean(0) for k in sm]); Bs=np.array([B[g[k]].mean(0) for k in sm])
Ds=Ds*(Bs>0.5); med=np.array([np.median(r[r>0]) if (r>0).sum()>20 else 1 for r in Ds])[:,None]
X=np.log1p(Ds/med)
def grow(seed,tag,out=None):
    p=X[:,seed].mean(1); p=p-p.mean(); sd=X.std(0)+1e-9
    c=((X-X.mean(0))*p[:,None]).sum(0)/(len(sm)*sd*p.std()+1e-9)
    lo,hi=GC[seed].min()-.03,GC[seed].max()+.03
    k=np.where((c>=0.9)&(GC>=lo)&(GC<=hi)&(Bs.max(0)>0.5))[0]
    print(f'{tag}: seeds {len(seed)}, contigs {len(k)}, {L[k].sum()/1e6:.3f} Mb, GC {np.average(GC[k],weights=L[k]) if len(k) else 0:.3f}',flush=True)
    if out and len(k):
        with open(out,'w',newline='\n') as o:
            for i in k: o.write('>'+N[i]+'\n'+SEQ[N[i]]+'\n')
    return k
ids=['1013363','2462632','136700','343809','440022','1395890','735747','263752','1485813']
seeds=[i for i,n in enumerate(N) if n.split()[0].split('_')[1] in ids]
k=grow(seeds,'duck-seed bin (horse bone base)','binh.fa')
print('samples',len(sm),'contigs',nc,'seeds',len(seeds))
pres=(Bs[:,k]>0.5).mean(1)
print('present (>=half its pieces) in',int((pres>0.5).sum()),'of',len(sm),'skeleton samples')
rg=np.random.default_rng(11); sz=[]
for t in range(20):
    s=rg.choice(np.nonzero((Bs.max(0)>0.5)&(L>=1500))[0],len(seeds),replace=False)
    kk=grow(list(s),f'control B draw {t+1}','binhB%d.fa'%(t+1) if t<4 else None); sz.append(L[kk].sum()/1e6)
print('control B sizes Mb:',np.round(sz,2),'median',round(float(np.median(sz)),2))
