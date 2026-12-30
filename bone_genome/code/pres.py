import numpy as np,glob,os,json,collections
from seed import fa
S=json.load(open('meta.json')); F=sorted(glob.glob('profh/*.npy')); R=[os.path.basename(f)[:-4] for f in F]
N=[];L=[];GC=[]
for n,s in fa('horse.fa'):
    if len(s)>=1000: N.append(n.split()[0]); L.append(len(s)); GC.append((s.count('G')+s.count('C'))/len(s))
L=np.array(L); GC=np.array(GC)
dom={n.split()[0] for n,_ in fa('dom.fa')}
k=np.array([i for i,n in enumerate(N) if n in dom])
B=np.zeros((len(F),len(N)))
for i,f in enumerate(F):
    a=np.load(f); B[i]=a[2]/np.maximum(a[0],1)
g=collections.defaultdict(list)
for i,r in enumerate(R): g[S[r]['sample_accession']].append(i)
sm=sorted(g); Bs=np.array([B[g[x]].mean(0) for x in sm])
sh=(Bs[:,k]>0.5).mean(1)
print('samples where at least half of the genome pieces are present:',int((sh>=0.5).sum()),'of',len(sm))
print('samples with at least a tenth:',int((sh>=0.1).sum()))
kinds=collections.Counter()
for x,s0 in zip(sm,sh):
    r=g[x][0]; nm=S[R[r]]['scientific_name']
    if s0>=0.5: kinds[nm]+=1
print(dict(kinds))
out=[]
for x,s0 in sorted(zip(sm,sh),key=lambda t:-t[1]):
    r=g[x][0]; out.append((x,S[R[r]]['scientific_name'],S[R[r]]['study_accession'],S[R[r]]['country'],round(float(s0),3)))
json.dump(out,open('presence.json','w'))
for o in out[:6]: print(o)
