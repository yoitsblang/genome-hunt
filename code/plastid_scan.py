"""Blind codon inference on plastids. Profiles: seeds spread over all lineages; variable codons masked; then every codon of every genome is scored."""
import pickle,re,sys,os,collections as C,numpy as np
os.environ['NUMBA_NUM_THREADS']='4'
src=open('work/tools/blind.py').read()
G=[];F={}
for k in '123':
    g,f=pickle.load(open(f'work/data/plastid_{k}.pkl','rb')); o=len(G); G+=g
    for n,v in f.items():
        d=F.setdefault(n,dict(idx=[],seqs=[])); d['idx']+=[i+o for i in v['idx']]; d['seqs']+=v['seqs']
for g in G: g['tax']=g['tax']+['?']*max(0,7-len(g['tax']))
a,b=src.split("G,F=pickle.load(open('work/data/mito_codons.pkl','rb'))"); exec(a)
MASK=['TGA','ATA','AGA','AGG','AAA','TAA','TAG','CGG','CTG']; A2m=A2.copy(); A2q=A2.copy()
for c in MASK: A2m[COD.index(c)]=20; A2q[COD.index(c)]=20
b=b[b.index('@njit'):b.index("res={}")].replace('cache=True','cache=False').replace("tax'][1:5]","tax'][1:5]"); exec(b)
land=np.array(['Embryophyta' in g['tax'] for g in G]); res={}
S1=np.zeros((len(G),65,20)); N=np.zeros((len(G),65)); K=C.defaultdict(C.Counter)
for f,v in F.items():
    seqs=v['seqs']; idx=np.array(v['idx']); by=C.defaultdict(list)
    if len(seqs)<300: continue
    for k,i in enumerate(idx): by[grp[i] if land[i] else ' > '.join(G[i]['tax'][1:6])].append(k)
    lens=np.array([len(s) for s in seqs]); seeds=[k for g in by.values() for k in rng.permutation(g)[:5]]
    r0=sorted(seeds,key=lambda k:lens[k])[len(seeds)//2]; q=A2m[np.minimum(seqs[r0],64)]; L=len(q); cnt=np.zeros((L,20))
    for j,x in enumerate(q):
        if x<20: cnt[j,x]=1
    p=profile(cnt,3.0); w=np.ones(len(seeds)); qs,off=flat([A2m[seqs[k]] for k in seeds])
    for it in range(4):
        cols=np.empty(len(qs),np.int64); sc=np.zeros(len(seeds)); alignall(smat(p),qs,off,12.,1.,cols,sc)
        ok=(cols>=0)&(qs<20)&np.repeat(sc>30,np.diff(off)); cnt=np.zeros((L,20)); np.add.at(cnt,(cols[ok],qs[ok]),1); p=profile(cnt,2.0)
    qs,off=flat([A2q[s] for s in seqs]); cols=np.empty(len(qs),np.int64); sc=np.zeros(len(seqs)); alignall(smat(p),qs,off,12.,1.,cols,sc)
    cs=np.minimum(np.concatenate(seqs),64); gi=np.repeat(idx,np.diff(off)); ok=(cols>=0)&np.repeat(sc>60,np.diff(off)); ok[off[:-1]]=False; ok[off[1:]-1]=False
    l1=np.log(.97*p/BG+.03); np.add.at(S1,(gi[ok],cs[ok]),l1[cols[ok]]); np.add.at(N,(gi[ok],cs[ok]),1)
    st=ok&(p.max(1)[np.maximum(cols,0)]>.6); am=p.argmax(1)
    for g,c,j in zip(gi[st],cs[st],cols[st]): K[(int(g),int(c))][AA[am[j]]]+=1
    res[f]=dict(p=p,sc=sc,idx=idx); print(f,'L',L,'n',len(seqs),'low',int((sc<60).sum()),flush=True)
pickle.dump(dict(G=G,S1=S1,N=N,K=dict(K),p={f:r['p'] for f,r in res.items()}),open('work/data/plastid_res.pkl','wb'),4)
o=np.argsort(-S1,2); b1=o[:,:,0]; m1=np.take_along_axis(S1,o[:,:,:1],2)[...,0]-np.take_along_axis(S1,o[:,:,1:2],2)[...,0]
E=np.array([AA.find(x) if x!='*' else 20 for x in STD]); conf=(m1>8)&(N>=4); conf[:,64]=False
print('genomes',len(G),'land',int(land.sum()),'confident',int(conf.sum()),'agree with table 11',round(float((conf[:,:64]&(b1[:,:64]==E)).sum()/conf.sum()),6))
D=C.defaultdict(list)
for i,j in zip(*np.nonzero(conf[:,:64]&(b1[:,:64]!=E))): D[(COD[j],STD[j]+'>'+AA[b1[i,j]],'LAND' if land[i] else ' > '.join(G[i]['tax'][1:5]))].append((round(float(m1[i,j]),1),int(N[i,j]),G[i]['tt'],G[i]['org'],G[i]['acc'],dict(K.get((i,j),{}))))
for k,v in sorted(D.items(),key=lambda x:-max(y[0] for y in x[1]))[:70]:
    v.sort(key=lambda z:-z[0]); print(k,'n=%d'%len(v),v[0],[x[3] for x in v[1:4]])
