import numpy as np,json,time; from chim import load,tax,index,count
H,W,L,N=load(); off=np.append(0,np.cumsum(L)); ix=index(H,L); ng=len(N); X=[tax(n) for n in N]; fam={};gen={};sp={}
F=np.array([fam.setdefault(x[2],len(fam)) for x in X]); G=np.array([gen.setdefault(x[1],len(gen)) for x in X]); P=np.array([sp.setdefault(x[0],len(sp)) for x in X]); nf=np.bincount(F); ngn=np.bincount(G)
out=[];wrong=[]; t0=time.time()
for g in range(ng):
    s=slice(off[g],off[g+1]); w=W[s]
    if L[g]<150: continue
    nw=int(w.max())+1; C,u=count(H[s],w,nw,ix[0],ix[1],ix[2],ng,g,100000); n=np.bincount(w,minlength=nw); T=C.sum(0).astype(int); tot=len(w)
    of=F!=F[g]; sf=~of; sf[g]=False; og=G!=G[g]; sg=~og; sg[g]=False
    if T[of].max()/tot>=.85 and (T[sf].max()/tot if sf.any() else 0)<=T[of].max()/tot-.2: j=np.where(of)[0][T[of].argmax()]; k=np.where(sf)[0][T[sf].argmax()] if sf.any() else -1; wrong.append(('family',g,int(j),round(T[j]/tot,2),int(k),round(T[k]/tot,2) if k>=0 else 0))
    elif sg.any() and T[og].max()/tot>=.85 and T[sg].max()/tot<=T[og].max()/tot-.2: j=np.where(og)[0][T[og].argmax()]; k=np.where(sg)[0][T[sg].argmax()]; wrong.append(('genus',g,int(j),round(T[j]/tot,2),int(k),round(T[k]/tot,2)))
    a=C[:,of]; ia=np.where(of)[0]; b=C[:,sf] if sf.any() else np.zeros((nw,1)); m=a.max(1)/np.maximum(n,1); q=b.max(1)/np.maximum(n,1)
    for i in np.where((n>=20)&(m>=.85)&(q<=m-.25))[0]: out.append((g,int(i),int(ia[a[i].argmax()]),round(float(m[i]),2),round(float(q[i]),2),int(n[i])))
print('time',round(time.time()-t0)); json.dump(dict(foreign=out,wrong=wrong,nf=nf[F].tolist(),ngn=ngn[G].tolist()),open('scan2.json','w'))
import collections; D=collections.defaultdict(list); [D[o[0]].append(o) for o in out]; print('genomes with foreign windows',len(D))
for g,v in sorted(D.items(),key=lambda x:-len(x[1])):
    p=collections.Counter(X[o[2]][0]+' ('+X[o[2]][2]+')' for o in v).most_common(2); print(N[g][0],N[g][1][:36],'|',X[g][2],'family size',nf[F[g]],'| windows',[o[1] for o in v][:14],'of',int(W[off[g]:off[g+1]].max())+1,'|',p,'| shares',[o[3] for o in v][:4],'own',[o[4] for o in v][:4])
print('--- wrong names',len(wrong)); 
for k,g,j,a,m,b in wrong: print(k,N[g][0],N[g][1],'|',X[g][2],'-> looks like',N[j][1],'|',X[j][2],a,'own best',N[m][1] if m>=0 else '-',b)
