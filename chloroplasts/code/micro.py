# small foreign pieces: runs of 21-letter words (every 32nd) that no genome of the own family has, but one genome of another family has -> micro.json
import numpy as np,json,time,sys; from numba import njit; from chim import tax,index
H=[];W=[];L=[];N=[]
for n in (1,2,3): z=np.load(f'skp_{n}.npz'); H.append(z['H']);W.append(z['W']);L.append(z['L']);N+=json.load(open(f'namesp_{n}.json'))
H=np.concatenate(H);W=np.concatenate(W);L=np.concatenate(L); off=np.append(0,np.cumsum(L)).astype(np.int64); ng=len(N); X=[tax(n) for n in N]; print(ng,len(H),flush=True)
def order(n): l=[x.strip() for x in n[2].split(';')]; o=[x for x in l if x.endswith('ales')]; return o[0] if o else X_[2]
fam={};od={};F=np.zeros(ng,np.int32);O=np.zeros(ng,np.int32)
for i,n in enumerate(N): X_=X[i]; F[i]=fam.setdefault(X_[2],len(fam)); O[i]=od.setdefault(order(n),len(od))
nf=np.bincount(F); no=np.bincount(O)
J=json.load(open('judge.json')); bad={x['c'] for x in J if x['home']<.06 and x['share']>=.3 and x['lev']=='family'}-{'NC_036804.1','NC_036014.1','NC_086577.1','NC_041293.1','NC_067857.1','NC_049017.1','NC_058297.1','NC_058296.1','NC_068043.1','NC_068044.1','NC_058294.1','NC_041414.1','NC_046483.1'}
isbad=np.array([n[0] in bad for n in N]); print('left out (wrong names)',isbad.sum())
uh,st,pg=index(H,L); st=st.astype(np.int64); print('index',len(uh),flush=True)
@njit(cache=True)
def one(h,me,uh,st,pg,own,bad,ng,cap,mins):
    n=len(h); last=np.full(ng,-1,np.int32); sc=np.zeros(ng,np.float32); a0=np.zeros(ng,np.int32); bs=np.zeros(ng,np.float32); ba=np.zeros(ng,np.int32); bb=np.zeros(ng,np.int32); bk=np.zeros(ng,np.int32); ck=np.zeros(ng,np.int32)
    u=np.zeros(n,np.int8)       # 1 = word only outside the own group, 0 = in own group, 2 = nowhere else
    cw=np.zeros(n+1,np.int32)   # running count of words not in own group
    for k in range(n):
        i=np.searchsorted(uh,h[k]); a,b=st[i],st[i+1]; o=False; f=False
        for q in range(a,b):
            g=pg[q]
            if g==me or bad[g]: continue
            if own[g]: o=True
            else: f=True
        u[k]=0 if o else (1 if f else 2); cw[k+1]=cw[k]+1
        if o or not f or b-a>cap: continue
        for q in range(a,b):
            g=pg[q]
            if g==me or bad[g] or (last[g]==k): continue
            # from last hit to here: every word in between costs 1
            if last[g]>=0: v=sc[g]-1.0*(k-last[g]-1)
            else: v=-1.0
            if v<=0: sc[g]=1; a0[g]=k; ck[g]=1
            else: sc[g]=v+1; ck[g]+=1
            last[g]=k
            if sc[g]>bs[g]: bs[g]=sc[g]; ba[g]=a0[g]; bb[g]=k; bk[g]=ck[g]
    g=bs.argmax(); return bs[g],g,ba[g],bb[g],bk[g],u
R=[]; t0=time.time()
for g in range(ng):
    if isbad[g] or L[g]<600: continue
    own=(F==F[g]) if nf[F[g]]>=4 else (O==O[g]) if no[O[g]]>=6 else None
    if own is None: continue
    s=slice(off[g],off[g+1]); w=W[s]; o=np.argsort(w); b,j,a,e,k,u=one(H[s][o],g,uh,st,pg,own,isbad,ng,4000,8)
    if b>=8: R.append(dict(g=N[g][0],name=N[g][1],fam=X[g][2],score=float(b),like=N[j][0],ln=N[j][1],lf=X[j][2],a=int(w[o][a]),b=int(w[o][e])+21,k=int(k),n=int(e-a+1),nown=int(own.sum()),lone=round(float((u==2).mean()),2)))
    if g%1000==0: print(g,len(R),round(time.time()-t0),'s',flush=True)
R.sort(key=lambda r:-r['score']); json.dump(R,open('micro.json','w')); print('found',len(R),round(time.time()-t0),'s')
for r in R[:150]: print('%5.0f'%r['score'],r['g'],r['name'][:34],'|',r['fam'],r['nown'],'| %.1f-%.1f kb'%(r['a']/1e3,r['b']/1e3),'%d/%d'%(r['k'],r['n']),'~',r['like'],r['ln'][:32],'|',r['lf'],'| lone',r['lone'])
