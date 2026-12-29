# finds genomes whose two parts fit two different plants, and genomes that carry a wrong name -> chim.json ; with --fake N : planted chimeras first
import numpy as np,json,sys,time; from numba import njit
def load(parts=(1,2,3)):
    H=[];W=[];L=[];N=[]
    for n in parts: z=np.load(f'sk_{n}.npz'); H.append(z['H']);W.append(z['W']);L.append(z['L']);N+=json.load(open(f'names_{n}.json'))
    return np.concatenate(H),np.concatenate(W),np.concatenate(L),N
def tax(n):
    l=[x.strip() for x in n[2].split(';')]; fam=[x for x in l if x.endswith('aceae')]; o=n[1].replace('[','').replace(']','').split(); return ' '.join(o[:2]),o[0],(fam[0] if fam else (l[-2] if len(l)>1 else ''))
@njit(cache=True)
def count(h,w,nw,uh,st,pg,ng,me,cap):
    C=np.zeros((nw,ng),np.uint16); used=0
    for k in range(len(h)):
        i=np.searchsorted(uh,h[k])
        if i>=len(uh) or uh[i]!=h[k]: continue
        a,b=st[i],st[i+1]
        if b-a>cap: continue
        used+=1; last=-1
        for q in range(a,b):
            g=pg[q]
            if g!=me and g!=last: C[w[k],g]+=1; last=g
    return C,used
@njit(cache=True)
def split(C,mi):   # C: windows x candidates ; best arc
    n,m=C.shape; T=C.sum(0); best=T.max(); s0=T.argmax(); out=(0,0,0,0,0); bg=-1
    for i in range(n):
        A=np.zeros(m,np.int64)
        for l in range(1,n-mi+1):
            A+=C[(i+l-1)%n]
            if l<mi: continue
            a=A.argmax(); r=T-A; b=r.argmax(); g=A[a]+r[b]-best
            if g>bg: bg=g; out=(i,l,a,b,s0)
    return bg,out
def index(H,L):
    G=np.repeat(np.arange(len(L),dtype=np.int32),L); o=np.lexsort((G,H)); h=H[o]; uh,st=np.unique(h,return_index=True); return uh,np.append(st,len(h)),G[o]
def run(h,w,nw,ix,ng,me,cap=2500,mi=3):
    uh,st,pg=ix; C,used=count(h,w,nw,uh,st,pg,ng,me,cap); T=C.sum(0); c=set(np.argsort(-T)[:25].tolist())
    for q in range(nw): c|=set(np.argpartition(-C[q].astype(np.int64),4)[:4].tolist())
    c=np.array(sorted(c)); D=C[:,c].astype(np.int64); g,(i,l,a,b,s0)=split(D,mi); return dict(gain=int(g),used=int(used),i=int(i),l=int(l),nw=int(nw),A=int(c[a]),B=int(c[b]),best=int(c[s0]),Tbest=int(D[:,s0].sum()),Ain=int(D[[(i+k)%nw for k in range(l)],a].sum()),Bin=int(D[[(i+k)%nw for k in range(l)],b].sum()),Aout=int(D[:,a].sum()-D[[(i+k)%nw for k in range(l)],a].sum()),Bout=int(D[:,b].sum()-D[[(i+k)%nw for k in range(l)],b].sum())),T
if __name__=='__main__':
    parts=[int(x) for x in sys.argv[1].split(',')]; H,W,L,N=load(parts); off=np.append(0,np.cumsum(L)); ix=index(H,L); ng=len(N); X=[tax(n) for n in N]; print('genomes',ng,'words',len(H),'different',len(ix[0]),flush=True); t0=time.time(); R=[]
    if len(sys.argv)>3 and sys.argv[2]=='--fake':
        rng=np.random.default_rng(7); n=int(sys.argv[3])
        for kind in ('genus','family'):
            for _ in range(n):
                while 1:
                    a,b=rng.integers(0,ng,2); 
                    if a==b or not (100e3<N[a][3]<200e3 and 100e3<N[b][3]<200e3): continue
                    if kind=='genus':
                        z=[j for j in range(ng) if X[j][2]==X[a][2] and X[j][1]!=X[a][1]]
                        if len(z)<5: continue
                        b=rng.choice(z)
                    elif X[a][2]==X[b][2]: continue
                    break
                nw=int(W[off[a]:off[a+1]].max())+1; l=int(rng.integers(3,nw//2)); i=int(rng.integers(0,nw-l)); wa=W[off[a]:off[a+1]]; wb=W[off[b]:off[b+1]]; ka=(wa<i)|(wa>=i+l); kb=(wb>=i)&(wb<i+l)
                # the two parents stay in the collection only as other genomes of their species would: take them out
                r,T=run2(a,b,np.concatenate([H[off[a]:off[a+1]][ka],H[off[b]:off[b+1]][kb]]),np.concatenate([wa[ka],wb[kb]]),nw,ix,ng) if 0 else run(np.concatenate([H[off[a]:off[a+1]][ka],H[off[b]:off[b+1]][kb]]),np.concatenate([wa[ka],wb[kb]]),nw,(ix[0],ix[1],np.where((ix[2]==a)|(ix[2]==b),a,ix[2])),ng,a)
                R.append(dict(kind=kind,a=int(a),b=int(b),true_l=l,**r))
        json.dump(R,open('fake.json','w')); print('fakes',time.time()-t0)
    else:
        lo,st2=(int(x) for x in sys.argv[2].split('/')) if len(sys.argv)>2 else (0,1)
        for g in range(lo,ng,st2):
            s=slice(off[g],off[g+1]); 
            if L[g]<200: continue
            r,T=run(H[s],W[s],int(W[s].max())+1,ix,ng,g); fam=[j for j in range(ng) if 0]; r['g']=g; R.append(r)
            if g%1000==lo: print(g,round(time.time()-t0),'s',flush=True); json.dump(R,open(f'chim_{lo}.json','w'))
        json.dump(R,open(f'chim_{lo}.json','w')); print('done',len(R),round(time.time()-t0),'s')
