# planted pieces: how many does micro.py find?
import re,numpy as np,json
src=open('micro.py').read(); exec(src[:src.index('R=[]; t0')].replace('@njit(cache=True)','@njit')); rng=np.random.default_rng(5); ok=[g for g in range(ng) if nf[F[g]]>=4 and not isbad[g] and 100e3<N[g][3]<200e3 and 'Streptophyta' in N[g][2]]; T={}
for Lk in (600,1000,2000,5000,10000):
    f=0; false=0
    for t in range(150):
        g,d=rng.choice(ok,2,replace=False)
        while F[g]==F[d]: g,d=rng.choice(ok,2,replace=False)
        sg=slice(off[g],off[g+1]); sd=slice(off[d],off[d+1]); wg,hg,wd,hd=W[sg],H[sg],W[sd],H[sd]; x=rng.uniform(.02,.75); a=int(x*N[g][3]); c=int(x*N[d][3]); m=(wg<a)|(wg>=a+Lk); q=(wd>=c)&(wd<c+Lk); w=np.concatenate([wg[m],wd[q]-c+a]); h=np.concatenate([hg[m],hd[q]]); o=np.argsort(w); b,j,aa,e,k,u=one(h[o],g,uh,st,pg,F==F[g],isbad,ng,4000,8); p=w[o][aa]; f+=bool(b>=8 and a-300<=p<=a+Lk)
    T[Lk]=f/150; print(Lk,'letters: found',round(f/150*100),'%',flush=True)
json.dump(T,open('plant.json','w'))
