import sys
from ctrl_f import *
from rule import *
rng=np.random.default_rng(int(sys.argv[1]))
for g in 'cb':
    m,h=pack(R,g); I=np.where(h&(T[:,2]>0)&(T[:,3]>0)&~np.isin(T[:,4],SKIP))[0]; pick=rng.choice(I,1000,replace=False); lab=rng.choice(I,1000); c=collections.Counter()
    for i,l in zip(pick,lab):
        if T[i,3]==T[l,3]: continue
        d=one(m[i],m,h); d[i]=999; F=T[:,2]==T[l,2]; S=T[:,0]==T[l,0]; ar=d[F&~S].min(initial=999); asp=d[S].min(initial=999); oth=np.where(~F)[0]; j=oth[np.argmin(d[oth])]
        if d[j]>8: c['nobody close']+=1; continue
        e=one(m[j],m,h); e[j]=999; e[i]=999; t=T[j]; Fj=(T[:,2]==t[2])&(t[2]>0); Sj=T[:,0]==t[0]
        c[decide(int(d[j]),int(ar),int(asp),int(e[Fj&~Sj].min(initial=999)),int(e[Sj].min(initial=999)))]+=1
    n=sum(c.values())-c['nobody close']; print(g,dict(c),'caught',round(c['wrong']/n,3),flush=True)
