# what the submitter typed as the name (common name / species) against the number the sample got
import gzip,re,pickle,json,time,collections
t0=time.time(); par,rank,mer,sci,n2t,com=pickle.load(open('../stow/size/tax/names.pkl','rb')); print(type(com),len(com),list(com.items())[:3] if isinstance(com,dict) else '',round(time.time()-t0),flush=True)
A=re.compile(r'(?:^| ; )([^=;]*(?:common name|common_name|[Ss]pecies|SPECIES|[Oo]rganism|scientific name)[^=;]*)=([^;]*)')
gen={}
def lin(t):
    s=[];k=0; t=mer.get(t,t)
    while t not in (None,1) and k<60: s.append(t); t=par.get(t); k+=1
    return s
def up(L,w):
    for t in L:
        if rank.get(t)==w: return t
def get(n):
    n=n.strip().strip('"').replace('_',' '); 
    if len(n)<4: return ()
    for q in (n,n.lower(),n[:1].upper()+n[1:].lower()):
        r=n2t.get(q)
        if r is not None: return tuple(int(i) for i in r) if isinstance(r,(list,tuple,set)) else (int(r),)
    return ()
cache={}; C=collections.Counter(); H=collections.Counter(); out=gzip.open('cn.tsv.gz','wt',encoding='utf8',compresslevel=2); n=0
for l in gzip.open('samples.tsv.gz','rt',encoding='utf8',errors='replace'):
    n+=1
    if n%10000000==0: print(n,round(time.time()-t0),dict(C.most_common(8)),flush=True)
    f=l.split('\t',8)
    if len(f)<9 or not f[7]: continue
    ar=f[0][:4]; t=int(f[1]); hit=None
    for k,v in A.findall(f[7]):
        if k.strip().lower() in ('scientific_name','scientific name') or 'host' in k.lower(): continue
        v=v.strip()
        if not v or v==f[2]: hit='ok'; break
        key=(v,t); 
        if key not in cache:
            if len(cache)>3000000: cache.clear()
            ids=get(v); r=None
            if ids:
                T=lin(t); r='ok' if any(i in T or T and T[0] in lin(i) for i in ids) else None
                if r is None:
                    g=up(T,'genus'); best=min(ids,key=lambda i:abs(i-t)); L=lin(best); g2=up(L,'genus'); fa,fb=up(T,'family'),up(L,'family')
                    r=(best,'genus' if g and g==g2 else 'family' if fa and fa==fb else 'far')
            cache[key]=r
        r=cache[key]
        if r=='ok': hit='ok'; break
        if r and hit is None: hit=(v,)+r+(k.strip(),)
    if hit is None: C[ar+' no species word']+=1
    elif hit=='ok': C[ar+' agrees']+=1
    else:
        C[ar+' differs '+hit[2]]+=1; out.write('\t'.join([f[0],str(t),f[2],hit[0],str(hit[1]),hit[2],str(t-hit[1]),hit[3],f[3],f[4],f[5],f[6]])+'\n')
out.close(); print(n,round(time.time()-t0)); [print(k,v) for k,v in sorted(C.items())]
