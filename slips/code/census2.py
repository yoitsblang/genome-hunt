# census, second version: the right number of a typed name = the number in the taxonomy; if the name is not there, the number most samples with that typed name carry
import gzip,re,pickle,json,time,collections
from digits_rel import rel
t0=time.time(); par,rank,mer,sci,n2t,com=pickle.load(open('../stow/size/tax/names.pkl','rb')); del com
A=re.compile(r'(?:^| ; )([^=;]*(?:common name|common_name|[Ss]pecies|SPECIES|[Oo]rganism)[^=;]*)=([^;]*)')
def lin(t):
    s=[];k=0;t=mer.get(t,t)
    while t not in(None,1) and k<60: s.append(t);t=par.get(t);k+=1
    return s
def up(t,w):
    for x in lin(t):
        if rank.get(x)==w: return x
V=collections.defaultdict(collections.Counter); ROW=collections.defaultdict(list); n=0; nt=0
for l in gzip.open('samples.tsv.gz','rt',encoding='utf8',errors='replace'):
    f=l.split('\t',8)
    if len(f)<9 or not f[7]: continue
    names=[v.strip() for k,v in A.findall(f[7]) if 'host' not in k.lower() and 'scientific' not in k.lower() and 'part' not in k.lower() and 'marker' not in k.lower() and v.strip()]
    if not names: continue
    nt+=1; t=int(f[1]); v=names[-1].lower().replace('_',' '); V[v][t]+=1
    if f[2].lower() not in [x.lower().replace('_',' ') for x in names]: ROW[v].append((f[0],t,f[2],f[3],f[4],f[5],names[-1]))
print(nt,'samples with a typed name;',len(ROW),'typed names that differ somewhere',round(time.time()-t0),flush=True)
base={}
for v in ROW:
    r=None
    for q in (v,v[:1].upper()+v[1:]):
        x=n2t.get(q)
        if x is not None: r=[int(i) for i in x] if isinstance(x,(list,tuple,set)) else [int(x)]; break
    m=V[v].most_common(1)[0]
    base[v]=(r or [])+([m[0]] if m[1]>=5 and m[0] not in (r or []) else [])
OUT=[]; DOWN=[]
for v,L in ROW.items():
    if not base[v]: continue
    g=collections.defaultdict(list)
    for x in L: g[(re.sub(r'\d+','#',x[3])[:12],x[4][:4])].append(x)
    for k,M in g.items():
        done=set()
        for b in base[v]:
            Fb=up(b,'family') or b; Gb=up(b,'genus') or b
            for sgn,where in ((1,OUT),(-1,DOWN)):
                U=[x for x in M if 0<sgn*(x[1]-b)<1300 and x[0] not in done]; steps={x[1] for x in U}
                ge={up(t,'genus') or t for t in steps}
                if len(steps)>=3 and len(ge)>=2 and not any(b in lin(x[1]) for x in U[:50]): 
                    for x in U: where.append(x+(b,'counted '+('up' if sgn>0 else 'down'),len(steps))); done.add(x[0])
            for x in M:
                if x[0] in done: continue
                if (up(x[1],'family') or x[1])==Fb: continue
                r=rel(b,x[1])
                if r and r!='one digit wrong': OUT.append(x+(b,r,0)); done.add(x[0])
json.dump(OUT,open('census2.json','w',encoding='utf8'),ensure_ascii=False); json.dump(DOWN,open('census2_down.json','w',encoding='utf8'),ensure_ascii=False)
for nm,Z in (('UP and digits',OUT),('DOWN',DOWN)):
    print(nm,len(Z),collections.Counter(x[8] for x in Z)); C=collections.defaultdict(list)
    for x in Z: C[(x[0][:4],x[6][:26],x[7],x[8],re.sub(r'\d+','#',x[3])[:16],x[4][:4])].append(x)
    for k,M in sorted(C.items(),key=lambda kv:-len(kv[1]))[:95]: print(len(M),*k,'|',M[0][0],len({x[1] for x in M}),' / '.join(sorted({x[2][:18] for x in M})[:4]))
print(round(time.time()-t0))
