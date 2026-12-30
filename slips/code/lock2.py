import gzip,re,json,pickle,collections,numpy as np
z=np.load('lock.npz'); W=collections.defaultdict(list); [W[int(a)].append(int(b)) for a,b in zip(z['want'],z['gi'])]
G=collections.defaultdict(list); n=0
for l in gzip.open('samples.tsv.gz','rt',encoding='utf8',errors='replace'):
    n+=1
    if n in W:
        f=l.rstrip('\n').split('\t')
        for g in W[n]: G[g].append((f[0],int(f[1]),f[2],f[3],f[6],f[5],f[7][:200],f[4]))
par,rank,mer,sci,n2t,com=pickle.load(open('../stow/size/tax/names.pkl','rb')); del n2t,com
def up(t,w):
    k=0;t=mer.get(t,t)
    while t not in (None,1) and k<60:
        if rank.get(t)==w: return t
        t=par.get(t);k+=1
bad=re.compile(r'\bsp\.|Candidatus|uncultured|bacterium|\d{3}|CAG|endosymb'); S=[]
for g,r in G.items():
    by={}
    for x in r:
        w=x[2].replace('[','').replace(']','').split(); w=w[0].lower() if w else '~'; by.setdefault(x[1],[x[2],False]); by[x[1]][1]|= w in (x[3]+' '+x[4]+' '+re.sub(r'scientific_name=[^;]*','',x[6])).lower()
    ge={up(t,'genus') or -t for t in by}; fa={up(t,'family') or -t for t in by}
    good=sum(not bad.search(v[0]) for v in by.values())/len(by); men=sum(v[1] for v in by.values())/len(by)
    S.append(dict(k=len(by),n=len(r),gen=len(ge),fam=len(fa),good=round(good,2),men=round(men,2),t0=min(by),t1=max(by),rows=sorted(r,key=lambda x:x[1])))
json.dump(S,open('lock2.json','w',encoding='utf8'),ensure_ascii=False)
Z=[s for s in S if s['fam']>=2 and s['good']>=0.5 and s['men']<=0.4]; Z.sort(key=lambda s:-s['k']); print(len(S),len(Z))
known=set(json.load(open('census.json',encoding='utf8')) and [x[0] for x in json.load(open('census.json',encoding='utf8'))]); m=0
for s in Z:
    r=s['rows']; kn=sum(x[0] in known for x in r)/len(r)
    if kn>0.3: continue
    m+=1
    if m<=75: print('k',s['k'],'n',s['n'],'fam',s['fam'],'m',s['men'],s['t0'],s['t1'],r[0][0],r[0][7][:7],r[0][5][:16],'|',r[0][2][:22],'/',r[-1][2][:22],'|',r[0][3][:22],'|',r[-1][3][:22],'|',r[0][4][:14])
print(m)
