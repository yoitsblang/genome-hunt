import json,collections,time
from tax import *
Y=json.load(open('tiles.json')); t0=time.time(); A=collections.defaultdict(dict); nr=0; org={}; low=collections.Counter()
for j in range(4):
    for d in('w1','w2'):
        with open(f'../res/meal{j}_{d}.tsv',encoding='utf8',errors='replace') as f:
            next(f)
            for l in f:
                p=l.rstrip('\n').split('\t'); nr+=1; c=float(p[3])
                if c<60: continue
                g=p[0][0]; i=int(p[0][1:]); B=p[1]; org[B]=(p[6],p[5])
                A[B].setdefault(i,{})[g]=(c,float(p[2]))
print(nr,'rows',len(A),'assemblies with a >=60% piece',round(time.time()-t0),'s',flush=True)
out=[]; C=collections.Counter()
for B,h in A.items():
    bt=tid(org[B][0]); bl=line(bt); K=bl.get('K','?')
    if K!='animal': C['assembly is '+K]+=1
    fam={}
    for i,g in h.items():
        al=line(tid(Y[i][0],True)); 
        if not al: C['A unknown']+=1; continue
        f=al.get('family') or al.get('genus'); s=(max(x[0] for x in g.values()),sum(x[1] for x in g.values()))
        if f not in fam or s>fam[f][0]: fam[f]=(s,i,g,al)
    for f,(s,i,g,al) in fam.items():
        if K=='animal' and al.get('order')==bl.get('order') and al.get('order'): continue
        if K=='animal' and al.get('family')==bl.get('family') and al.get('family'): continue
        out.append(dict(B=B,Bn=org[B][0],Bs=org[B][1],Bt=bt,K=K,i=i,A=Y[i][0],Aacc=Y[i][1],g=g,al=al,bl=bl))
json.dump(out,open('pairs.json','w')); print(len(out),'pairs with another order'); print(collections.Counter(o['K'] for o in out)); print(C.most_common(8))
print(collections.Counter(o['A'] for o in out).most_common(40))
