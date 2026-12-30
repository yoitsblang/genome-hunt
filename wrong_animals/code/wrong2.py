import numpy as np, collections, json, re
from cmpall import load
from tax import *
from rule import *
R=load(); T=np.load('T.npy'); Z={g:np.load(f'near_{g}.npz') for g in 'cb'}
SK={t for n in('Anthozoa','Demospongiae','Hexactinellida','Calcarea','Homoscleromorpha') for t in nam.get(n,[])}
rec=collections.defaultdict(dict); und=[]
for g in 'cb':
    D,W=Z[g]['D'],Z[g]['W']
    for i in range(len(R)):
        k=3 if D[i,3]<=D[i,4] else 4; d=int(D[i,k])
        if d>8 or T[i,2]==0 or T[i,4] in SK: continue
        j=int(W[i,k])
        if T[j,2]==0: continue
        a=(d,int(min(D[i,1],D[i,2])),int(D[i,0]),int(min(D[j,1],D[j,2])),int(D[j,0])); v=decide(*a)
        if v=='wrong': rec[i][g]=(j,)+a
        elif v=='undecided' and (a[1]>=40 and a[3]>=40): und.append((g,i,j,a))
L=[]
for i,v in rec.items():
    sp,a,un,Ln,cc=R[i]; t='WHOLE' if len(v)==2 else('STITCHED' if len(cc)==2 else 'ONE GENE'); j=list(v.values())[0][0]
    L.append(dict(type=t,unv=un,sp=sp,acc=a,len=Ln,is_=R[j][0],is_acc=R[j][1],ord=nm(T[i,3]),iord=nm(T[j,3]),fam=nm(T[i,2]),ifam=nm(T[j,2]),cl=nm(T[i,4]),icl=nm(T[j,4]),d={g:x[1:] for g,x in v.items()},i=i,j=j))
print(len(L),collections.Counter((x['type'],x['unv']) for x in L)); json.dump(L,open('wrong2.json','w'),indent=0)
print(len({(x['sp'],x['is_']) for x in L if not x['unv']}),'different cases not marked;',sum(x['acc'].startswith('NC_') for x in L),'reference records')
seen=set()
for x in sorted(L,key=lambda x:(x['unv'],x['cl'],x['ord'],x['sp'],not x['acc'].startswith('NC_'))):
    print(('U ' if x['unv'] else '')+x['type'][:5],'|',x['sp'][:30],x['acc'],f"[{x['ord'][:13]}] = {x['is_'][:28]} {x['is_acc']} [{x['iord'][:13]}]",' '.join(g+','.join(map(str,v)) for g,v in x['d'].items()))
print('undecided:'); s=set()
for g,i,j,a in und:
    k=(g,)+tuple(sorted((R[i][0],R[j][0])))
    if k in s: continue
    s.add(k); print(g,R[i][0][:28],R[i][1],nm(T[i,3])[:12],'~',R[j][0][:28],R[j][1],nm(T[j,3])[:12],a)
