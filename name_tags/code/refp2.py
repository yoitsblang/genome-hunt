import json,pickle,re
P=json.load(open('ref/pairs.json')); R={r['acc']:r for r in json.load(open('ref/ref.json'))}; T=pickle.load(open('size/tax/names.pkl','rb'))
par,rank=T[0],T[1]
if isinstance(T,dict): par,rank=T['par'],T['rank']
nm=T['sci'] if isinstance(T,dict) else T[3]
def fam(t,want='family'):
    t=int(t)
    for _ in range(60):
        r=rank.get(t) if hasattr(rank,'get') else rank[t]
        if r==want: return nm.get(t) if hasattr(nm,'get') else nm[t]
        p=par.get(t) if hasattr(par,'get') else par[t]
        if p in (None,t,1): return None
        t=p
    return None
F={x['acc'] for x in json.load(open('ref/k.json'))}; n=0
for x in P:
    a,b=fam(R[x[1]]['taxid']),fam(R[x[3]]['taxid']); g1,g2=fam(R[x[1]]['taxid'],'genus'),fam(R[x[3]]['taxid'],'genus')
    if a!=b and x[0]>=.5: n+=1; print(x[0],x[1],x[2],'(%s)'%a,'*' if x[1] in F else '','=',x[3],x[4],'(%s)'%b,'*' if x[3] in F else '')
print(n)
