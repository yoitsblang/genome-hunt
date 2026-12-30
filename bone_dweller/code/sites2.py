import collections,json,csv,sys,io
import contextlib
with contextlib.redirect_stdout(io.StringIO()):
    from sites import H,A,SM,al
def by(a,x,y,need=3):
    t=collections.Counter()
    for i,d in H[a].items():
        if x<=i<y:
            for k,c in d.items():
                if c>=20 and k in A: t[(A[k][1],A[k][2],k)]+=1
    B=collections.Counter()
    for (p,s,k),n in t.items(): B[(p,s)]=max(B[(p,s)],n)
    return {k for k,n in B.items() if n>=need}
seen={k for a in H for d in H[a].values() for k in d}; idx={(A[k][1],A[k][2]) for k in seen if k in A}
G={'tooth':'tooth or bone','bone':'tooth or bone','rib':'tooth or bone','dental calculus':'dental calculus','lake sediment':'old mud, ice, soil','sediment':'old mud, ice, soil','marine sediment':'old mud, ice, soil','permafrost':'old mud, ice, soil','shallow marine sediment':'old mud, ice, soil','palaeofaeces':'old dung','midden':'old dung'}
for nm,q in(('duck',('PQ723595',15500,19300)),('S. roseum',('SR',0,10**9)),('Scarlett',('PQ723602',13200,14600))):
    for need in((3,1) if nm!='Scarlett' else (2,1)):
        S=by(*q,need); M=collections.Counter(); N=collections.Counter(); I=collections.Counter()
        for x in al:
            r=SM.get(x)
            if not r: continue
            m=G.get(r.get('material') or r.get('sample_material'),'other'); N[m]+=1; M[m]+=x in S; I[m]+=x in idx
        print(nm,'tiles>=',need,{m:(M[m],I[m],N[m]) for m in N})
