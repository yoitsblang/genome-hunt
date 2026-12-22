"""Stress test of the twin result. Partners now come from all ordinary RefSeq fungi (not two outgroups). Drop each gene, use only variable columns, bootstrap whole columns, and run the same test on ordinary codons as a check that it can say 'no'."""
import pickle,collections as C,numpy as np
rng=np.random.default_rng(3); M,cons=pickle.load(open('work/data/exch.pkl','rb')); G,F=pickle.load(open('work/data/mito_codons.pkl','rb')); NC='TCAG'; COD=[a+b+c for a in NC for b in NC for c in NC]; ix={c:i for i,c in enumerate(COD)}
res={}
for x in 'ABC': res.update(pickle.load(open(f'work/data/mito_aln_{x}.pkl','rb')))
fun=np.array([i for i,g in enumerate(G) if 'Fungi' in g['tax'] and 'Rhizophydium' not in g['org'] and not any('ales' in t and 'Saccharomycet' in t for t in g['tax'])]); fam={i:(G[i]['tax']+['?'])[:9][-1] for i in fun}
W=C.Counter(fam.values()); Q={}
for f,r in res.items():
    if f in('nad6','nad4l','atp8'): continue
    k=np.isin(r['gi'],fun)&(r['cols']>=0)&np.repeat(r['sc']>60,np.diff(r['off']))&(r['cod']<64); w=np.array([1/W[fam[g]] for g in r['gi'][k]]); A=np.zeros((len(r['p']),64)); np.add.at(A,(r['cols'][k],r['cod'][k]),w)
    for j in np.nonzero(A.sum(1)>3)[0]: Q[(f,int(j))]=A[j]/A[j].sum()
print('ordinary fungi used',len(fun),'columns',len(Q))
CL=['Terramyces_JEL0728','Boothiomyces_JEL0838','Boothiomyces_PLAUS21','Globomyces_JEL0801','Kappamyces_JEL0680','Kappamyces_JEL0829']; AAs=dict(zip(COD,'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
def twin(gs,cod='AAG',use=lambda k:True,boot=False,pool=None):
    P=np.zeros((64,64))
    for g in gs:
        for k,v in M[g].items():
            if k in Q and use(k): P[ix[v[0]]]+=Q[k]
    if boot: 
        q=np.zeros(64); ks=[(g,k) for g in gs for k,v in M[g].items() if v[0]==cod and k in Q and use(k)]; cols=sorted({k for _,k in ks}); m=C.Counter(rng.integers(0,len(cols),len(cols)).tolist()); mm={cols[i]:n for i,n in m.items()}
        for g,k in ks: q+=mm.get(k,0)*Q[k]
    else: q=P[ix[cod]].copy()
    P[ix[cod]]=0; bg=(P.sum(0)+.5)/(P.sum()+32); L={}
    for c in range(64):
        n=P[c].sum()
        if COD[c]!=cod and n>=8: L[COD[c]]=float((q*(np.log((P[c]+10*bg)/(n+10))-np.log(bg))).sum())
    return sorted(L.items(),key=lambda x:-x[1]),q.sum()
def show(lab,*a,**k):
    L,n=twin(*a,**k); print(f'{lab:34s} n {n:4.0f}',' '.join(f'{c}({AAs[c]}):{v:.1f}' for c,v in L[:4]),'| AAA %.1f'%dict(L).get('AAA',float('nan')))
show('all six',CL)
for g in CL: show(g,[g])
show('all six, variable columns',CL,use=lambda k:k not in cons)
for f in sorted({k[0] for k in Q}): show('all six without '+f,CL,use=lambda k,f=f:k[0]!=f)
show('Globomyces without cox1',['Globomyces_JEL0801'],use=lambda k:k[0]!='cox1'); show('Globomyces variable columns',['Globomyces_JEL0801'],use=lambda k:k not in cons)
for g,lab in((CL,'all six'),(['Globomyces_JEL0801'],'Globomyces')):
    w=C.Counter(twin(g,boot=True)[0][0][0] for _ in range(1000)); print('bootstrap over columns, winner in 1000 tries',lab,dict(w))
print('sanity: same test on codons whose meaning is not in doubt'); ok=t=0
for g in CL+['Homolaphlyctis','Parvularia_AMOEBA']:
    n=C.Counter(v[0] for v in M[g].values())
    for c in COD:
        if n[c]>=16 and AAs[c]!='*' and sum(n[x]>=8 for x in COD if x!=c and AAs[x]==AAs[c]): 
            L,_=twin([g],cod=c); t+=1; ok+=AAs[L[0][0]]==AAs[c]
print('codons with a same-meaning twin available:',t,'| twin has the listed meaning:',ok)
for g in('Homolaphlyctis','Parvularia_AMOEBA'): show(g+' (AAG)',[g])
