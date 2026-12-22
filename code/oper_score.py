"""Operculomyces, all AAG codons, not only those at conserved positions: which meaning explains them best? Same one-genome test as ata_profile.py.
Run on the assigned contigs, then again with the unassigned ones added (they may be other genes of the same fungus, or another organism)."""
import pickle,sys,collections as C,numpy as np
D='F:/GenomeHunt/data/'; AA='ARNDCQEGHILKMFPSTWYV'
info,genes,P=pickle.load(open(D+'grid_info.pkl','rb')); IXG={tuple(g):i for i,g in enumerate(genes)}
FAM={'Met':['ATG'],'Lys':['AAA'],'Leu':['TTA','TTG','CTA','CTT','CTC'],'Ile':['ATT','ATC','ATA'],'Phe':['TTT','TTC'],'Asn':['AAT','AAC'],'Arg':['AGA','CGT','CGA'],'Ser':['TCA','TCT','AGT','AGC'],'Thr':['ACA','ACT'],'Val':['GTA','GTT'],'Gln':['CAA'],'Tyr':['TAT','TAC']}
d=pickle.load(open(D+'asm/'+sys.argv[1],'rb')); 
def run(groups):
    mp={}
    for h in sorted([h for h in d['hits'] if h['assign'] in groups],key=lambda h:-h['cov']*h['len']):
        for j,c in zip(h['cols'],h['cods']):
            if (h['gene'],j) in IXG: mp.setdefault((h['gene'],j),c)
    ks=list(mp); cs=np.array([mp[k] for k in ks]); Q=P[[IXG[k] for k in ks]]; L=[]
    for a,f in FAM.items():
        k=np.isin(cs,f); q=Q[k].mean(0) if k.sum()>=3 else np.full(20,.05); q=(q+2e-3)/(q+2e-3).sum(); L.append(np.log(q))
    A=cs=='AAG'; X=Q[A]@np.array(L).T; s=X.sum(0); F=list(FAM); rng=np.random.default_rng(1); W=C.Counter(F[X[rng.integers(0,len(X),len(X))].sum(0).argmax()] for _ in range(2000))
    print(groups,'columns',len(ks),'AAG',int(A.sum()),[(F[i],round(float(s[i]),1)) for i in np.argsort(-s)[:5]],'Lys',round(float(s[F.index('Lys')]),1),'resamplings',dict(W.most_common(4)))
run(('Rhizophydiales',)); run(('unclear',)); run(('Rhizophydiales','unclear'))
print('unassigned pieces with AAG at a conserved position:')
for h in d['hits']:
    if h['assign']!='unclear': continue
    for j,c in zip(h['cols'],h['cods']):
        i=IXG.get((h['gene'],j))
        if c=='AAG' and i is not None and P[i].max()>.6: print('  ',h['gene'],j,AA[P[i].argmax()],'%.2f'%P[i].max(),h['len'],'bp cov',h['cov'],'score',round(h['score']),h['top'][:2])
M,_=pickle.load(open(D+'exch.pkl','rb')); mp={}
for h in sorted([h for h in d['hits'] if h['assign']=='Rhizophydiales'],key=lambda h:-h['cov']*h['len']):
    for j,c in zip(h['cols'],h['cods']): mp.setdefault((h['gene'],j),c)
t=C.Counter(); e=C.Counter(); bg=C.Counter(); n=0
for nm,mm in M.items():
    if 'Parvul' in nm: continue
    for k,c in mp.items():
        if k in mm:
            bg[mm[k][0]]+=1; n+=1
            if c=='AAG': t[mm[k][0]]+=1
na=sum(t.values()); print('opposite its AAG in the known genomes:',t.most_common(9),'| expected by chance ATG %.1f AAA %.1f'%(na*bg['ATG']/n,na*bg['AAA']/n))
