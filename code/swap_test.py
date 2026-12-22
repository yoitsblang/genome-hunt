"""Swap test. For each genome, look only at codon pairs opposite each other in two genomes; no codon is assigned a meaning.
A) AAG<->AAA swaps versus AAG<->ATG swaps, in the claimed clade and in every normal fungus pair we can align.
B) Twin test: whose 'partner' distribution does AAG share: ATG's, AAA's, TTA's, ...? Partners come from genomes outside the clade."""
import pickle,itertools,collections as C,numpy as np
M,cons=pickle.load(open('work/data/exch.pkl','rb'))
B='TCAG'; COD=[a+b+c for a in B for b in B for c in B]; ix={c:i for i,c in enumerate(COD)}
CL=['Terramyces_JEL0728','Boothiomyces_JEL0838','Boothiomyces_PLAUS21','Globomyces_JEL0801','Kappamyces_JEL0680','Kappamyces_JEL0829']
print('A) inside the clade, every aligned column')
tot=C.Counter(); totv=C.Counter()
for a,b in itertools.combinations(CL,2):
    r=C.Counter(); 
    for k in M[a].keys()&M[b].keys():
        x,y=M[a][k][0],M[b][k][0]
        if 'AAG' in(x,y) and x!=y: r[y if x=='AAG' else x]+=1; totv[(y if x=='AAG' else x)]+=k not in cons
    tot+=r; print('  ',a,b,'shared',len(M[a].keys()&M[b].keys()),'AAG vs ATG',r['ATG'],'| AAG vs AAA',r['AAA'],'| other',sum(r.values())-r['ATG']-r['AAA'])
print('   total',tot.most_common(12),'| AAA:',tot['AAA'],'\n   variable columns only',totv.most_common(8),'| AAA:',totv['AAA'])
print('   to outgroups:'); 
for o in('Homolaphlyctis','Parvularia_AMOEBA'):
    r=C.Counter()
    for a in CL:
        for k in M[a].keys()&M[o].keys():
            if M[a][k][0]=='AAG': r[M[o][k][0]]+=1
    print('   ',o,r.most_common(8),'AAA',r['AAA'],'AAG',r['AAG'])
print('B) twin test: partners in Homolaphlyctis + Parvularia; log-likelihood of AAG partners under each codon\'s partner distribution')
def part(gs,outs):
    P=np.zeros((64,64))
    for a in gs:
        for o in outs:
            for k in M[a].keys()&M[o].keys(): P[ix[M[a][k][0]], ix[M[o][k][0]]]+=1
    return P
for lab,gs in [('all six',CL)]+[(g,[g]) for g in CL]:
    P=part(gs,['Homolaphlyctis','Parvularia_AMOEBA']); bg=(P.sum(0)+.5)/(P.sum()+32); q=P[ix['AAG']]; L=[]
    for c in range(64):
        if COD[c]=='AAG' or P[c].sum()<15: continue
        L.append(((q*np.log((P[c]+20*bg)/(P[c].sum()+20))).sum()-(q*np.log(bg+1e-9)).sum(),COD[c]))
    L.sort(reverse=True); print('  ',lab,'n',int(q.sum()),' '.join(f'{c}:{v:.1f}' for v,c in L[:5]),'... AAA %.1f'%dict((c,v) for v,c in L).get('AAA',float('nan')))
