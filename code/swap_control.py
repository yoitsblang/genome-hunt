"""Control for the swap test: the same count in ordinary fungi. For each RefSeq fungal genome, compare with up to 6 others of the same order (other species)
and count what sits opposite AAG when it is not AAG. No codon is given a meaning."""
import pickle,collections as C,numpy as np,random
random.seed(1); G,F=pickle.load(open('work/data/mito_codons.pkl','rb')); NC='TCAG'; COD=[a+b+c for a in NC for b in NC for c in NC]
res={}
for x in 'ABC': res.update(pickle.load(open(f'work/data/mito_aln_{x}.pkl','rb')))
fun={i for i,g in enumerate(G) if 'Fungi' in g['tax']}; print('fungal records',len(fun),'example tax',G[next(iter(fun))]['tax'])
mp=C.defaultdict(dict)
for f,r in res.items():
    if f in('nad6','nad4l','atp8'): continue
    keep=np.isin(np.repeat(r['gi'][r['off'][:-1]],np.diff(r['off'])) if len(r['gi'])!=len(r['cod']) else r['gi'],list(fun))&(r['cols']>=0)&np.repeat(r['sc']>60,np.diff(r['off']))
    gi=r['gi'][keep]
    for g,c,j in zip(gi.tolist(),r['cod'][keep].tolist(),r['cols'][keep].tolist()):
        if c<64: mp[g][(f,j)]=COD[c]
order=lambda g:next((t for t in G[g]['tax'] if t.endswith('ales')),None)
by=C.defaultdict(list)
for g in mp:
    if len(mp[g])>1200 and order(g): by[order(g)].append(g)
rows=[]
for o,L in by.items():
    for g in L:
        others=[h for h in L if G[h]['org']!=G[g]['org']]; random.shuffle(others); r=C.Counter()
        for h in others[:6]:
            for k in mp[g].keys()&mp[h].keys():
                if mp[g][k]=='AAG' and mp[h][k]!='AAG': r[mp[h][k]]+=1
        if sum(r.values())>=20: rows.append((r['ATG']/max(1,r['ATG']+r['AAA']),r['ATG'],r['AAA'],sum(r.values()),G[g]['org'],G[g]['acc'],o))
rows.sort(reverse=True); print('genomes with at least 20 AAG swaps',len(rows),'in',len({r[-1] for r in rows}),'orders')
A=sum(r[1] for r in rows); K=sum(r[2] for r in rows); T=sum(r[3] for r in rows); print(f'normal fungi: AAG opposite ATG {A}, opposite AAA {K}, all swaps {T} -> ATG share of the two {A/(A+K):.3f}')
print('highest ATG share:'); [print('  %.2f'%r[0],*r[1:]) for r in rows[:12]]
q=[r[0] for r in rows]; print('median %.3f  99th percentile %.3f  max %.3f'%(np.median(q),np.percentile(q,99),max(q)),'| claimed clade 216/(216+2) = %.3f'%(216/218))
pickle.dump(rows,open('work/data/swap_control.pkl','wb'))
