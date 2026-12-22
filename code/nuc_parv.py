"""N. simplex CTG against its nearest relative with an assembled mitochondrial genome (Parvularia atlantis), and against the whole grid's best-matching genomes."""
import pickle,numpy as np,collections as C
D='F:/GenomeHunt/data/'; AA='ARNDCQEGHILKMFPSTWYV'; NC='TCAG'; COD=[a+b+c for a in NC for b in NC for c in NC]; IX={c:i for i,c in enumerate(COD)}; STD='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'; tr=dict(zip(COD,STD))
info,genes,P=pickle.load(open(D+'grid_info.pkl','rb')); G=np.load(D+'grid.npy',mmap_mode='r'); ix={tuple(g):i for i,g in enumerate(genes)}; n=[i for i,x in enumerate(info) if x['acc'].startswith('NC_020369')][0]; row=np.asarray(G[n])
M,_=pickle.load(open(D+'exch.pkl','rb')); pv={k:v[0] for k,v in M['Parvularia_AMOEBA'].items()}
S={tuple(genes[j]):COD[row[j]] for j in range(len(row)) if 0<=row[j]<64}; sh=[k for k in S if k in pv]; NEU=('TGA','ATA','AGA','AGG','AAA','AAG','CTG')
same=[tr[S[k]]==tr[pv[k]] for k in sh if S[k] not in NEU and pv[k] in tr and pv[k] not in NEU]; print('shared positions',len(sh),'same amino acid %.2f'%np.mean(same))
print('at the N. simplex CTG positions Parvularia has:'); 
for k,c in S.items():
    if c=='CTG': p=P[ix[k]]; print('  ',k,'usual',AA[p.argmax()],'%.2f'%p.max(),'->',pv.get(k,'not covered'))
def opp(c,A,B): return C.Counter(B[k] for k in A if A[k]==c and k in B)
bg=C.Counter(pv[k] for k in sh); N=len(sh)
for c in ('CTG','TTA','CTT','ATG','ATA'):
    o=opp(c,S,pv); m=sum(o.values()); f=lambda L:(sum(o[x] for x in L),round(m*sum(bg[x] for x in L)/N,1))
    print('N. simplex',c,'n',m,'opposite Met ATG (seen, chance)',f(['ATG']),'Leu',f(['TTA','TTG','CTA','CTT','CTC','CTG']),'Ile',f(['ATT','ATC','ATA']),o.most_common(6))
print('Parvularia own CTG opposite in N. simplex:',opp('CTG',pv,S),'| codon use Parvularia',{c:sum(v==c for v in pv.values()) for c in('CTG','CTA','CTT','CTC','TTA','TTG','ATG','AAG','AAA','TGA')})
own=C.Counter(); 
for k,c in pv.items():
    if c=='CTG' and k in ix: p=P[ix[k]]; own[AA[p.argmax()] if p.max()>.6 else 'variable']+=1
print('Parvularia CTG at conserved positions:',dict(own))
aa=np.array([ord(x) for x in STD]+[0],np.uint8)
for c in NEU+('TAA','TAG'): aa[IX[c]]=0
g=np.asarray(G); X=aa[np.where(g<0,64,g)]; y=X[n]; ok=(X>0)&(y>0); t=ok.sum(1); e=((X==y)&ok).sum(1); r=np.where(t>=1500,e/np.maximum(t,1),0); o=[i for i in np.argsort(-r) if i!=n][:60]; seen=[]; tot=C.Counter()
print('closest genomes with at least 1,500 shared positions, codon family at the 15 CTG positions (M = ATG, L = any Leu codon):'); cj=np.nonzero(row==IX['CTG'])[0]
for i in o:
    gn=info[i]['org'].split()[0]
    if gn in seen: continue
    seen.append(gn); z=[COD[c] if 0<=c<64 else '---' for c in g[i][cj]]; q=''.join('M' if c=='ATG' else 'L' if tr.get(c)=='L' else '-' if c=='---' else tr[c].lower() for c in z); tot.update(q); 
    if len(seen)<=16: print('  %.2f'%r[i],info[i]['org'][:30],info[i]['tax'][1:3],q)
    if len(seen)==20: break
print('  totals over 20 genera',dict(tot))
