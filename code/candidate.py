"""Second line of evidence for flagged codons: which amino acid does the rest of life have where this codon sits? One line per genome."""
import sys,pickle,numpy as np,collections as C
sys.path.insert(0,'tools'); from neighbour import *
AA='ARNDCQEGHILKMFPSTWYV'; G=np.load('data/grid.npy',mmap_mode='r'); info,genes,P=pickle.load(open('data/grid_info.pkl','rb')); mx=P.max(1); cn=np.array([AA[i] for i in P.argmax(1)])
for a in sys.argv[1:]:
    tax,cods=a.split(':'); idx=[i for i,x in enumerate(info) if tax in x['tax'] or x['org'].startswith(tax)]; g=np.array(G[idx]); print(f'\n### {tax}: {len(idx)} genomes'); 
    if len(idx)<=200: O,E=swapmats(g[np.argsort(-(g>=0).sum(1))[:16]])
    for w in cods.split(','):
        iw=IX[w]; hit=(g==iw); col=hit.any(0); f=C.Counter(cn[col&(mx>.6)]); f8=C.Counter(cn[col&(mx>.8)]); print(f' {w}: distinct positions >60% conserved {sum(f.values())} {dict(f.most_common(6))} | >80% {dict(f8.most_common(5))}'); print('    swaps:',show(w,O,E,6))
    for i,r in list(zip(idx,g))[:26]:
        s=[]
        for w in cods.split(','):
            m=r==IX[w]; t=C.Counter(cn[m&(mx>.6)]); s.append(f'{w} n={m.sum()} '+' '.join(f'{x}{n}' for x,n in t.most_common(4)))
        print('   ',info[i]['acc'],info[i]['org'][:34].ljust(34),'table',info[i]['tt'],'|',' | '.join(s))
