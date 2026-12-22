"""Whose reads cover the N. simplex CTG positions in the 'relative' samples? Each covering piece against all 18,015 genomes, amino acids, nine variable codons left out."""
import sys,pickle,numpy as np,collections as C
D='F:/GenomeHunt/data/'; NC='TCAG'; COD=[a+b+c for a in NC for b in NC for c in NC]; IX={c:i for i,c in enumerate(COD)}; STD='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
info,genes,P=pickle.load(open(D+'grid_info.pkl','rb')); G=np.load(D+'grid.npy',mmap_mode='r'); ix={tuple(g):i for i,g in enumerate(genes)}
aa=np.array([ord(x) for x in STD]+[0],np.uint8); 
for c in('TGA','ATA','AGA','AGG','AAA','AAG','CTG','TAA','TAG'): aa[IX[c]]=0
n=[i for i,x in enumerate(info) if x['acc'].startswith('NC_020369')][0]; row=np.asarray(G[n]); ctg=[j for j in range(len(row)) if row[j]==IX['CTG']]
for f in sys.argv[1:]:
    d=pickle.load(open(f,'rb')); print('==',d['run']); done=set()
    for h in sorted(d['hits'],key=lambda h:-h['len']):
        js=np.array([ix.get((h['gene'],j),-1) for j in h['cols']]); cs=np.array([IX.get(c,64) for c in h['cods']]); k=js>=0; js,cs=js[k],cs[k]; at=[(genes[j],COD[c]) for j,c in zip(js,cs) if j in ctg]
        if not at: continue
        X=aa[np.where(G[:,js]<0,64,G[:,js])]; y=aa[cs]; ok=(X>0)&(y>0); t=ok.sum(1); e=((X==y)&ok).sum(1); full=t>=.7*(y>0).sum(); r=np.where(full,e/np.maximum(t,1),0); o=np.argsort(-r)[:1]; seen=[]; 
        for i in np.argsort(-r):
            nm=info[i]['org']
            if nm.split()[0] not in [s[1].split()[0] for s in seen]: seen.append((round(float(r[i]),2),nm,info[i]['tax'][1] if len(info[i]['tax'])>1 else ''))
            if len(seen)==3: break
        print('  ',h['len'],'bp cov',h['cov'],at,'| compared',int((y>0).sum()),'| N. simplex %.2f'%r[n],'| best',seen)
