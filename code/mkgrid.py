"""One big table: 18,016 mitochondrial genomes by shared protein position, holding the raw codon."""
import pickle,numpy as np,time
t0=time.time(); d=pickle.load(open('data/mito_codons.pkl','rb')); info=d[0]; del d; res={}
genes=[]; base={}; n=0; parts=[]
for x in 'ABC':
    a=pickle.load(open(f'data/mito_aln_{x}.pkl','rb'))
    for g,v in a.items(): base[g]=n; genes+=[(g,j) for j in range(len(v['p']))]; n+=len(v['p']); parts.append((g,v['cols'],v['cod'],v['gi'],v['p']))
G=np.full((len(info),n),-1,np.int8); P=np.zeros((n,20),np.float32)
for g,c,k,gi,p in parts:
    ok=(c>=0)&(k>=0)&(k<64); G[gi[ok],base[g]+c[ok]]=k[ok]; P[base[g]:base[g]+len(p)]=p
np.save('data/grid.npy',G); pickle.dump((info,genes,P),open('data/grid_info.pkl','wb')); print(G.shape,'filled %.2f'%(G>=0).mean(),'genes',list(base),'%.0f s'%(time.time()-t0))
