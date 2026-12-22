"""Neighbour-swap scan of all mitochondrial genomes, group by group. For each codon: which one-letter neighbours does it trade places with above chance?
Flags a codon when its best-supported amino acid is not the one its deposited code table gives."""
import sys,re,pickle,numpy as np,collections as C,time
sys.path.insert(0,'tools'); from neighbour import *
t0=time.time(); G=np.load('data/grid.npy',mmap_mode='r'); info,genes,P=pickle.load(open('data/grid_info.pkl','rb'))
TT={int(m[1]):m[2] for m in re.finditer(r'\bid (\d+)\s*,\s*ncbieaa\s+"([^"]+)"',open('data/sponge/gc_live.prt').read())}
cov=np.array([(G[i]>=0).sum() for i in range(len(info))]); T=C.defaultdict(list)
for i,x in enumerate(info):
    if cov[i]<1500: continue
    for d,t in enumerate(x['tax']): T[t].append(i)
rng=np.random.default_rng(0); MAX=16; groups=[]; seen=set()
for t,m in T.items():
    if len(m)<4: continue
    if len(m)>1500: continue
    gen=C.defaultdict(list)
    for i in m: gen[info[i]['org'].split()[0]].append(i)
    pick=[]; pools=[list(rng.permutation(v)) for v in gen.values()]; rng.shuffle(pools) if len(pools)>1 else None
    while len(pick)<MAX and any(pools):
        for p in pools:
            if p and len(pick)<MAX: pick.append(int(p.pop()))
    k=frozenset(m)
    if k in seen: continue
    seen.add(k); groups.append((t,len(m),pick))
print('groups',len(groups),flush=True); out=[]
for t,n,pick in groups:
    g=np.array(G[pick]); g=g[:,(g>=0).sum(0)>1]; O,E=swapmats(g); tb=C.Counter(info[i]['tt'] for i in pick); tab=TT.get(tb.most_common(1)[0][0],STD)
    off=O.sum()-np.trace(O); 
    for w in COD:
        a=IX[w]; own=tab[a]; q=C.defaultdict(lambda:[0,0,[]])
        for z in NEAR[w]:
            b=IX[z]; x=q[tab[b]]; x[0]+=O[a,b]; x[1]+=E[a,b]; x[2].append(z)
        r={k:((v[0]+.5)/(v[1]+.5),v[0],v[1],v[2]) for k,v in q.items()}
        out.append((t,n,len(pick),dict(tb),w,own,r,int((g==a).sum())))
pickle.dump(out,open('data/scan_neighbour.pkl','wb')); print('rows',len(out),'%.0f s'%(time.time()-t0))
