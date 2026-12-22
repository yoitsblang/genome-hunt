"""Neighbour-swap test: how often does a codon trade places with each codon one letter away, compared with chance? Same-meaning neighbours trade far above chance.
Needs related genomes laid on shared protein positions. Uses no amino-acid meaning at all."""
import itertools,numpy as np
NC='TCAG'; COD=[a+b+c for a in NC for b in NC for c in NC]; STD='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'; aa=dict(zip(COD,STD)); IX={c:i for i,c in enumerate(COD)}
NEAR={w:[w[:i]+b+w[i+1:] for i in range(3) for b in NC if b!=w[i]] for w in COD}
def grid(maps):
    cols=sorted({k for m in maps for k in m}); ci={k:i for i,k in enumerate(cols)}; G=np.full((len(maps),len(cols)),-1,np.int16)
    for a,m in enumerate(maps):
        for k,c in m.items():
            if c in IX: G[a,ci[k]]=IX[c]
    return G,cols
def swapmats(G):
    O=np.zeros((64,64)); E=np.zeros((64,64))
    for a,b in itertools.combinations(range(len(G)),2):
        ok=(G[a]>=0)&(G[b]>=0); n=ok.sum()
        if n<200: continue
        x=G[a][ok].astype(np.int64); y=G[b][ok].astype(np.int64); M=np.bincount(x*64+y,minlength=4096).reshape(64,64); O+=M+M.T; e=np.outer(np.bincount(x,minlength=64),np.bincount(y,minlength=64))/n; E+=e+e.T
    return O,E
def show(w,O,E,k=9):
    r=[(O[IX[w],IX[z]]/E[IX[w],IX[z]] if E[IX[w],IX[z]]>0 else 0,z) for z in NEAR[w]]; return '  '.join(f'{z}({aa[z]}) {v:.1f} [{O[IX[w],IX[z]]:.0f}, chance {E[IX[w],IX[z]]:.0f}]' for v,z in sorted(r,reverse=True)[:k])
