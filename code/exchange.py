"""Codon exchange test: between two genomes, which codons sit opposite AAG? Synonymous codons swap freely, so this needs no amino-acid profile call.
Aligned columns come from rawtest maps. 'variable' columns are those where no amino acid holds 60% in the profile, so they were NOT used in the original claim."""
import pickle,collections as C,itertools,glob,sys
STD={}; B='TCAG'
for i,a in enumerate('FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'): STD[B[i//16]+B[i//4%4]+B[i%4]]=a
M={}
for f in('r1','r2'):
    d=pickle.load(open(f'work/data/asm/{f}.pkl','rb')); M.update(d)
print({k:len(v) for k,v in M.items()})
import re
pre=open('work/tools/relatives.py').read().split("seqs={};")[0]; av=sys.argv; sys.argv=['x']; exec(pre.replace('@njit(cache=True)','@njit')); sys.argv=av
cons={(f,j) for f in res for j in range(len(res[f]['p'])) if res[f]['p'][j].max()>.6}
for k in M:
    c=C.Counter(v[0] for v in M[k].values()); print(k,'AAG',c['AAG'],'AAA',c['AAA'],'ATG',c['ATG'],'ATA',c['ATA'],'of',sum(c.values()))
def opp(a,b,cod,which):
    r=C.Counter()
    for k in M[a].keys()&M[b].keys():
        if which=='var' and k in cons or which=='con' and k not in cons: continue
        x,y=M[a][k][0],M[b][k][0]
        if x==cod: r[y]+=1
    return r
pickle.dump((M,cons),open('work/data/exch.pkl','wb'))
names=list(M); 
for a,b in itertools.permutations(names,2):
    ra=opp(a,b,'AAG','all')
    if sum(ra.values())>=8 and ra['AAG']<sum(ra.values()):
        v=opp(a,b,'AAG','var'); print(a,'->',b,'| AAG opposite',dict(ra.most_common(7)),'| variable columns only',dict(v.most_common(6)))
