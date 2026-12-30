import collections
# control: 2,000 records get the name of a random record of another order
import numpy as np, json
from cmpall import *
R=load(); T=np.load('T.npy'); 
@njit(parallel=True,cache=True)
def one(q,m,h):
    o=np.full(len(m),999,np.int32); A=np.uint64(0x5555555555555555); B=np.uint64(0x3333333333333333); C=np.uint64(0x0F0F0F0F0F0F0F0F); E=np.uint64(0x0101010101010101)
    for j in prange(len(m)):
        if not h[j]: continue
        d=0
        for w in range(13):
            x=q[w]^m[j,w]; x=(x|(x>>np.uint64(1)))&A; x=(x&B)+((x>>np.uint64(2))&B); x=(x+(x>>np.uint64(4)))&C; d+=(x*E)>>np.uint64(56)
        o[j]=d
    return o

SKIP=[t for n in('Anthozoa','Hexacorallia','Octocorallia','Demospongiae','Hexactinellida','Calcarea','Homoscleromorpha') for t in nam.get(n,[])]
