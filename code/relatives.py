"""Annotation-free check of raw relative genomes: 6-frame translate, find best local hits of each gene profile, count codon vs conserved column."""
import pickle,numpy as np,collections as C,sys,os
os.environ['NUMBA_NUM_THREADS']='4'
from numba import njit
AA='ARNDCQEGHILKMFPSTWYV'; NC='TCAG'; COD=[a+b+c for a in NC for b in NC for c in NC]
STD='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
BG=np.array([.07,.03,.04,.03,.012,.025,.03,.065,.025,.085,.15,.03,.05,.08,.045,.085,.06,.022,.04,.065]); BG/=BG.sum()
@njit(cache=True)
def local(S,q,go,ge):
    n=len(q); L=S.shape[0]; H=np.zeros((n+1,L+1),np.float32); E=np.zeros((n+1,L+1),np.float32); F=np.zeros((n+1,L+1),np.float32); T=np.zeros((n+1,L+1),np.int8); b=0.;bi=0;bj=0
    for i in range(1,n+1):
        for j in range(1,L+1):
            E[i,j]=max(H[i,j-1]-go,E[i,j-1]-ge); F[i,j]=max(H[i-1,j]-go,F[i-1,j]-ge); d=H[i-1,j-1]+S[j-1,q[i-1]]
            m=max(0.,d,E[i,j],F[i,j]); H[i,j]=m; T[i,j]=0 if m<=0 else 1 if m==d else 2 if m==E[i,j] else 3
            if m>b: b=m;bi=i;bj=j
    out=-np.ones(n,np.int64); i=bi;j=bj
    while i>0 and j>0 and T[i,j]!=0:
        if T[i,j]==1: out[i-1]=j-1;i-=1;j-=1
        elif T[i,j]==2: j-=1
        else: i-=1
    return b,out
res={}
for x in 'ABC': res.update(pickle.load(open(f'work/data/mito_aln_{x}.pkl','rb')))
seqs={}; 
for l in open('work/data/relatives/rel.fa'):
    if l[0]=='>': k=l[1:].strip(); seqs[k]=[]
    else: seqs[k].append(l.strip().upper())
T=str.maketrans('ACGT','TGCA'); lut={c:i for i,c in enumerate(COD)}
tr=np.array([AA.find(x) if x!='*' else 20 for x in STD]+[20])
for c in('TGA','ATA','AGA','AGG','AAA','AAG','CTG','TAA','TAG'): tr[COD.index(c)]=20
want=set(sys.argv[1].split(',')) if len(sys.argv)>1 else None
for name,s in seqs.items():
    if want and name.split()[0] not in want: continue
    s=''.join(s); cnt={c:C.Counter() for c in('ATA','ATT','AAG','AAA','CTG','CTT')}; ng=0
    fr=[]
    for x in(s,s.translate(T)[::-1]):
        for f in range(3): fr.append(np.array([lut.get(x[k:k+3],64) for k in range(f,len(x)-2,3)]))
    for f in('cox1','cox2','cox3','cob','nad1','nad4','nad5','atp6','atp9','nad3'):
        p=res[f]['p']; S=np.zeros((len(p),21),np.float32); S[:,:20]=2*np.log2(p/BG); S[:,20]=-1; done=set()
        for cd in fr:
            q=tr[cd]
            for a in range(0,len(q),1500):
                cc=cd[a:a+1900]; b,o=local(S,q[a:a+1900],12.,1.)
                if b<70: continue
                ng+=1
                for i in np.nonzero(o>=0)[0]:
                    if o[i] in done or cc[i]>63: continue
                    done.add(o[i]); w=COD[cc[i]]
                    if w in cnt and p[o[i]].max()>.6: cnt[w][AA[p[o[i]].argmax()]]+=1
    print(name[:75],len(s),'hits',ng,{c:dict(v.most_common(4)) for c,v in cnt.items()},flush=True)
