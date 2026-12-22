"""Mini translated search straight on packed SRA bytes. For each site of a target mitochondrial proteome, tally the codon seen in the reads.
usage: sra_blastx.py run target_acc out.pkl start:lenMB ...   (seed: 5 exact amino acids next to the site; window 25 aa, >=17 identical; the site itself is not used)"""
import sys,pickle,subprocess,time,re,numpy as np,collections as C
from numba import njit
run,acc,dst=sys.argv[1:4]; rng=[tuple(int(v) for v in x.split(':')) for x in sys.argv[4:]]; url=f'https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}'
import os.path; url=f'file:///F:/GenomeHunt/data/sra/{run}.sra' if os.path.exists(f'F:/GenomeHunt/data/sra/{run}.sra') else url
import os; MASKC=os.environ.get('MASKC','CTG'); AA='ARNDCQEGHILKMFPSTWYV'; NC='TCAG'; COD=[a+b+c for a in NC for b in NC for c in NC]; STD='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
import os.path,gc
CP=f'F:/GenomeHunt/data/target_{acc}_{MASKC}.pkl'
if os.path.exists(CP): T,S=pickle.load(open(CP,'rb'))
else:
    G,F=pickle.load(open('F:/GenomeHunt/data/mito_codons.pkl','rb')); gi=[i for i,g in enumerate(G) if g['acc'].split('.')[0]==acc][0]
    res={}
    for x in 'ABC': res.update(pickle.load(open(f'F:/GenomeHunt/data/mito_aln_{x}.pkl','rb')))
    T=[21]*12; S=[None]*12
    for f,r in res.items():
        k=np.nonzero(r['idx']==gi)[0]
        if not len(k): continue
        a,b=r['off'][k[0]],r['off'][k[0]+1]
        for c,j in zip(r['cod'][a:b],r['cols'][a:b]):
            c=COD[c] if c<64 else 'NNN'; aa=AA.find(STD[COD.index(c)]) if c in COD and STD[COD.index(c)]!='*' else 20
            if c==MASKC: aa=20
            p=r['p'][j] if j>=0 else None; T.append(aa); S.append((f,int(j),c,AA[p.argmax()] if p is not None and p.max()>.6 else 'var',round(float(p.max()),2) if p is not None else 0))
        T+=[21]*12; S+=[None]*12
    pickle.dump((T,S),open(CP,'wb')); del G,F,res; gc.collect()
T=np.array(T,np.uint8); H=np.full(21**5,-1,np.int32); nxt=np.full(len(T),-1,np.int32)
for t in range(len(T)-5):
    w=T[t:t+5]
    if (w>19).any(): continue
    h=0
    for x in w: h=h*21+int(x)
    nxt[t]=H[h]; H[h]=t
m={'A':0,'C':1,'G':2,'T':3}; fw=np.zeros(64,np.uint8); rv=np.zeros(64,np.uint8); cf=np.zeros(64,np.int64); cr=np.zeros(64,np.int64); tr=str.maketrans('ACGT','TGCA')
for c in COD:
    v=m[c[0]]*16+m[c[1]]*4+m[c[2]]; q=lambda c:AA.find(STD[COD.index(c)]) if STD[COD.index(c)]!='*' else 20
    fw[v]=q(c); cf[v]=COD.index(c); r=c.translate(tr)[::-1]; rv[v]=q(r); cr[v]=COD.index(r)
@njit
def scan(by,fw,rv,cf,cr,H,nxt,T,cnt):
    n=len(by)*4; tri=np.zeros(n,np.uint8); w=0
    for i in range(n):
        w=((w<<2)|((by[i>>2]>>(6-2*(i&3)))&3))&63
        if i>=2: tri[i-2]=w
    P=160976; hits=0  # 21**4=194481
    for d in (3,-3):
        X=fw if d==3 else rv; Cc=cf if d==3 else cr
        for i in range(60,n-60):
            h=0
            for k in range(5): h=h*21+X[tri[i+d*k]]
            t=H[h]
            while t>=0:
                if t>=10:
                    for side in (0,1):
                        s=t+5 if side==0 else t-1; o=5 if side==0 else -1
                        if s<8 or s>=len(T)-8 or T[s]==21: continue
                        eq=0
                        for k in range(-12,13):
                            u=s+k
                            if k==0 or u<0 or u>=len(T): continue
                            z=i+d*(o+k)
                            if z<0 or z>=n: continue
                            if T[u]==X[tri[z]] and T[u]<20: eq+=1
                        if eq>=17: cnt[side,s,Cc[tri[i+d*o]]]+=1; hits+=1
                t=nxt[t]
    return hits
cnt=np.zeros((2,len(T),64),np.int64); t0=time.time(); per=[]; tot=0
for a,mb in rng:
    p=subprocess.Popen(['curl','-sS','--max-time','1500','-r',f'{a}-{a+mb*1048576-1}',url],stdout=subprocess.PIPE); h=0
    while True:
        d=p.stdout.read(8<<20)
        if not d: break
        tot+=len(d); h+=scan(np.frombuffer(d,np.uint8),fw,rv,cf,cr,H,nxt,T,cnt)
    per.append((round(a/1e9,2),h))
pickle.dump((S,cnt,tot),open(dst,'wb')); best=np.maximum(cnt[0],cnt[1]); print(run,'MB',tot>>20,'s',round(time.time()-t0),'hits/range',per)
cov=[s for s in range(len(T)) if S[s] and best[s].sum()>=3]; print('sites covered >=3 reads:',len(cov),'of',sum(x is not None for x in S))
print('-- sites where the reference genome has CTG'); 
for s in range(len(T)):
    if S[s] and S[s][2]==MASKC: print('  ',S[s],{COD[c]:int(best[s,c]) for c in np.argsort(-best[s])[:4] if best[s,c]>0})
tab=C.defaultdict(C.Counter)
for s in cov:
    c=int(best[s].argmax())
    if best[s,c]>=.8*best[s].sum() and S[s][3]!='var': tab[COD[c]][S[s][3]]+=1
print('-- majority codon in the reads vs strongly conserved amino acid')
for c in ('CTG','CTA','CTT','CTC','TTG','TTA','ATG','ATA','AAG','AAA','TGA','TGG','AGA','AGG'): print('  ',c,dict(tab[c].most_common(5)))
