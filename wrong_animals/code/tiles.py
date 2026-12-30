import gzip,glob,re,collections,json,sys
from multiprocessing import Pool
T='TCAG'; aa='FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG' # invertebrate mito code (ATA=M, TGA=W; AGR=S)
C={a+b+c:aa[16*i+4*j+k] for i,a in enumerate(T) for j,b in enumerate(T) for k,c in enumerate(T)}
RC=str.maketrans('ACGTN','TGCAN')
c1=re.compile(r'GG[FYASTIL]G[NTS][WL]'); c1b=re.compile(r'HH[MVTIL][FY]T[AVSTIG]G'); cb=re.compile(r'WG[AGS][TSV]V[IVLM][TSA][NSG]'); 
def tr(s): return ''.join([C.get(s[i:i+3],'X') for i in range(0,len(s)-2,3)])
def cut(s):
    o={}
    for st in(0,1):
        z=s if st==0 else s.translate(RC)[::-1]
        for f in range(3):
            p=tr(z[f:])
            if 'c' not in o:
                for m in c1.finditer(p):
                    k=[x for x in c1b.finditer(p,m.end()) if 205<x.start()-m.start()<245]   # distance GG.GNW -> HH.YTVG
                    if k and p[m.start():k[0].start()].count('*')<=3:
                        a=f+3*(m.end()); o['c']=(a if st==0 else len(s)-a-400,z[a:a+400]); break
            if 'b' not in o:
                for m in cb.finditer(p):
                    q=p[m.end():m.end()+133]
                    if len(q)==133 and q.count('*')<=2 and re.search(r'H[EADG][TNSK]G[SAT]N[ND]P|HE[KRST]GS|[HR][EQDAL].GS[NSTR][NSH][PA]',p[m.end():m.end()+90]):
                        a=f+3*(m.end()); o['b']=(a if st==0 else len(s)-a-400,z[a:a+400]); break
    return o
def job(f):
    R=[]; t=None; L=[]
    def fl():
        if t: R.append((t,''.join(L)))
    for l in gzip.open(f,'rt'):
        if l[0]=='>': fl(); t=l[1:].strip(); L=[]
        else: L.append(l.strip().upper())
    fl(); out=[]
    for t,s in R:
        a,n=t.split(' ',1); un='UNVERIF' in n; n=re.sub(r'UNVERIFIED\w*: |TPA_asm: ','',n); p=n.split(); 
        if len(p)<2: continue
        out.append((' '.join(p[:2]) if p[1] not in('sp.','cf.','aff.','nr.') else ' '.join(p[:3]),a,un,len(s),s))
    return out
def one(x):
    sp,a,un,L,s=x; o=cut(s); return sp,a,un,L,{k:v for k,v in o.items() if v[1].count('N')==0 and len(v[1])==400}
if __name__=='__main__':
    best={}
    for f in sorted(glob.glob('../all/*.fa.gz')):
        for sp,a,un,L,s in job(f):
            k=(not un,a.startswith(('NC_')),-abs(L-16500)); 
            if sp not in best or k>best[sp][0]: best[sp]=(k,(sp,a,un,L,s))
    X=[v[1] for v in best.values()]; print(len(X),'species',flush=True)
    with Pool(3) as P: Y=P.map(one,X,chunksize=300)
    print(sum('c' in y[4] for y in Y),'COX1',sum('b' in y[4] for y in Y),'CYTB',sum(not y[4] for y in Y),'none')
    json.dump(Y,open('tiles.json','w'))
