# how many single-copy marker genes of the bin are found, and how many twice
import gzip,re,sys,json,numpy as np,numba as nb
AA='ACDEFGHIKLMNPQRSTVWY'; IX={c:i for i,c in enumerate(AA)}
BL=np.full((21,21),-4,np.int8)
raw="""A4 R-1 N-2 D-2 C0 Q-1 E-1 G0 H-2 I-1 L-1 K-1 M-1 F-2 P-1 S1 T0 W-3 Y-2 V0"""
# full BLOSUM62 (20x20), rows/cols in AA order
B62=[[4,0,-2,-1,-2,0,-2,-1,-1,-1,-1,-2,-1,-1,-1,1,0,0,-3,-2],
[0,9,-3,-4,-2,-3,-3,-1,-3,-1,-1,-3,-3,-3,-3,-1,-1,-1,-2,-2],
[-2,-3,6,2,-3,-1,-1,-3,-1,-4,-3,1,-1,0,-2,0,-1,-3,-4,-3],
[-1,-4,2,5,-3,-2,0,-3,1,-3,-2,0,-1,2,0,0,-1,-2,-3,-2],
[-2,-2,-3,-3,6,-3,-1,0,-3,0,0,-3,-4,-3,-3,-2,-2,-1,1,3],
[0,-3,-1,-2,-3,6,-2,-4,-2,-4,-3,0,-2,-2,-2,0,-2,-3,-2,-3],
[-2,-3,-1,0,-1,-2,8,-3,-1,-3,-2,1,-2,0,0,-1,-2,-3,-2,2],
[-1,-1,-3,-3,0,-4,-3,4,-3,2,1,-3,-3,-3,-3,-2,-1,3,-3,-1],
[-1,-3,-1,1,-3,-2,-1,-3,5,-2,-1,0,-1,1,2,0,-1,-2,-3,-2],
[-1,-1,-4,-3,0,-4,-3,2,-2,4,2,-3,-3,-2,-2,-2,-1,1,-2,-1],
[-1,-1,-3,-2,0,-3,-2,1,-1,2,5,-2,-2,0,-1,-1,-1,1,-1,-1],
[-2,-3,1,0,-3,0,1,-3,0,-3,-2,6,-2,0,0,1,0,-3,-4,-2],
[-1,-3,-1,-1,-4,-2,-2,-3,-1,-3,-2,-2,7,-1,-2,-1,-1,-2,-4,-3],
[-1,-3,0,2,-3,-2,0,-3,1,-2,0,0,-1,5,1,0,-1,-2,-2,-1],
[-1,-3,-2,0,-3,-2,0,-3,2,-2,-1,0,-2,1,5,-1,-1,-3,-3,-2],
[1,-1,0,0,-2,0,-1,-2,0,-2,-1,1,-1,0,-1,4,1,-2,-3,-2],
[0,-1,-1,-1,-2,-2,-2,-1,-1,-1,-1,0,-1,-1,-1,1,5,0,-2,-2],
[0,-1,-3,-2,-1,-3,-3,3,-2,1,1,-3,-2,-2,-3,-2,0,4,-3,-1],
[-3,-2,-4,-3,1,-2,-2,-3,-3,-2,-1,-3,-4,-2,-3,-3,-2,-3,11,2],
[-2,-2,-3,-2,3,-3,2,-1,-2,-1,-1,-2,-3,-1,-2,-2,-2,-1,2,7]]
ORD='ACDEFGHIKLMNPQRSTVWY'
P=np.full((21,21),-4,np.int8)
for i,a in enumerate(ORD):
    for j,b in enumerate(ORD): P[IX[a],IX[b]]=B62[i][j]
CODE={}
bs='TCAG'; aas='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
for i,a in enumerate(bs):
    for j,b in enumerate(bs):
        for k,c in enumerate(bs): CODE[a+b+c]=aas[i*16+j*4+k]
TR=np.full(64,20,np.uint8); NT={'T':0,'C':1,'A':2,'G':3}
for k,v in CODE.items(): TR[NT[k[0]]*16+NT[k[1]]*4+NT[k[2]]]=IX.get(v,20)
def prots(f):
    n=None;s=[];O=[]
    op=gzip.open if open(f,'rb').read(2)==b'\x1f\x8b' else open
    for l in op(f,'rt',encoding='utf8',errors='replace'):
        if l[0]=='>':
            if n: O.append((n,''.join(s)))
            n=l[1:].strip(); s=[]
        else: s.append(l.strip())
    O.append((n,''.join(s))); return O
def enc(s): return np.array([IX.get(c,20) for c in s],np.uint8)
@nb.njit(cache=True)
def ext(q,t,qi,ti,P):
    sc=0; best=0; a=qi; b=ti; lo=qi; hi=qi; m=0; mb=0
    while a<len(q) and b<len(t):
        sc+=P[q[a],t[b]]
        if q[a]==t[b]: m+=1
        if sc>best: best=sc; hi=a+1; mb=m
        if sc<best-18: break
        a+=1; b+=1
    s2=0; b2=0; a=qi-1; b=ti-1; m2=0; mb2=0
    while a>=0 and b>=0:
        s2+=P[q[a],t[b]]
        if q[a]==t[b]: m2+=1
        if s2>b2: b2=s2; lo=a; mb2=m2
        if s2<b2-18: break
        a-=1; b-=1
    return best+b2, lo, hi, mb+mb2
def frames(seq):
    a=np.frombuffer(seq.encode(),np.uint8); v=np.full(len(a),4,np.uint8)
    for c,i in (('T',0),('C',1),('A',2),('G',3)): v[a==ord(c)]=i
    out=[]
    rv=3-v[::-1]; rv[v[::-1]==4]=4
    for s in (v,rv):
        for o in range(3):
            w=s[o:len(s)-((len(s)-o)%3)]
            if len(w)<3: out.append(np.zeros(0,np.uint8)); continue
            c=w.reshape(-1,3).astype(np.int32); idx=c[:,0]*16+c[:,1]*4+c[:,2]
            bad=(c>3).any(1); p=TR[np.clip(idx,0,63)].copy(); p[bad]=20; out.append(p)
    return out
def search(queries,contigs,k=5,minsc=30):
    Q=[enc(s) for _,s in queries]; H={}
    for qi,q in enumerate(Q):
        for i in range(len(q)-k+1):
            w=q[i:i+k]
            if (w==20).any(): continue
            key=int(w[0])*160000+int(w[1])*8000+int(w[2])*400+int(w[3])*20+int(w[4])
            H.setdefault(key,[]).append((qi,i))
    res={}
    for cid,(cn,cs) in enumerate(contigs):
        for fr in frames(cs):
            if len(fr)<k: continue
            g=fr.astype(np.int64); key=(g[:-4]*160000+g[1:-3]*8000+g[2:-2]*400+g[3:-1]*20+g[4:])
            bad=np.zeros(len(key),bool)
            for d in range(k): bad|=fr[d:len(fr)-k+1+d]==20
            for ti in np.nonzero(~bad)[0]:
                hs=H.get(int(key[ti]))
                if not hs: continue
                for qi,q0 in hs:
                    sc,lo,hi,mm=ext(Q[qi],fr,q0,ti,P)
                    if sc>=minsc:
                        r=res.setdefault((qi,cid),[]); r.append((lo,hi,mm))
    return res
def cov(res,Q,contigs):
    out={}
    for (qi,cid),hs in res.items():
        m=np.zeros(len(Q[qi][1]),bool); mm=0; tot=0
        for lo,hi,x in hs: m[lo:hi]=1; mm+=x; tot+=hi-lo
        out[(qi,cid)]=(m.mean(), mm/max(tot,1))
    return out
if __name__=='__main__':
    sr=prots('SR.faa.gz')
    M=[(n,s) for n,s in sr if re.search(r'(50S|30S) ribosomal protein',n) and 'ribosomal protein bL33' not in n]
    seen=set(); MK=[]
    for n,s in M:
        g=re.search(r'protein (\w+)',n).group(1)
        if g in seen: continue
        seen.add(g); MK.append((g,s))
    print('marker genes',len(MK),flush=True)
    json.dump([m[0] for m in MK],open('markers.json','w'))
    from seed import fa
    for f in sys.argv[1:]:
        C=[(n,s) for n,s in fa(f)]
        R=search(MK,C); V=cov(R,MK,C)
        found={}; dbl={}
        for (qi,cid),(c,ident) in V.items():
            if c>=0.5 and ident>=0.4: found.setdefault(qi,[]).append((cid,ident,c))
        for qi,L in found.items():
            if len(L)>1:
                # two different contigs, sequences not near-identical
                dbl[qi]=L
        print(f'{f}: {len(C)} contigs, {sum(len(s) for _,s in C)/1e6:.2f} Mb -> markers found {len(found)}/{len(MK)} = {len(found)/len(MK):.0%}, twice {len(dbl)} = {len(dbl)/len(MK):.0%}',flush=True)
        json.dump({'found':{str(k):v for k,v in found.items()},'n':len(MK)},open(f.replace('.fa','')+'_mk.json','w'))
