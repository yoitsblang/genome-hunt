"""Which amino acid do real proteins carry at a codon?  Small peptide search engine (target-decoy, hyperscore).
usage: pepsearch.py REFSEQ proteome.fasta out.pkl frag_tol file.mgf [...]
(AGG version for arthropods, table 5 otherwise) Database: the species' nuclear proteome + its mitochondrial proteins written 38 ways: every ATA as each amino acid (CTN kept Leu),
every CTN as each amino acid (ATA kept Ile), and the published table-3 version. The spectra choose. I and L weigh the same."""
import os,sys,pickle,re,numpy as np,collections as C,time
from numba import njit,prange,set_num_threads
set_num_threads(1); acc,fa,dst,ft=sys.argv[1:5]; ft=float(ft); files=sys.argv[5:]; PPM=float(os.environ.get('PPM','10')); SHIFT=float(os.environ.get('SHIFT','0'))  # SHIFT: instrument calibration offset in ppm, removed before the search
AA='ACDEFGHIKLMNPQRSTVWY'; MONO=dict(A=71.03711,C=160.03065,D=115.02694,E=129.04259,F=147.06841,G=57.02146,H=137.05891,I=113.08406,K=128.09496,L=113.08406,M=131.04049,N=114.04293,P=97.05276,Q=128.05858,R=156.10111,S=87.03203,T=101.04768,V=99.06841,W=186.07931,Y=163.06333)
MS=np.array([MONO[a] for a in AA]+[147.03540]); IX={a:i for i,a in enumerate(AA)}; IX['m']=20; H2O=18.010565; PR=1.00727646
NC='TCAG'; COD=[a+b+c for a in NC for b in NC for c in NC]; T4=dict(zip(COD,'FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG'))
def fasta(p):
    n=None
    for l in open(p,encoding='latin1'):
        if l[0]=='>':
            if n: yield n,''.join(s)
            n=l[1:].split()[0]; s=[]
        else: s.append(l.strip().upper().replace('*',''))
    yield n,''.join(s)
def digest(s,mc=2):
    cut=[0]+[i+1 for i in range(len(s)-1) if s[i] in 'KR' and s[i+1]!='P']+[len(s)]
    for i in range(len(cut)-1):
        for j in range(i+1,min(i+2+mc,len(cut))):
            a,b=cut[i],cut[j]
            if 7<=b-a<=35: yield a,s[a:b]
            if a==0 and s[0]=='M' and 7<=b-1<=35: yield 1,s[1:b]
pep=C.defaultdict(set)      # peptide (I->L) -> labels
nuc=0; _m={z['acc']:z for z in pickle.load(open('F:/GenomeHunt/data/mito.pkl','rb'))}
if acc in _m: cds=[c for c in _m[acc]['cds'] if c['seq'] and c['aa']]
else:   # a GenBank record outside RefSeq
    d={z['acc'].split('.')[0]:z for z in pickle.load(open('F:/GenomeHunt/data/gb_yeast_t3.pkl','rb'))[0]}[acc]; tr=str.maketrans('ACGTN','TGCAN'); cds=[]
    for g,t,a,loc in d['cds']:
        if not a or re.search(r'[A-Z]\w*\.\d+:',loc): continue
        q=''.join(d['seq'][int(x)-1:int(y or x)] for x,y in re.findall(r'(\d+)(?:\.\.[<>]?(\d+))?',loc))
        if loc.startswith('complement('): q=q.translate(tr)[::-1]
        elif 'complement(' in loc: continue
        cds.append(dict(gene=g,seq=q,aa=a,cs=1))
mtp={c['aa'].replace('I','L') for c in cds}
for n,s in fasta(fa):
    if s.replace('I','L') in mtp: continue       # drop mitochondrial proteins already in the proteome file
    nuc+=1
    for _,p in digest(s): pep[p.replace('I','L')].add('nuclear')
CTN=(); info=C.defaultdict(set)
def build(c,ata,ctn):
    s=c['seq'][c['cs']-1:].upper(); o=[]; k=[]
    for i in range(0,len(s)-2,3):
        x=s[i:i+3]; a=T4.get(x,'X'); a=ata if x=='AGG' else a
        if a=='*': break
        o.append('M' if i==0 else a); k.append('a' if x=='AGG' and i else '.')
    return ''.join(o),''.join(k)
V=[('AGG',a,'L') for a in AA if a!='I']
for c in cds:
    for w,a,b in V:
        s,k=build(c,a,b)
        for i,p in digest(s):
            if 'X' in p: continue
            q=k[i:i+len(p)]; nxt=k[i-1] if i else '.'; g=c['gene'] or '?'
            # a peptide informs on a codon if it contains it (or was cut right after it)
            ha,hc='a' in q or nxt=='a','c' in q or nxt=='c'
            lab=[('AGG',a)] if ha and not hc else [('CTN',b)] if hc and not ha else [('BOTH',a,b)] if ha else [('mt-neutral',)]
            P=p.replace('I','L'); pep[P].add('mito')
            for l in lab: info[P].add((l,g,i,q))
print('nuclear proteins',nuc,'mito genes',len(cds),'peptides',len(pep),flush=True)
def forms(p):
    m=[i for i,x in enumerate(p) if x=='M']; yield p
    for i in m[:3]: yield p[:i]+'m'+p[i+1:]
    if len(m)>1: yield p.replace('M','m',2)
names=[]; dec=[]; seqs=[]; lens=[]; mass=[]; tset=set(pep)
for p in pep:
    d=p[:-1][::-1]+p[-1]
    for q,isd in((p,0),(d,1)):
        if isd and q in tset: continue
        for f in forms(q):
            a=[IX.get(x,-1) for x in f]
            if min(a)<0: continue
            seqs.append(a); lens.append(len(a)); names.append(p); dec.append(isd); mass.append(MS[a].sum()+H2O)
o=np.argsort(mass); mass=np.array(mass)[o]; lens=np.array(lens,np.int32)[o]; dec=np.array(dec,np.uint8)[o]; names=[names[i] for i in o]
S=np.zeros((len(o),35),np.uint8)
for r,i in enumerate(o): S[r,:len(seqs[i])]=seqs[i]
del seqs; print('forms with decoys',len(o),flush=True)
@njit(cache=True)
def num(b,i,n):
    v=0.;d=0.;e=0;neg=False
    while i<n and b[i]!=10 and b[i]!=32 and b[i]!=9 and b[i]!=13:
        c=b[i]
        if 48<=c<=57:
            if d==0: v=v*10+(c-48)
            else: v+=(c-48)*d; d*=.1
        elif c==46: d=.1
        elif c==101 or c==69:
            i+=1; neg=b[i]==45
            if b[i]==45 or b[i]==43: i+=1
            while 48<=b[i]<=57: e=e*10+b[i]-48; i+=1
            break
        else: break
        i+=1
    return (v*10.**(-e if neg else e),i)
@njit(cache=True)
def parse(b,final,K=150):
    n=len(b); cap=10
    for t in range(1,n):
        if b[t]==66 and b[t-1]==10: cap+=1
    pm=np.zeros(cap); ch=np.zeros(cap,np.int32); off=np.zeros(cap,np.int64); np_=np.zeros(cap,np.int32); MZ=np.zeros((cap,K),np.float32); IN=np.zeros((cap,K),np.float32)
    tm=np.zeros(20000,np.float64); ti=np.zeros(20000,np.float64); k=0; i=0; m=0; last=0
    while i<n:
        c=b[i]
        if 48<=c<=57:
            x,j=num(b,i,n)
            while j<n and (b[j]==32 or b[j]==9): j+=1
            y,j=num(b,j,n)
            if m<20000: tm[m]=x; ti[m]=y; m+=1
        elif c==66: m=0; off[k]=i; pm[k]=0; ch[k]=0
        elif c==80 and b[i+1]==69: pm[k]=num(b,i+8,n)[0]
        elif c==67 and b[i+1]==72: ch[k]=b[i+7]-48
        elif c==69 and b[i+1]==78:
            # keep the strongest 8 peaks per 100 Da, at most K
            q=np.argsort(-ti[:m]); w=np.zeros(60,np.int32); t=0; sel=np.zeros(K,np.int64)
            for z in q:
                g=min(59,int(tm[z]/100))
                if w[g]<8 and t<K: w[g]+=1; sel[t]=z; t+=1
            r=np.sort(sel[:t])
            for z in range(t): MZ[k,z]=tm[r[z]]; IN[k,z]=ti[r[z]]**.5
            np_[k]=t; k+=1; last=i
        while i<n and b[i]!=10: i+=1
        i+=1
    return pm[:k],ch[:k],off[:k],np_[:k],MZ[:k],IN[:k],last
LF=np.cumsum(np.r_[0,np.log(np.arange(1,80))])
@njit(cache=True)
def hyper(mz,inn,n,s,L,ft,z,MS,LF):
    b=1.00727646; tot=0.
    for i in range(L): tot+=MS[s[i]]
    y=tot+18.010565+1.00727646; nb=ny=0; sb=sy=0.
    for i in range(L-1):
        b+=MS[s[i]]; y-=MS[s[i]]
        for t in range(2):
            f=b if t==0 else y; best=0.
            for q in range(1,2 if z<3 else 3):
                m=(f+(q-1)*1.00727646)/q; lo=np.searchsorted(mz[:n],np.float32(m-ft))
                while lo<n and mz[lo]<=m+ft:
                    if inn[lo]>best: best=inn[lo]
                    lo+=1
            if best>0:
                if t==0: nb+=1; sb+=best
                else: ny+=1; sy+=best
    return LF[min(nb,78)]+LF[min(ny,78)]+np.log(1+sb)+np.log(1+sy),nb,ny
@njit(parallel=True,cache=True)
def search(pm,ch,cnt,MZ,IN,mass,S,lens,ppm,ft,MS,LF):
    n=len(pm); hit=-np.ones(n,np.int64); sc=np.zeros(n); se=np.zeros(n); B=np.zeros(n,np.int32); Y=np.zeros(n,np.int32); iso=np.zeros(n,np.int32)
    for k in prange(n):
        z=ch[k]
        if z<2 or z>5 or cnt[k]<12: continue
        inn=IN[k]/max(1e-9,IN[k].max())*10; M=(pm[k]-1.00727646)*z
        for e in range(2):
            m=M-e*1.003355; lo=np.searchsorted(mass,m*(1-ppm*1e-6)); hi=np.searchsorted(mass,m*(1+ppm*1e-6))
            for j in range(lo,hi):
                h,nb,ny=hyper(MZ[k],inn,cnt[k],S[j],lens[j],ft,z,MS,LF)
                if h>sc[k]: 
                    if hit[k]>=0: se[k]=sc[k]
                    sc[k]=h; hit[k]=j; B[k]=nb; Y[k]=ny; iso[k]=e
                elif h>se[k]: se[k]=h
    return hit,sc,se,B,Y,iso
out=[]; t0=time.time(); ns=0
for f in files:
    if f.endswith('.raw'):
        sys.path.insert(0,'F:/GenomeHunt/tools'); from rawread import load
        D=load(f); D['pm']=D['pm']/(1+SHIFT*1e-6); D['MZ']=(D['MZ']/(1+SHIFT*1e-6)).astype(np.float32); h,sc,se,B,Y,iso=search(D['pm'],D['ch'],D['cnt'],D['MZ'],D['IN'],mass,S,lens,PPM,ft,MS,LF); ns+=len(h); nm=f.split('/')[-1][:-4]
        for k in np.nonzero(h>=0)[0]: out.append((f"{nm}.{D['scan'][k]}",int(h[k]),float(sc[k]),float(se[k]),int(B[k]),int(Y[k]),int(iso[k]),float(D['pm'][k]),int(D['ch'][k]),float(((D['pm'][k]-PR)*D['ch'][k]-iso[k]*1.003355-mass[h[k]])/mass[h[k]]*1e6)))
        print(f.split('/')[-1],'spectra so far',ns,'matched',len(out),round(time.time()-t0),'s',flush=True); del D; continue
    F=open(f,'rb'); rest=b''; base=0
    while True:
        x=F.read(200_000_000)
        if not x and not rest: break
        buf=rest+x; r=parse(np.frombuffer(buf,np.uint8),not x); pm,ch,off,cnt,MZ,IN,last=r
        if len(pm):
            h,sc,se,B,Y,iso=search(pm,ch,cnt,MZ,IN,mass,S,lens,PPM,ft,MS,LF); ns+=len(pm)
            for k in np.nonzero(h>=0)[0]:
                a=buf.find(b'TITLE=',off[k])+6; t=buf[a:buf.find(b'\n',a)].split(b' ')[0].decode('latin1').strip()
                out.append((t,int(h[k]),float(sc[k]),float(se[k]),int(B[k]),int(Y[k]),int(iso[k]),float(pm[k]),int(ch[k]),float(((pm[k]-PR)*ch[k]-iso[k]*1.003355-mass[h[k]])/mass[h[k]]*1e6)))
        if not x: break
        cut=buf.rfind(b'END IONS'); rest=buf[cut+8:] if cut>=0 else buf
        if len(x)<200_000_000: rest=b''; break
    F.close(); print(f.split('/')[-1],'spectra so far',ns,'matched',len(out),round(time.time()-t0),'s',flush=True)
R=[]
for t,h,s,s2,b,y,i,p,z,e in out: 
    q=''.join((AA+'m')[a] for a in S[h,:lens[h]]); R.append(dict(title=t,form=q,pep=names[h],decoy=int(dec[h]),score=s,second=s2,b=b,y=y,iso=i,mz=p,z=z,ppm=e,cls=tuple(sorted(pep[names[h]])),info=[list(x) for x in info.get(names[h],())]))
R.sort(key=lambda r:-r['score']); pickle.dump(R,open(dst,'wb')); print('saved',len(R))
