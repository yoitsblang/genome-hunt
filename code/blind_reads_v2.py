"""Codon test straight from raw reads, with every contig assigned to an organism WITHOUT looking at AAG.
usage: blind_reads_v2.py RUN out.pkl [fraction of the file, default all]
0 read NCBI's public packed copy of the run (2 bits per base) from start to end; read ends are not marked, so chance joins are removed by the k-mer count in step 2
1 recruit: reads whose translation resembles a mitochondrial protein (AAG, AAA, ATA, TGA, AGA, AGG, CTG, TAA, TAG are blanked, so they cannot recruit or reject)
2 assemble: k=31 de Bruijn unitigs, k-mers seen at least 4 times
3 place: align each contig to the 11 gene profiles, same nine codons neutral
4 assign: nearest reference by amino-acid identity over the aligned columns, same nine codons ignored
5 tally: AAG and AAA against amino acids conserved at more than 60%, per organism group"""
import sys,re,time,json,pickle,zlib,subprocess,collections as C,urllib.request,urllib.parse
RUN,DST=sys.argv[1:3]; FRAC=sys.argv[3] if len(sys.argv)>3 else '1'
pre=open('F:/GenomeHunt/tools/relatives.py').read().split("seqs={};")[0]; sys.argv=['x']; exec(pre.replace('@njit(cache=True)','@njit'))
import numpy as np
from numba import njit
NEU=('TGA','ATA','AGA','AGG','AAA','AAG','CTG','TAA','TAG'); GEN=('cox1','cox2','cox3','cob','nad1','nad4','nad5','atp6','atp9','nad3','nad2')
aa=np.array([AA.find(x) if x!='*' else 20 for x in STD]+[20]); 
for c in NEU: aa[COD.index(c)]=20
G,F=pickle.load(open('F:/GenomeHunt/data/mito_codons.pkl','rb')); M,_=pickle.load(open('F:/GenomeHunt/data/exch.pkl','rb')); del F
def group(tax,org):
    if 'Rotosphaerida' in tax or 'Nuclearia' in org: return 'Nucleariid'
    if 'Rhizophydiales' in tax: return 'Rhizophydiales'
    if 'Chytridiomycota' in tax: return 'other chytrid'
    if 'Rozella' in org or 'Cryptomycota' in tax: return 'Rozella'
    if 'Viridiplantae' in tax: return 'green alga/plant'
    if 'Fungi' in tax: return 'other fungus'
    return 'other'
SEED=[]; seen=C.Counter()   # all chytrids and Rozella, all desmid relatives, and at most 2 species per other class of green algae
for i,g in enumerate(G):
    q=group(g['tax'],g['org'])
    if q=='Nucleariid': SEED+=[i]; continue
    if q in('Rhizophydiales','other chytrid','Rozella'): 
        seen[g['org']]+=1; SEED+= [i]*(seen[g['org']]==1)
    elif q=='green alga/plant' and 'Embryophyta' not in g['tax']:
        c=next((t for t in g['tax'] if t.endswith('phyceae')),'?'); seen[c]+=1; SEED+=[i]*('Zygnem' in c or seen[c]<=2)
RHZ=[k for k in M if k not in('Parvularia_AMOEBA',)]
import os; ONLY=os.environ.get('SEEDONLY')      # e.g. Nucleariid: recruit reads that resemble this group only; contigs are still compared with every group
if ONLY: SEED=[i for i in SEED if group(G[i]['tax'],G[i]['org'])==ONLY]; print('recruiting with',ONLY,[G[i]['org'] for i in SEED])
T=[21]*12
for f in GEN:
    r=res[f]
    for g in SEED:
        for k in np.nonzero(r['gi'][r['off'][:-1]]==g)[0]: T+=aa[np.minimum(r['cod'][r['off'][k]:r['off'][k+1]],64)].tolist()+[21]*12
    for n in ([] if ONLY else RHZ):
        js=sorted(j for g,j in M[n] if g==f); p=None
        for j in js:
            if p is not None and j-p>3: T+=[21]*12
            T.append(int(aa[COD.index(M[n][(f,j)][0])])); p=j
        T+=[21]*12
T=np.array(T,np.uint8); H=np.full(20**5,-1,np.int32); nxt=np.full(len(T),-1,np.int32)
for t in range(len(T)-5):
    w=T[t:t+5]
    if (w>19).any(): continue
    h=0
    for x in w: h=h*20+int(x)
    nxt[t]=H[h]; H[h]=t
m={'A':0,'C':1,'G':2,'T':3}; fw=np.zeros(65,np.uint8); rv=np.zeros(65,np.uint8); fw[64]=rv[64]=20; tt=str.maketrans('ACGT','TGCA')
for c in COD: v=m[c[0]]*16+m[c[1]]*4+m[c[2]]; fw[v]=aa[COD.index(c)]; rv[v]=aa[COD.index(c.translate(tt)[::-1])]
B4=np.full(256,4,np.uint8); 
for c,v in m.items(): B4[ord(c)]=v
BIT=np.zeros(20**5//8+1,np.uint8); q_=np.nonzero(H>=0)[0]; np.bitwise_or.at(BIT,q_>>3,(1<<(q_&7)).astype(np.uint8)); print('seed genomes',len(SEED)+(0 if ONLY else len(RHZ)),'reference residues',int((T<20).sum()),'share of 5-mers used %.3f'%(len(q_)/20**5),flush=True)
@njit
def good(tri,p,d,X,H,nxt,T,h):
    t=H[h]
    while t>=0:
        for lo in (-12,-6,0):      # 17-codon windows left of, around and right of the seed: a read end cannot hide a match
            eq=0; tot=0
            for q in range(lo,lo+17):
                u=t+q
                if u<0 or u>=len(T): continue
                a=X[tri[p+d*q]]; c=T[u]
                if a>19 or c>19: continue
                tot+=1; eq+=a==c
            if tot>=12 and eq>=10 and eq*100>=65*tot: return True
        t=nxt[t]
    return False
@njit(nogil=True)
def recruit(by,fw,rv,H,BIT,nxt,T,out):
    n=len(by)*4; k=0; tri=np.zeros(n,np.uint8); w=0; F=np.zeros(3,np.int64); V=np.zeros(3,np.int64); fn=np.zeros(3,np.int64); vn=np.zeros(3,np.int64); P4=160000; skip=0
    for i in range(n):
        w=((w<<2)|((by[i>>2]>>(6-2*(i&3)))&3))&63
        if i>=2: tri[i-2]=w
    m=0
    for i in range(n-2):          # codon starting at i extends the seed of its own frame, on both strands
        c=tri[i]; a=fw[c]
        if a>19: fn[m]=0; F[m]=0
        else: F[m]=(F[m]%P4)*20+a; fn[m]+=1
        a=rv[c]
        if a>19: vn[m]=0; V[m]=0
        else: V[m]=V[m]//20+a*P4; vn[m]+=1
        if i>=80 and i<n-80 and i>=skip:
            g=False
            if fn[m]>=5:
                h=F[m]
                if BIT[h>>3]>>(h&7)&1: g=good(tri,i-12,3,fw,H,nxt,T,h)
            if not g and vn[m]>=5:
                h=V[m]
                if BIT[h>>3]>>(h&7)&1: g=good(tri,i,-3,rv,H,nxt,T,h)
            if g:
                lo=max(0,i-156); hi=min(n,i+156)
                if k>0 and lo<=out[k-1,1]: out[k-1,1]=hi
                elif k<len(out): out[k,0]=lo; out[k,1]=hi; k+=1
                skip=i+12
        m+=1
        if m==3: m=0
    return k
@njit
def unpack(by,iv,out):
    n=0
    for r in range(len(iv)):
        for i in range(iv[r,0],iv[r,1]): out[n]=(by[i>>2]>>(6-2*(i&3)))&3; n+=1
        out[n]=4; n+=1
    return n
url=f'https://sra-pub-run-odp.s3.amazonaws.com/sra/{RUN}/{RUN}'; import os; LOC=f'F:/GenomeHunt/data/sra/{RUN}.sra'; LOC=LOC if os.path.exists(LOC) else None; size=os.path.getsize(LOC) if LOC else int(urllib.request.urlopen(urllib.request.Request(url,method='HEAD'),timeout=60).headers['Content-Length']); FR=float(FRAC); t0=time.time(); parts=[]; tot=0; STEP=64<<20; nhit=0
todo=list(range(0,size,STEP)); todo=todo[::max(1,round(1/FR))]
from concurrent.futures import ThreadPoolExecutor
def grab(a):
    if LOC:
        with open(LOC,'rb') as fh: fh.seek(a); return a,fh.read(min(size,a+STEP+100)-a)
    for k in range(8):
        try:
            d=urllib.request.urlopen(urllib.request.Request(url,headers={'Range':f'bytes={a}-{min(size,a+STEP+100)-1}'}),timeout=120).read()
            if len(d)==min(size,a+STEP+100)-a: return a,d
        except Exception as e: err=e
        time.sleep(4*(k+1))
    raise SystemExit(f'download failed at byte {a}: {err}')
def work(a):
    a,d=grab(a); by=np.frombuffer(d,np.uint8); bf=np.zeros((400000,2),np.int64); k=recruit(by,fw,rv,H,BIT,nxt,T,bf); o=np.zeros(int((bf[:k,1]-bf[:k,0]).sum())+k,np.uint8); unpack(by,bf[:k],o); return len(d),k,o
work(todo[0])
with ThreadPoolExecutor(int(os.environ.get('NT','3'))) as ex:
    for l,k,o in ex.map(work,todo):
        parts.append(o); nhit+=k; tot+=l
        if len(parts)%16==0: print(f'  {tot/1e9:.2f} of {size*min(1,len(todo)*STEP/size)/1e9:.2f} GB, windows {nhit}, {time.time()-t0:.0f} s',flush=True)
nrec=tot; print(RUN,f'file {size/1e9:.2f} GB, read {tot/1e9:.2f} GB ({100*len(todo)*STEP/size if len(todo)*STEP<size else 100:.0f}%), windows {nhit}, {time.time()-t0:.0f} s',flush=True)
# --- assembly
K=31; ks=[]; tr=np.full(256,4,np.uint8)
for c,v in m.items(): tr[ord(c)]=v

@njit
def kmers(b,part,NP,out,store):   # canonical 31-mers of one slice (value modulo NP); store=False only counts them
    n=0; mask=(np.uint64(1)<<np.uint64(62))-np.uint64(1); f=np.uint64(0); g=np.uint64(0); l=0
    for i in range(len(b)):
        c=b[i]
        if c>3: l=0; f=np.uint64(0); g=np.uint64(0); continue
        f=((f<<np.uint64(2))|np.uint64(c))&mask; g=(g>>np.uint64(2))|(np.uint64(3-c)<<np.uint64(60)); l+=1
        if l>=31:
            h=min(f,g)
            if h%np.uint64(NP)==np.uint64(part):
                if store: out[n]=h
                n+=1
    return n
cat=np.concatenate(parts); del parts; NP=len(cat)//80_000_000+1; KV=[]; KC=[]
for p_ in range(NP):
    n=kmers(cat,p_,NP,np.zeros(1,np.uint64),False); out=np.zeros(n,np.uint64); kmers(cat,p_,NP,out,True); out.sort()
    if n==0: continue
    b0=np.nonzero(np.concatenate([[True],out[1:]!=out[:-1]]))[0]; cn=np.diff(np.append(b0,n)); k4=cn>=4; KV.append(out[b0][k4]); KC.append(cn[k4]); del out,b0,cn
v=np.concatenate(KV); cn=np.concatenate(KC); keep=cn>=5 if len(cn)>3000000 else cn>=4; D=dict(zip(v[keep].tolist(),cn[keep].tolist())); del cat,v,cn,keep,KV,KC
print('distinct k-mers kept',len(D),flush=True)
MASK=(1<<62)-1
def rc(x):
    y=0
    for _ in range(31): y=(y<<2)|(3-(x&3)); x>>=2
    return y
can=lambda x:min(x,rc(x))
def nx(x):  # strong successors: at least 5% of the best one
    c=[(D.get(can(((x<<2)&MASK)|b),0),((x<<2)&MASK)|b) for b in range(4)]; t=max(c)[0]; return [y for n,y in c if n and n>=.05*t]
used=set(); contigs=[]
for s in sorted(D,key=lambda k:-D[k]):
    if s in used: continue
    used.add(s); path=[s]; cov=[D[s]]
    for side in(0,1):
        x=s if side==0 else rc(s); ext=[]
        while True:
            y=nx(x)
            if len(y)!=1 or can(y[0]) in used or len(nx(rc(y[0])))!=1: break
            x=y[0]; used.add(can(x)); ext.append(x&3); cov.append(D[can(x)])
        if side==0: right=ext
        else: left=ext
    q=''.join('ACGT'[3-b] for b in reversed(left))+''.join('ACGT'[(s>>(2*(30-i)))&3] for i in range(31))+''.join('ACGT'[b] for b in right)
    if len(q)>=90: contigs.append((q,float(np.median(cov))))
print('contigs',len(contigs),'total bp',sum(len(c) for c,_ in contigs),'longest',max([len(c) for c,_ in contigs]+[0]),flush=True)
# --- place on profiles
lut={c:i for i,c in enumerate(COD)}; PR={}
for f in GEN: p=res[f]['p']; S=np.zeros((len(p),21),np.float32); S[:,:20]=2*np.log2(p/BG); S[:,20]=0; PR[f]=S
REF={f:C.defaultdict(dict) for f in GEN}; MAT={}
for f in GEN:   # reference amino acids per profile column, nine codons blanked
    r=res[f]; k=(r['cols']>=0); gi=r['gi'][k]; ug,ii=np.unique(gi,return_inverse=True); A=np.full((len(ug)+len(RHZ),len(r['p'])),20,np.uint8); A[ii,r['cols'][k]]=aa[np.minimum(r['cod'][k],64)]
    for q,nm in enumerate(RHZ):
        for (g,j),vv in M[nm].items():
            if g==f: A[len(ug)+q,j]=aa[COD.index(vv[0])]
    MAT[f]=(A,[(group(G[g]['tax'],G[g]['org']),G[g]['org']) for g in ug]+[('Rhizophydiales',nm) for nm in RHZ])
hits=[]
for cid,(q,cv) in enumerate(contigs):
    H1=[]
    for st,x in((1,q),(-1,q.translate(tt)[::-1])):
        for fr in range(3):
            cd=np.array([lut.get(x[k:k+3],64) for k in range(fr,len(x)-2,3)]); y=aa[cd]
            if len(y)<28: continue
            for f in GEN:
                for k in range(0,len(y),1100):
                    if len(y)-k<28: continue
                    b,ou=local(PR[f],y[k:k+1500],12.,1.)
                    if b>=60:
                        i=np.nonzero(ou>=0)[0]; H1.append((float(b),f,st,fr+3*(k+int(i[0])),fr+3*(k+int(i[-1]))+3,ou[i].copy(),cd[k:k+1500][i]))
    H1.sort(key=lambda h:-h[0]); keep=[]
    for h in H1:      # a stretch of DNA belongs to one gene and one frame only
        lo,hi=(h[3],h[4]) if h[2]==1 else (len(q)-h[4],len(q)-h[3])
        if all(min(hi,z[1])-max(lo,z[0])<30 for z,_ in keep): keep.append(((lo,hi),h))
    if not keep: continue
    E=C.defaultdict(lambda:[0,0])      # organism call for the whole contig, over all its genes
    for _,(b,f,st,x0,x1,j,cc) in keep:
        y=aa[cc]; A,lab=MAT[f]; sub=A[:,j]; ok=(sub<20)&(y<20); t1=ok.sum(1); e1=((sub==y)&ok).sum(1); nd=.6*(y<20).sum(); bestg={}
        for t_,e_,(g,o_) in zip(t1,e1,lab):
            if t_>=nd and t_>=15 and (g not in bestg or e_/t_>bestg[g][0]/bestg[g][1]): bestg[g]=(int(e_),int(t_),o_)
        for g,(e_,t_,o_) in bestg.items(): E[g][0]+=e_; E[g][1]+=t_
    full=max([v[1] for v in E.values()]+[0]); rk=sorted(((round(e/t,3),t,g) for g,(e,t) in E.items() if t>=.6*full),reverse=True)
    call='unclear' if not rk or rk[0][1]<40 or (len(rk)>1 and rk[0][0]-rk[1][0]<.03) else rk[0][2]
    for _,(b,f,st,x0,x1,j,cc) in keep: hits.append(dict(contig=cid,len=len(q),cov=cv,gene=f,score=b,assign=call,top=rk[:3],cols=[int(z) for z in j],cods=[COD[z] if z<64 else 'NNN' for z in cc],seq=q))
print('contigs with mitochondrial genes',len({h['contig'] for h in hits}),'gene pieces',len(hits)); done=set()
for h in sorted(hits,key=lambda h:-h['len']*(h['cov']>0)):
    if h['contig'] not in done and len(done)<14: done.add(h['contig']); print('  ',h['len'],'bp cov',h['cov'],sorted({z['gene'] for z in hits if z['contig']==h['contig']}),h['assign'],h['top'][:2])
pickle.dump(dict(run=RUN,reads=nrec,hits=hits),open(DST,'wb'))
print('group | contigs | columns | AAG at conserved:  Met  Lys  other | AAA at Lys | ATG at Met | verdict'); 
for g in sorted({h['assign'] for h in hits}):
    mp={}
    for h in sorted([h for h in hits if h['assign']==g],key=lambda h:-h['cov']*h['len']):
        for j,c in zip(h['cols'],h['cods']): mp.setdefault((h['gene'],j),c)
    t=C.Counter()
    for (f,j),c in mp.items():
        p=res[f]['p'][j]
        if p.max()>.6 and c in('AAG','AAA','ATG'): t[c,AA[p.argmax()]]+=1
    me,ly=t['AAG','M'],t['AAG','K']; ot=sum(v for (c,_),v in t.items() if c=='AAG')-me-ly
    print(g,'|',len({h['contig'] for h in hits if h['assign']==g}),'|',len(mp),'|',me,ly,ot,'|',t['AAA','K'],'|',t['ATG','M'],'|','AAG=Met' if me>=3 and ly<=.1*me else 'AAG=Lys' if ly>=3 and ly>me else 'no decision',{k[1]:v for k,v in t.items() if k[0]=='AAG'})
