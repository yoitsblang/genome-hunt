"""Scan packed 2-bit reads straight out of an SRA object by byte range; report the codon seen in RNA at chosen sites.
usage: sra2bit.py url genomeName out.pkl start:lenMB [start:lenMB ...]"""
import sys,pickle,subprocess,time,numpy as np,collections as C
from numba import njit
url,org,dst=sys.argv[1:4]; rng=[tuple(int(v) for v in x.split(':')) for x in sys.argv[4:]]
M=pickle.load(open('work/data/cm1.pkl','rb'))[org]; AA='ARNDCQEGHILKMFPSTWYV'; res={}
for x in 'ABC': res.update({f:r['p'] for f,r in pickle.load(open(f'work/data/mito_aln_{x}.pkl','rb')).items()})
E={'A':0,'C':1,'G':2,'T':3}; tr=str.maketrans('ACGT','TGCA'); rc=lambda s:s.translate(tr)[::-1]
def code(s):
    v=0
    for c in s: v=v*4+E[c]
    return v
S=[]; L=[]; Rr=[]; ID=[]
for k,(c,f) in M.items():
    if len(f)!=31 or set(f)-set('ACGT'): continue
    p=res[k[0]][k[1]]; m=AA[p.argmax()] if p.max()>.6 else 'var'
    if c=='AAG' or (c=='ATG' and m=='M') or (c=='AAA' and m=='K'):
        i=len(S); S.append((c,m,k,f)); l,r=f[3:14],f[17:28]
        L+= [code(l),code(rc(r))]; Rr+=[code(r),code(rc(l))]; ID+=[2*i,2*i+1]
import re
for rec in open('work/data/relatives/chy.gb',encoding='utf8').read().split('\n//\n'):
    if 'VERSION     BK073065.1' in rec: GS=re.sub(r'[^a-z]','',rec.split('\nORIGIN')[1].split('\n',1)[1]).upper()
for a in range(100,len(GS)-40,150):
    f=GS[a-14:a+17]
    if set(f)-set('ACGT'): continue
    i=len(S); S.append(('GRID','',(a,),f)); l,r=f[3:14],f[17:28]; L+=[code(l),code(rc(r))]; Rr+=[code(r),code(rc(l))]; ID+=[2*i,2*i+1]
L=np.array(L); Rr=np.array(Rr); ID=np.array(ID); o=np.argsort(L); L,Rr,ID=L[o],Rr[o],ID[o]
head=np.full(4**11,-1,np.int32)
for j in range(len(L)-1,-1,-1): head[L[j]]=j
@njit
def scan(b,head,L,Rr,ID,cnt):
    w=np.uint64(0); mask=(1<<22)-1; n=0
    for x in b:
        for sh in (6,4,2,0):
            w=((w<<np.uint64(2))|np.uint64((x>>sh)&3)); n+=1
            if n<25: continue
            l=int((w>>np.uint64(28))&np.uint64(mask)); j=head[l]
            if j<0: continue
            r=int(w&np.uint64(mask))
            while j<len(L) and L[j]==l:
                if Rr[j]==r: cnt[ID[j],int((w>>np.uint64(22))&np.uint64(63))]+=1
                j+=1
cnt=np.zeros((2*len(S),64),np.int64); per=[]; t=time.time(); tot=0
for a,mb in rng:
    p=subprocess.Popen(['curl','-sS','--max-time','100','-r',f'{a}-{a+mb*1048576-1}',url],stdout=subprocess.PIPE); before=cnt.sum()
    while True:
        d=p.stdout.read(16<<20)
        if not d: break
        tot+=len(d); scan(np.frombuffer(d,np.uint8),head,L,Rr,ID,cnt)
    per.append((a,int(cnt.sum()-before)))
al='ACGT'; cod=[x+y+z for x in al for y in al for z in al]; out=[C.Counter() for _ in S]
for i in range(len(S)):
    for q in np.nonzero(cnt[2*i])[0]: out[i][cod[q]]+=int(cnt[2*i,q])
    for q in np.nonzero(cnt[2*i+1])[0]: out[i][rc(cod[q])]+=int(cnt[2*i+1,q])
pickle.dump((S,out,tot),open(dst,'wb')); print('MB scanned',tot>>20,'time',round(time.time()-t),'s; hits per range',per)
for lab,f in(('AAG at Met sites',lambda s:s[0]=='AAG' and s[1]=='M'),('AAG elsewhere',lambda s:s[0]=='AAG' and s[1]!='M'),('ATG at Met sites (control)',lambda s:s[0]=='ATG'),('AAA at Lys sites (control)',lambda s:s[0]=='AAA')):
    I=[i for i,s in enumerate(S) if f(s)]; t=sum((out[i] for i in I),C.Counter()); print('%-28s sites %d covered %d reads %d'%(lab,len(I),sum(bool(out[i]) for i in I),sum(t.values())),dict(t.most_common(6)))
