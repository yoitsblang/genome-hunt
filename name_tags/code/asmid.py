# 1) "reads" mode: keep a sample of the 31-letter words of a run; 2) "asm" mode: stream a whole genome from ENA:
#    which animal do its barcode words point to, and which run do its words come from?
import sys,json,zlib,time,urllib.request,collections,glob,os,numpy as np
from idr import kmers,pick,table,H
def opn(u):
    for t in range(8):
        try: return urllib.request.urlopen(urllib.request.Request(u,headers=H),timeout=120)
        except Exception as e: err=e; time.sleep(10*(t+1))
    raise err
def blocks(u,MB):
    f=opn(u); d=zlib.decompressobj(31); got=0
    while got<MB*1e6:
        q=f.read(1<<21)
        if not q: break
        got+=len(q); y=d.decompress(q)
        while d.eof and d.unused_data: v=d.unused_data; d=zlib.decompressobj(31); y+=d.decompress(v)
        yield y
def canon(a):
    r=np.zeros_like(a); x=a.copy()
    for i in range(31): r=(r<<np.uint64(2))|(np.uint64(3)-(x&np.uint64(3))); x>>=np.uint64(2)
    return np.minimum(a,r)
def reads(r,MB):
    x=json.loads(opn(f'https://www.ebi.ac.uk/ena/portal/api/filereport?accession={r}&result=read_run&fields=fastq_ftp,submitted_ftp,scientific_name&format=json').read())[0]
    buf=b''; ks=[]; nb=0
    for y in blocks('https://'+(x['fastq_ftp'] or x['submitted_ftp']).split(';')[0],MB):
        buf+=y; L=buf.split(b'\n'); m=(len(L)-1)//4; S=b'N'.join(L[1:4*m:4]); buf=b'\n'.join(L[4*m:]); nb+=len(S)
        a,ok=kmers(S); a=canon(a[ok]); ks.append(a[pick(a)])
    k,c=np.unique(np.concatenate(ks),return_counts=True); k=k[c<=3]   # drop repeats
    np.savez(f'rk/{r}.npz',k=k,sp=x['scientific_name']); print(r,x['scientific_name'],nb,'letters',len(k),'words kept',flush=True)
def asm(name,pre,cls):
    k,s,n=table([cls]); R=[(os.path.basename(p)[:-4],)+(lambda z:(z['k'],str(z['sp'])))(np.load(p)) for p in sorted(glob.glob('rk/*.npz'))]
    u=f'https://ftp.ebi.ac.uk/pub/databases/ena/wgs/public/{pre[:3].lower()}/{pre}01.fasta.gz'; hit=collections.Counter(); W=0; tot=0; mt=np.zeros(len(R)); nk=0; buf=b''; t0=time.time(); best=collections.Counter()
    def seg(S):
        nonlocal W,nk
        a,ok=kmers(S); a=a[ok]; p=a[pick(a)]; i=np.searchsorted(k,p); i[i==len(k)]=0; g=k[i]==p
        for v,j in zip(p[g],i[g]):
            W+=1; e=np.searchsorted(k,v,'right')
            for sp in s[j:e]: hit[int(sp)]+=1/(e-j)
        if tot<2.5e8 and R:
            c=canon(a); c=np.unique(c[pick(c)]); nk+=len(c)
            for q,(r,rk,sp) in enumerate(R): z=np.searchsorted(rk,c); z[z==len(rk)]=0; mt[q]+=(rk[z]==c).sum()
    for y in blocks(u,1e6):
        buf+=y
        if len(buf)<2e7: continue
        c=buf.rfind(b'\n')+1; L=buf[:c].split(b'\n'); buf=buf[c:]; S=b''.join(b'N' if l[:1]==b'>' else l for l in L); tot+=len(S); seg(S)
    S=b''.join(b'N' if l[:1]==b'>' else l for l in buf.split(b'\n')); tot+=len(S); seg(S)
    print('ASM',name,pre,'%.0f M letters %.0f s'%(tot/1e6,time.time()-t0),'barcode words',W,[(n[i].split(' ')[0]+' '+' '.join(n[i].split(' ')[1:2]) if 'tax=' not in n[i] else n[i].split(':')[-1],round(c,1)) for i,c in hit.most_common(6)],'| share of words found in runs (x1000):',{f'{r} {sp}':round(1000*m/max(nk,1),2) for (r,_,sp),m in zip(R,mt)},flush=True)
if __name__=='__main__':
    if sys.argv[1]=='reads':
        for r in sys.argv[3:]:
            try: reads(r,float(sys.argv[2]))
            except Exception as e: print(r,'ERR',e,flush=True)
    else:
        for q in sys.argv[2:]:
            name,pre,cls=q.split(',')
            try: asm(name,pre,cls)
            except Exception as e: print(name,'ERR',repr(e),flush=True)
