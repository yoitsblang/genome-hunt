# which animal is in a public run? reads against CO1 barcodes of a class (31-letter words, a sixteenth of them)
import gzip,sys,re,json,zlib,time,urllib.request,collections,numpy as np
K=31; H={'User-Agent':'research script'}; LUT=np.full(256,255,np.uint8)
for i,c in enumerate(b'ACGT'): LUT[c]=i; LUT[c+32]=i
def kmers(b):
    a=LUT[np.frombuffer(b,np.uint8)]; bad=a>3; x=np.where(bad,0,a).astype(np.uint64); n=len(x)-K+1
    if n<=0: return np.zeros(0,np.uint64),np.zeros(0,bool)
    # powers by doubling: words of 1,2,4,8,16 -> 31
    w={1:x}; L=1
    while L<16: y=w[L]; w[2*L]=(y[:-L]<<np.uint64(2*L))|y[L:]; L*=2
    r=w[16][:n]; p=16
    for q in (8,4,2,1): r=(r<<np.uint64(2*q))|w[q][p:p+n]; p+=q
    cs=np.concatenate([[0],np.cumsum(bad)]); return r,(cs[K:]-cs[:-K])==0
def pick(k): h=(k*np.uint64(0x9E3779B97F4A7C15))>>np.uint64(60); return h==0
RC=bytes.maketrans(b'ACGTN',b'TGCAN')
def table(cls):
    p='idr_%s.npz'%'_'.join(cls)
    try: z=np.load(p,allow_pickle=True); return z['k'],z['s'],list(z['n'])
    except Exception: pass
    N={}; ks=[]; ss=[]; f=gzip.open('midori_uniq.fa.gz','rt'); h=None; b=[]
    def put(h,b):
        if not h or not any(c in h for c in cls): return
        m=re.findall(r'([^;>_\s][^;]*?)_(\d+)(?:;|$)',h); sp=h.strip().strip(';').split(';')[-1]; sp=re.sub(r'_\d+$','',sp); sp=re.sub(r'^s:|^s__|^species_','',sp).replace('_',' '); i=N.setdefault(sp,len(N)); q=''.join(b).upper().replace('-','').encode()
        for t in (q,q.translate(RC)[::-1]):
            k,ok=kmers(t); g=ok&pick(k) if len(k) else ok; ks.append(k[g]); ss.append(np.full(int(g.sum()),i,np.int32))
    for l in f:
        if l[0]=='>': put(h,b); h=l; b=[]
        else: b.append(l.strip())
    put(h,b); k=np.concatenate(ks); s=np.concatenate(ss); o=np.lexsort((s,k)); k,s=k[o],s[o]; u=np.concatenate([[True],(k[1:]!=k[:-1])|(s[1:]!=s[:-1])]); k,s=k[u],s[u]; n=[a for a,_ in sorted(N.items(),key=lambda x:x[1])]
    np.savez(p,k=k,s=s,n=np.array(n,object)); return k,s,n
def run(r,cls,MB):
    k,s,n=table(cls)
    for t in range(6):
        try:
            x=json.loads(urllib.request.urlopen(urllib.request.Request(f'https://www.ebi.ac.uk/ena/portal/api/filereport?accession={r}&result=read_run&fields=fastq_ftp,scientific_name,sample_accession&format=json',headers=H),timeout=90).read())[0]; f=urllib.request.urlopen(urllib.request.Request('https://'+x['fastq_ftp'].split(';')[0],headers=H),timeout=120); break
        except Exception as e: time.sleep(15)
    got=0; d=zlib.decompressobj(31); buf=b''; nr=0; hit=collections.Counter(); W=0; t0=time.time()
    while got<MB*1e6:
        q=f.read(1<<21)
        if not q: break
        got+=len(q); y=d.decompress(q)
        while d.eof and d.unused_data: u=d.unused_data; d=zlib.decompressobj(31); y+=d.decompress(u)
        buf+=y; L=buf.split(b'\n'); m=(len(L)-1)//4; S=b'N'.join(L[1:4*m:4]); buf=b'\n'.join(L[4*m:]); nr+=m
        a,ok=kmers(S); a=a[ok]; a=a[pick(a)]; i=np.searchsorted(k,a); i[i==len(k)]=0; g=k[i]==a
        for v,j in zip(a[g],i[g]):
            W+=1; e=np.searchsorted(k,v,'right')
            for sp in s[j:e]: hit[int(sp)]+=1/(e-j)
    f.close(); T=hit.most_common(8); print(r,x['scientific_name'],x['sample_accession'],'%d reads, %.0f s, barcode words %d'%(nr,time.time()-t0,W),[(n[i],round(c,1)) for i,c in T],flush=True)
if __name__=='__main__':
    for r in sys.argv[3:]: run(r,sys.argv[1].split(','),float(sys.argv[2]))
