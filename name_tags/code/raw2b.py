# raw reads of each animal case: how many reads carry the barcode region of the named species, of the stray one, and how many the filed mitochondrion
import urllib.request,json,time,re,zlib,sys,glob,collections,gzip,os
from cases import C
H={'User-Agent':'research script'}; k0,n0,MB=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]); rc=lambda s:s.translate(str.maketrans('ACGTN','TGCAN'))[::-1]; K=25
meta=json.load(open('meta.json')); J={r['acc']:r for r in json.load(open('judge.json'))}; bar=json.load(open('bar_own.json')); done={o['acc'] for o in map(json.loads,open('raw2b.jsonl')) if o['mb']>=MB*.9} if os.path.exists('raw2b.jsonl') else set()
FS=json.load(open('famseq.json')); S={}
for f in glob.glob('fa/mt_*.fa'):
    for e in open(f).read().split('>')[1:]:
        h,q=e.split('\n',1); a=h.split(' ',1)[0]
        if a in C: S[a]=re.sub(r'\s','',q).upper()
def words(L): return {q[i:i+K] for s in L for q in (s,rc(s)) for i in range(len(q)-K+1)}
for a in [x for x in C if x not in done][k0::n0]:
    runs=re.findall(r'[ES]RR\d+',meta[a]['sra']); pick=None
    for r in runs:
        try: x=json.loads(urllib.request.urlopen(urllib.request.Request(f'https://www.ebi.ac.uk/ena/portal/api/filereport?accession={r}&result=read_run&fields=fastq_ftp,fastq_bytes,scientific_name,instrument_platform,library_strategy,submitted_ftp&format=json',headers=H),timeout=90).read())[0]
        except Exception as e: continue
        if x['library_strategy'] in ('WGS','WGA','','OTHER') and x['fastq_ftp']: pick=pick or (r,x)
    if not pick: print(a,'no run',runs,flush=True); continue
    r,x=pick; mt=words([S[a]]); own=words(bar[a]['own']); st=words(bar[a]['stray']); sh=own&st; own-=sh; st-=sh; fam=words([q for _,q in FS[a]])-mt
    u='https://'+x['fastq_ftp'].split(';')[0]; got=0; d=zlib.decompressobj(31); buf=b''; n=nb=0; c=collections.Counter(); ex=[]; keep=[]; t0=time.time()
    try:
        for z in range(8):
            try: f=urllib.request.urlopen(urllib.request.Request(u,headers=H),timeout=120); break
            except Exception as e: time.sleep(15)
        while got<MB*1e6:
            b=f.read(1<<20)
            if not b: break
            got+=len(b); y=d.decompress(b)
            while d.eof and d.unused_data: q=d.unused_data; d=zlib.decompressobj(31); y+=d.decompress(q)
            buf+=y; L=buf.split(b'\n'); m=(len(L)-1)//4; buf=b'\n'.join(L[4*m:])
            for i in range(m):
                s=L[4*i+1].decode(); n+=1; nb+=len(s); w=[s[j:j+K] for j in range(0,len(s)-K,15)]
                if not w: continue
                h=sum(z in mt for z in w); v=sum(z in fam for z in w)
                if h>=.4*len(w): c['filed']+=1
                elif v>=max(4,.02*len(w)): c['other mitochondrion']+=1; keep.append(s) if len(keep)<12 else None
                g=sum(z in own for z in w); q=sum(z in st for z in w)
                if g>=8 and g>2*q: c['own']+=1; ex.append(s) if len(ex)<3 else None
                if q>=8 and q>2*g: c['stray']+=1
        f.close()
    except Exception as e: print(a,'broke',e,flush=True)
    o=dict(acc=a,org=J[a]['org'],stray=C[a],run=r,platform=x['instrument_platform'],file=[z.split('/')[-1] for z in x['submitted_ftp'].split(';')][:1],reads=n,letters=nb,mb=got/1e6,count=c,n_own=len(bar[a]['own']),n_stray=len(bar[a]['stray']),ex=ex,keep=keep); open('raw2b.jsonl','a').write(json.dumps(o)+'\n'); print(a,J[a]['org'],'|',r,x['instrument_platform'],'%d reads, %.0f M letters, %.0f s'%(n,nb/1e6,time.time()-t0),dict(c),flush=True)
