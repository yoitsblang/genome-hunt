# nuclear test on raw reads: ribosomal genes (18S, ITS, 28S) of plant or animal A against B; which nucleus is in the tube?
import urllib.request,urllib.parse,json,time,re,zlib,sys,collections
H={'User-Agent':'research script'}; B='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'; rc=lambda s:s.translate(str.maketrans('ACGTN','TGCAN'))[::-1]; K=25
def get(u):
    for k in range(6):
        try: time.sleep(1); return urllib.request.urlopen(urllib.request.Request(u,headers=H),timeout=120).read().decode('utf8','replace')
        except Exception as e: time.sleep(10*(k+1))
    return ''
def ribo(o,n=200):
    q=urllib.parse.quote(f'({o}) AND (ribosomal[Title] OR "internal transcribed"[Title] OR 28S[Title] OR 18S[Title]) AND 300:12000[SLEN] NOT mitochondr*[Title] NOT 16S[Title] NOT 12S[Title] NOT chloroplast[Title]')
    ids=json.loads(get(B+f'esearch.fcgi?db=nuccore&retmode=json&retmax={n}&idtype=acc&term={q}') or '{}').get('esearchresult',{}).get('idlist',[]); 
    return [re.sub(r'\s','',e.split('\n',1)[1]).upper() for e in get(B+'efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id='+','.join(ids)).split('>')[1:]] if ids else []
def words(L): return {q[i:i+K] for s in L for q in (s,rc(s)) for i in range(len(q)-K+1)}
T=[("ERR15569689","\"Curculionidae\"[Organism]","\"Lepidoptera\"[Organism]")]
MB=int(sys.argv[1]); only=sys.argv[2].split(',') if len(sys.argv)>2 else None
for r,a,b in T:
    if only and r not in only: continue
    A,Bq=ribo(a),ribo(b); wa,wb=words(A),words(Bq); sh=wa&wb; wa-=sh; wb-=sh
    for k in range(6):
        try: x=json.loads(urllib.request.urlopen(urllib.request.Request(f'https://www.ebi.ac.uk/ena/portal/api/filereport?accession={r}&result=read_run&fields=fastq_ftp,scientific_name&format=json',headers=H),timeout=90).read())[0]; f=urllib.request.urlopen(urllib.request.Request('https://'+x['fastq_ftp'].split(';')[0],headers=H),timeout=120); break
        except Exception as e: time.sleep(15)
    got=0; d=zlib.decompressobj(31); buf=b''; n=nb=0; c=collections.Counter(); t0=time.time()
    while got<MB*1e6:
        q=f.read(1<<20)
        if not q: break
        got+=len(q); y=d.decompress(q)
        while d.eof and d.unused_data: u=d.unused_data; d=zlib.decompressobj(31); y+=d.decompress(u)
        buf+=y; L=buf.split(b'\n'); m=(len(L)-1)//4; buf=b'\n'.join(L[4*m:])
        for i in range(m):
            s=L[4*i+1].decode(); n+=1; nb+=len(s); g=h=z=0
            for j in range(0,len(s)-K,5):
                w=s[j:j+K]
                if w in wa: g+=1
                elif w in wb: h+=1
                elif w in sh: z+=1
            if z>=20: c['ribosome reads']+=1
            if g+h>=10: print('  read',len(s),'weevil',g,'moth',h,flush=True); c['A' if g>4*h else 'B' if h>4*g else 'mixed']+=1; c['wordsA']+=g; c['wordsB']+=h
    f.close(); print(r,x['scientific_name'],'| A',a[:40],len(A),'| B',b[:30],len(Bq),'| own words',len(wa),len(wb),'shared',len(sh),'| %d reads %.0f M letters %.0f s'%(n,nb/1e6,time.time()-t0),dict(c),flush=True)
