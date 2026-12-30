import re,glob,gzip,json,sys,numpy as np,time
import idr,asmid
want=['Heterocephalus glaber','Fukomys damarensis','Bathyergus suillus','Georychus capensis','Cryptomys hottentotus','Heliophobius argenteocinereus']
S={}
import urllib.request
def ef(u): time.sleep(1.2); return urllib.request.urlopen(urllib.request.Request('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'+u,headers=idr.H),timeout=60).read().decode()
import urllib.parse
for w in want:
    j=json.loads(ef('esearch.fcgi?db=nuccore&retmode=json&retmax=3&term='+urllib.parse.quote(f'"{w}"[Organism] AND mitochondrion[filter] AND 15000:18000[SLEN]')))['esearchresult']['idlist']
    if not j: print(w,'none'); continue
    for f in ef('efetch.fcgi?db=nuccore&rettype=fasta&id='+','.join(j)).split('>')[1:]:
        h,*q=f.split('\n'); S[h[:60]]=(w,''.join(q).encode())
K={h:np.unique(asmid.canon(idr.kmers(q)[0])) for h,(w,q) in S.items()}
hs=list(K)
for h in hs: print(h,len(K[h]),'shares with others:',[len(np.intersect1d(K[h],K[g],assume_unique=True)) for g in hs])
allk,c=np.unique(np.concatenate(list(K.values())),return_counts=True)
for r in ('ERR15323915','ERR15457150'):
    x=json.loads(asmid.opn(f'https://www.ebi.ac.uk/ena/portal/api/filereport?accession={r}&result=read_run&fields=fastq_ftp&format=json').read())[0]
    buf=b''; n={h:0 for h in hs}; seen=set()
    for y in asmid.blocks('https://'+x['fastq_ftp'].split(';')[0],60):
        buf+=y; L=buf.split(b'\n'); m=(len(L)-1)//4; s=b'N'.join(L[1:4*m:4]); buf=b'\n'.join(L[4*m:])
        a,ok=idr.kmers(s); a=asmid.canon(a[ok]); i=np.searchsorted(allk,a); i[i==len(allk)]=0; a=a[allk[i]==a]
        for h in hs: n[h]+=int(np.isin(a,K[h]).sum())
        seen.update(a.tolist())
    sn=np.array(sorted(seen),np.uint64); print(r,{h[:45]:(n[h],'%.0f%% of its words seen'%(100*np.isin(K[h],sn).mean())) for h in hs},flush=True)
