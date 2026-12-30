import json,urllib.request,urllib.parse,time,re,numpy as np,idr,asmid
def ef(u):
    time.sleep(1.2); return urllib.request.urlopen(urllib.request.Request('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'+u,headers=idr.H),timeout=60).read().decode()
g=ef('efetch.fcgi?db=nuccore&rettype=gb&id=NC_027742.1,NC_015112.1,KT321364.1,JF923721.1')
seq={}
for r in g.split('\n//')[:-1]:
    a=re.search(r'VERSION\s+(\S+)',r).group(1); s=''.join(re.findall(r'[a-z]+',re.sub(r'\d','',r.split('ORIGIN')[1]))).upper(); seq[a]=s
    print('==',a,re.search(r'DEFINITION\s+(.*)',r).group(1),len(s)); print('\n'.join(l for l in r.split('FEATURES')[0].split('\n') if re.search(r'AUTHORS|TITLE|JOURNAL|COMMENT|identical|derived|PUBMED|DATE|LOCUS',l))[:900]); m=re.search(r'source .*?gene ',r,re.S); print(re.sub(r'\s+',' ',m.group(0))[:400] if m else '')
K={a:np.unique(asmid.canon(idr.kmers(s.encode())[0])) for a,s in seq.items()}
for a in K: print(a,{b:len(np.intersect1d(K[a],K[b])) for b in K})
# independent pieces of Fukomys and Heterocephalus from other labs (cytb, 12S, CO1)
for sp in ('Fukomys damarensis','Heterocephalus glaber'):
    ids=json.loads(ef('esearch.fcgi?db=nuccore&retmode=json&retmax=40&term='+urllib.parse.quote(f'"{sp}"[Organism] AND mitochondrion[filter] AND 300:3000[SLEN]')))['esearchresult']['idlist']
    fa=ef('efetch.fcgi?db=nuccore&rettype=fasta&id='+','.join(ids)) if ids else ''
    for f in fa.split('>')[1:]:
        h,*q=f.split('\n'); k=np.unique(asmid.canon(idr.kmers(''.join(q).upper().encode())[0]))
        if len(k): print(sp,h[:70],len(k),{b:'%.2f'%(len(np.intersect1d(k,K[b]))/len(k)) for b in K})
