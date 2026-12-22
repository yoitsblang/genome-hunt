"""Every yeast mitochondrial GenBank record outside Saccharomycetaceae: which code table do its genes carry, and what does Taxonomy say?"""
import subprocess,re,time,pickle,collections as C,sys
E='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
def get(u,data=None):
    for t in range(4):
        r=subprocess.run(['curl','-s','--max-time','200']+(['-d',data] if data else [])+[u],capture_output=True).stdout.decode('utf8','replace')
        if r and 'error' not in r[:200].lower(): return r
        time.sleep(2+2*t)
    return ''
T='Saccharomycotina[Organism] AND mitochondrion[filter] NOT Saccharomycetaceae[Organism] AND 150:400000[SLEN]'
x=get(E+'esearch.fcgi',f'db=nuccore&retmax=20000&usehistory=y&term={T.replace(" ","+")}'); n=int(re.search(r'<Count>(\d+)',x)[1]); we=re.search(r'<WebEnv>(.*?)<',x)[1]; qk=re.search(r'<QueryKey>(.*?)<',x)[1]; print('records',n,flush=True)
D=[]; B=100
for s in range(0,n,B):
    g=get(E+'efetch.fcgi',f'db=nuccore&WebEnv={we}&query_key={qk}&retstart={s}&retmax={B}&rettype=gb&retmode=text')
    for r in g.split('\n//'):
        m=re.search(r'^VERSION\s+(\S+)',r,re.M)
        if not m: continue
        cds=[]
        for c in re.finditer(r'^     CDS  .*?(?=^     \S|^ORIGIN|^CONTIG)',r,re.S|re.M):
            t=re.search(r'/transl_table=(\d+)',c[0]); a=re.search(r'/translation="([^"]*)"',c[0],re.S); gn=re.search(r'/gene="([^"]*)"',c[0]); loc=re.sub(r'\s','',c[0][21:].split('/')[0]); cds.append((gn[1] if gn else '',int(t[1]) if t else 1,re.sub(r'\s','',a[1]) if a else '',loc))
        o=re.search(r'^ORIGIN.*?\n(.*)',r,re.S|re.M); seq=re.sub(r'[^a-z]','',o[1]) if o else ''
        D.append(dict(acc=m[1],org=re.search(r'^  ORGANISM\s+(.*)',r,re.M)[1].strip(),taxid=(re.search(r'taxon:(\d+)',r) or [0,'0'])[1],date=re.search(r'^LOCUS.*?(\d\d-\w{3}-\d{4})',r,re.M)[1],title=re.sub(r'\s+',' ',(re.search(r'^DEFINITION\s+(.*?)^ACC',r,re.S|re.M) or ['',''])[1]),cds=cds,seq=seq.upper(),length=len(seq)))
    time.sleep(.4)
    if s%1000==0: print(s,len(D),flush=True)
pickle.dump(D,open('work/data/gb_yeast.pkl','wb'))
c=C.Counter(tuple(sorted({t for _,t,_,_ in d['cds']})) for d in D); print('tables used',c.most_common(10))
