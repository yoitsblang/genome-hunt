"""Facts for the NCBI letter: distance of the glass sponge code to every NCBI table, taxonomy setting, how the good records were made."""
import re,urllib.request,collections as C,time
D='F:/GenomeHunt/data/sponge/'
get=lambda u: urllib.request.urlopen(u,timeout=90).read().decode('utf8','replace')
gc=get('https://ftp.ncbi.nih.gov/entrez/misc/data/gc.prt'); print(re.findall(r'Version ([\d.]+)',gc)[0]); COD=[a+b+c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG']
T={}
for b in re.split(r'\n \{',gc)[1:]:
    i=int(re.search(r'\n\s+id (\d+)',b)[1]); T[i]=(re.search(r'name "([^"]+)"',b)[1].replace('\n',''),re.search(r'ncbieaa\s+"([^"]+)"',b)[1])
print('tables',len(T)); W=dict(zip(COD,T[5][1])); W['ATA']='I'
for i,(n,a) in sorted(T.items(),key=lambda z:sum(W[c]!=x for c,x in zip(COD,z[1][1])))[:7]: print(i,n,[(c,x,'should be',W[c]) for c,x in zip(COD,a) if W[c]!=x])
E='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
x=get(E+'efetch.fcgi?db=taxonomy&id=60882&retmode=xml'); print(re.search(r'<ScientificName>(.*?)<',x)[1],re.search(r'<MitoGeneticCode>.*?<MGCId>(\d+)</MGCId>\s*<MGCName>(.*?)<',x,re.S).groups())
txt=open(D+'recount.gb',encoding='utf8').read(); te=[]; tx=C.Counter()
for r in txt.split('\n//'):
    v=re.search(r'^VERSION\s+(\S+)',r,re.M)
    if not v or '/translation=' not in r: continue
    k=len(re.findall(r'/transl_except=',r)); tb=set(re.findall(r'/transl_table=(\d+)',r))
    if tb=={'5'} or v[1].startswith('NC_'): te.append((v[1],re.search(r'ORGANISM\s+(.*)',r)[1],sorted(tb),'transl_except',k,(re.search(r'(?:identical to|derived from)\s+(\S+)',r) or ['',''])[1],(re.search(r'  TITLE\s+(.*?)\n  JOURNAL',r,re.S) or ['',''])[1].replace('\n            ',' ')[:110]))
for t in te: print(t)
