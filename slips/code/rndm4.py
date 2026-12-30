import json,re,urllib.request,time,collections
R={r[1]:r for r in json.load(open('rndm3.json'))}; D={}
for l in open('rndm3.jsonl',encoding='utf8'): d=json.loads(l); D[d['run']]=d
import os
F='rndm3_align.json'; A=json.load(open(F)) if os.path.exists(F) else {}
todo=[r for r in D if r not in A]
for i in range(0,len(todo),25):
    P=todo[i:i+25]
    for k in range(3):
        try: x=urllib.request.urlopen(urllib.request.Request('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&retmode=xml&id='+','.join(P),headers={'User-Agent':'research script'}),timeout=90).read().decode('utf8','replace'); break
        except Exception as e: x=''; time.sleep(5)
    time.sleep(1.3)
    for m in re.finditer(r'<RUN accession="([A-Z0-9]+)".*?</RUN>',x,re.S):
        t=m[0]; q=re.search(r'<Table name="PRIMARY_ALIGNMENT">.*?<Rows count="(\d+)"',t,re.S); a=re.search(r'assembly="([^"]+)"',t[:900]); da=re.search(r'published="(\d{4}-\d\d)',t[:900]); f=re.findall(r'filename="'+m[1]+r'"[^>]*date="(\d{4}-\d\d)',t)
        A[m[1]]=(int(q[1]) if q else 0,a[1] if a else None,da[1] if da else None,f[0] if f else None)
json.dump(A,open(F,'w'))
T=collections.defaultdict(collections.Counter); ex=[]; nolab=[]
for r,d in D.items():
    if r not in A or not d['tab'] or not d['total']: continue
    n,ref,pub,load=A[r]; t=int(R[r][3]); un=d['total']-(d['analysed'] or 0); own=sum(x[3] for x in d['tab'] if x[0]==t); y=(pub or '0')[:7]
    if n==0: k='no aligned reads'
    elif un<0.02*d['total']: k='aligned, read in full'
    elif own>=n//2 and own-n<0.5*n: k='aligned reads all on the label' + (', to the read' if own in (n,n//2) else ' (plus some)')
    elif own==0: k='aligned reads left out'
    else: k='other'; ex.append((r,R[r][4],n,own,un,d['total']))
    T[y][k]+=1; T['all'][k]+=1
for y in sorted(T): print(y,dict(T[y]))
print(ex[:12]); json.dump({k:dict(v) for k,v in T.items()},open('rndm4.json','w'))
