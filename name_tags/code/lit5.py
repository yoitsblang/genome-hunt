import json,re,urllib.request,urllib.parse,time,os,concurrent.futures as cf
H={'User-Agent':'research script'}; T=json.load(open('ref/table.json',encoding='utf8')); C={r['reference']:r for r in T}; L=json.load(open('ref/lit3.json'))
def get(u,n=4):
    for k in range(n):
        try: return urllib.request.urlopen(urllib.request.Request(u,headers=H),timeout=45).read().decode()
        except Exception: time.sleep(2*(k+1))
    return ''
def search(a):
    x=C[a]; n=[a.split('.')[0]]+([x['source'].split('.')[0]] if x['source'] else [])
    r=get('https://www.ebi.ac.uk/europepmc/webservices/rest/search?query='+urllib.parse.quote('('+' OR '.join('"%s"'%i for i in n)+')')+'&format=json&pageSize=60')
    try: return a,[(t.get('pubYear'),t.get('pmcid'),t.get('title','')) for t in json.loads(r)['resultList']['result'] if t.get('pmcid')]
    except Exception: return a,None
with cf.ThreadPoolExecutor(3) as ex: S=dict(ex.map(search,[a for a in C if a not in L]))
print('new searches',len(S),'failed',sum(v is None for v in S.values())); L.update({a:v or [] for a,v in S.items()}); json.dump(L,open('ref/lit3.json','w'),ensure_ascii=False)
need=sorted({p[1] for a in C for p in L[a]}); ok=lambda p: os.path.exists(f'ref/x/{p}.txt') and os.path.getsize(f'ref/x/{p}.txt')>3000; t0=time.time()
def full(p):
    if ok(p): return
    try:
        j=json.loads(get(f'https://www.ncbi.nlm.nih.gov/research/bionlp/RESTful/pmcoa.cgi/BioC_json/{p}/unicode',1)); j=j[0] if isinstance(j,list) else j
        open(f'ref/x/{p}.txt','w',encoding='utf8').write(' . '.join(q['text'] for d in j['documents'] for q in d['passages'] if q['infons'].get('section_type')!='REF'))
    except Exception: pass
with cf.ThreadPoolExecutor(2) as ex: list(ex.map(full,need))
W=r'misident|mislabel|misassign|chimer|erroneous|incorrect|contamin|wrong|doubt|questionable|suspicious|mistak|reidentif|re-identif|polyphyl|paraphyl|not cluster|unexpected|problematic'
q108=[a for a in C if C[a]['level']!='same genus']; u=lambda S:{p[1] for a in S for p in L[a]}
for n,s in (('259',C),('108',q108)): P=u(s); print(n,'papers',len(P),'readable',sum(map(ok,P)),'records with a paper',sum(bool(L[a]) for a in s))
for a in S:
    n=[a.split('.')[0]]+([C[a]['source'].split('.')[0]] if C[a]['source'] else [])
    for y,p,t in L[a]:
        if not ok(p): continue
        s=re.split(r'(?<=[.;])\s+',open(f'ref/x/{p}.txt',encoding='utf8').read())
        for i,z in enumerate(s):
            if any(k in z for k in n):
                w=' '.join(s[max(0,i-1):i+2]); m=re.search(W,w,re.I)
                if m and len(w)<3000: print('##',a,C[a]['label'],'/',C[a]['dna_says'],y,p,'|',w[max(0,m.start()-200):m.start()+230]); break
print(round(time.time()-t0),'s')
