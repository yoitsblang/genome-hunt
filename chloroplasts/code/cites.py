import json,urllib.request,urllib.parse,time
N={x[0]:x for n in (1,2,3) for x in json.load(open(f'names_{n}.json'))}; V=json.load(open('verdict.json')); st=['NC_046827.1','NC_084257.1','NC_037903.1','NC_024560.1','NC_042719.1','NC_059880.1','NC_069066.1','NC_041279.1']
L=st+[s['c'] for s in V['W']]+['NC_044864.1','NC_056914.1','NC_058304.1','NC_068875.1','NC_066675.1','NC_062796.1','NC_057190.1','NC_042942.1','NC_061699.1','NC_050347.1','NC_028618.1']; R={}
for c in L:
    if c in R: continue
    a=c.split('.')[0]; b=N[c][4]; q=f'"{a}" OR "{b}"' if b else f'"{a}"'
    try: d=json.loads(urllib.request.urlopen(urllib.request.Request('https://www.ebi.ac.uk/europepmc/webservices/rest/search?resultType=lite&pageSize=25&format=json&query='+urllib.parse.quote(q),headers={'User-Agent':'research script'}),timeout=60).read()); h=d['hitCount']; t=[(x.get('pubYear'),x.get('pmcid') or x.get('doi'),x.get('title','')[:110],x.get('journalTitle','')) for x in d['resultList']['result']]
    except Exception as e: h=-1; t=[str(e)]
    R[c]=dict(n=h,t=t,name=N[c][1],orig=b); print(c,b,N[c][1],h,flush=True); time.sleep(.6)
json.dump(R,open('cites.json','w'),ensure_ascii=False)
