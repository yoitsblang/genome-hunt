import json,re,urllib.request,time,os
H={'User-Agent':'research script'}; src=open('refl3.py',encoding='utf8').read(); exec(src[:src.index('def full(p)')])
json.dump(S,open('ref/lit3.json','w'),ensure_ascii=False); t0=time.time(); bad=0
for i,p in enumerate(need):
    f=f'ref/x/{p}.txt'
    if os.path.exists(f) and os.path.getsize(f)>3000: continue
    try:
        j=json.loads(urllib.request.urlopen(urllib.request.Request(f'https://www.ncbi.nlm.nih.gov/research/bionlp/RESTful/pmcoa.cgi/BioC_json/{p}/unicode',headers=H),timeout=60).read())
        j=j[0] if isinstance(j,list) else j; t=' . '.join(q['text'] for d in j['documents'] for q in d['passages'] if q['infons'].get('section_type')!='REF'); open(f,'w',encoding='utf8').write(t)
    except Exception as e: bad+=1
    time.sleep(.6)
print('fetched',len(need),'bad',bad,round(time.time()-t0),'s')
hit={}; W=r'misident|mislabel|misassign|chimer|erroneous|incorrect|contamin|wrong|doubt|questionable|suspicious|mistak|reidentif|re-identif|polyphyl|paraphyl|not cluster|unexpected|problematic'
for a,ps in S.items():
    n=[a.split('.')[0]]+([C[a]['src']] if C[a]['src'] else [])
    for y,p,t in ps:
        f=f'ref/x/{p}.txt'
        if not os.path.exists(f): continue
        s=re.split(r'(?<=[.;])\s+',open(f,encoding='utf8').read())
        for i,q in enumerate(s):
            if any(k in q for k in n):
                w=' '.join(s[max(0,i-1):i+2]); m=re.search(W,w,re.I)
                if m and len(w)<3000: k=max(0,m.start()-160); hit.setdefault(a,[]).append((y,p,t[:80],w[k:k+330])); break
json.dump(hit,open('ref/known.json','w'),ensure_ascii=False,indent=0); print(len(hit),'cases with a doubtful sentence')
for a,h in sorted(hit.items()):
    print('##',a,C[a]['org'],'/',C[a]['oth'],C[a]['lvl'])
    for y,p,t,w in h[:3]: print('   ',y,p,'|',w)
