import json,re,os,glob
R=json.load(open('cites.json')); P={}
for c,v in R.items():
    for x in v['t']:
        if len(x)==4 and x[1] and x[1].startswith('PMC'): P.setdefault(x[1],[]).append((c,v['name'],v['orig']))
k=0
for i,l in P.items():
    f=f'pmc/{i}.xml'
    if not os.path.exists(f) or os.path.getsize(f)<2000: continue
    k+=1; x=re.sub(r'<[^>]+>',' ',open(f,encoding='utf8',errors='replace').read()); x=re.sub(r'\s+',' ',x); S=re.split(r'(?<=[.!?]) (?=[A-Z])',x)
    for s in S:
        if re.search(r'contaminat|misidentif|mis-identif|mislabel|chimer|erroneous|incorrect|misassembl|mis-assembl|wrongly|suspicious|dubious|anomal|questionable|unreliable|problematic|misplace|unexpected',s,re.I) and len(s)<1200:
            for c,n,o in l:
                g=n.replace('[','').replace(']','').split()
                if c.split('.')[0] in s or (o and o in s) or g[1] in s: print('##',i,c,n,'::',s[:420])
print(k,'of',len(P),'read')
