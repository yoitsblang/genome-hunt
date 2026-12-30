import csv,glob,re,collections,json
out={}
for fn in sorted(glob.glob('st/*.tsv')):
    p=fn[-14:-4].strip('\\/'); p=re.search(r'PRJ\w+',fn)[0]; S={}
    for r in csv.DictReader(open(fn,encoding='utf8'),delimiter='\t',quoting=csv.QUOTE_NONE):
        if r.get('tax_id','').isdigit(): S.setdefault(r['sample_accession'],dict(t=int(r['tax_id']),n=r['scientific_name'],ti=r['sample_title'],al=r['sample_alias'],runs=[],d=r['first_public'],b=0)); 
        if r['sample_accession'] in S: S[r['sample_accession']]['runs'].append(r['run_accession']); S[r['sample_accession']]['b']+=int(r['base_count'] or 0)
    cnt=collections.Counter(s['t'] for s in S.values()); base=cnt.most_common(1)[0]
    best=None
    for how in ('title','alias','acc'):
        g=collections.defaultdict(list)
        for a,s in S.items():
            w=a if how=='acc' else (s['ti'] if how=='title' else s['al']); m=re.findall(r'\d+',w or '')
            if not m: continue
            pre=re.sub(r'\d+','#',w); g[(pre,int(m[-1])-s['t'])].append(a)
        D={k:v for k,v in g.items() if len({S[a]['t'] for a in v})>=3}
        # inside one offset only stretches that hold at least 3 different numbers and are not the honest base alone
        n=sum(len(v) for v in D.values())
        if best is None or n>best[0]: best=(n,how,D)
    n,how,D=best; print(p,len(S),'samples; most common',base,S[next(a for a in S if S[a]['t']==base[0])]['n'][:40],'| step rows',len(D),'samples',n,'by',how)
    for k,v in sorted(D.items(),key=lambda kv:-len(kv[1]))[:7]:
        t=sorted((S[a]['t'],S[a]['n']) for a in v); print('    ',len(v),t[0],'->',t[-1],k[0][:20])
    out[p]=dict(base=base[0],how=how,rows=[sorted([(S[a]['t'],a,S[a]['n'],S[a]['ti'],S[a]['d'],S[a]['runs'][:3],S[a]['b']) for a in v]) for v in D.values()],n=len(S),counts=cnt.most_common(12))
json.dump(out,open('drag.json','w',encoding='utf8'),ensure_ascii=False)
