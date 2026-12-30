import json,urllib.request,urllib.parse,time,collections
F=json.load(open('final2.json',encoding='utf8')); no=[f['acc'] for f in F if not f['runs']]; G=collections.defaultdict(list)
for i in range(0,len(no),150):
    b=urllib.parse.urlencode(dict(result='read_run',fields='run_accession,sample_accession,secondary_sample_accession,study_accession,tax_id,base_count,first_public',includeAccessionType='sample',includeAccessions=','.join(no[i:i+150]),format='tsv',limit=0)).encode()
    for k in range(3):
        try: x=urllib.request.urlopen(urllib.request.Request('https://www.ebi.ac.uk/ena/portal/api/search',data=b,headers={'User-Agent':'research script','Content-Type':'application/x-www-form-urlencoded'}),timeout=60).read().decode(); break
        except Exception as e: x='';print(i,repr(e)[:90],flush=True); time.sleep(3)
    L=[l.split('\t') for l in x.strip().split('\n')]; h=L[0]
    for l in L[1:]:
        r=dict(zip(h,l)); G[r['sample_accession']].append(r)
n=0
for f in F:
    if f['acc'] in G and not f['runs']: f['runs']=[r['run_accession'] for r in G[f['acc']]]; f['project']=f['project'] or G[f['acc']][0]['study_accession']; n+=1
print('asked',len(no),'found runs for',n,collections.Counter(f['project'] for f in F if f['acc'] in G))
json.dump(F,open('final2.json','w',encoding='utf8'),ensure_ascii=False)
lab={f['label'] for f in F if f['runs']}; print('labels with public reads',len(lab),'of',len({f['label'] for f in F}),'runs',sum(len(f['runs']) for f in F),'samples with runs',sum(bool(f['runs']) for f in F))
