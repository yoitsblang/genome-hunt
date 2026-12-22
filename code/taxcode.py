"""Compare each RefSeq mitochondrial record's transl_table with the mitochondrial code NCBI Taxonomy gives for the same taxid."""
import pickle,re,subprocess,time,collections as C,os
R=pickle.load(open('work/data/mito.pkl','rb')); tid={}
for r in R:
    m=re.search(r'taxon:(\d+)',' '.join(r['src'].get('db_xref',[]))); 
    if m: tid[r['acc']]=m[1]
ids=sorted(set(tid.values()),key=int); P='work/data/taxcodes.pkl'; code=pickle.load(open(P,'rb')) if os.path.exists(P) else {}
todo=[i for i in ids if i not in code]; print('records',len(R),'with taxid',len(tid),'distinct',len(ids),'to fetch',len(todo),flush=True); t=time.time()
for k in range(0,len(todo),400):
    b=todo[k:k+400]
    for a in range(3):
        x=subprocess.run(['curl','-s','--max-time','90','https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi','--data','db=taxonomy&retmode=xml&id='+','.join(b)],capture_output=True).stdout.decode('utf8','replace')
        if x.count('<MGCId>')>=len(b)*.9: break
        time.sleep(2)
    for q in re.split(r'\n<Taxon>\n',x)[1:]:
        i=re.search(r'<TaxId>(\d+)',q); g=re.search(r'<MGCId>(\d+)',q); ak=re.findall(r'<AkaTaxIds>(.*?)</AkaTaxIds>',q,re.S)
        if i and g:
            for z in [i[1]]+re.findall(r'<TaxId>(\d+)',' '.join(ak)): code[z]=int(g[1])
    time.sleep(.4)
pickle.dump(code,open(P,'wb')); print('codes',len(code),round(time.time()-t),'s')
D=C.defaultdict(list); n=0; ex=C.Counter()
for r in R:
    c=code.get(tid.get(r['acc'])); 
    if not c or not r['cds']: continue
    n+=1; tt=C.Counter(x['tt'] for x in r['cds']).most_common(1)[0][0]
    if tt!=c: D[(tt,c)].append((r['acc'],r['org'],[z.strip(' .') for z in r['tax'].split(';')][-1]))
print('compared',n,'mismatching',sum(map(len,D.values())))
for k,v in sorted(D.items(),key=lambda z:-len(z[1])): print('record table',k[0],'taxonomy says',k[1],'n',len(v),v[:4])
pickle.dump((dict(D),tid),open('work/data/tax_mismatch.pkl','wb'))
