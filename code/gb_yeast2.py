import pickle,re,subprocess,time,collections as C,csv
D=pickle.load(open('work/data/gb_yeast.pkl','rb')); T3=[d for d in D if any(t==3 for _,t,_,_ in d['cds'])]
ids=sorted({d['taxid'] for d in T3}); M={}
for s in range(0,len(ids),150):
    x=subprocess.run(['curl','-s','--max-time','90','-d','db=taxonomy&retmode=xml&id='+','.join(ids[s:s+150]),'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'],capture_output=True).stdout.decode('utf8','replace')
    for t in re.split(r'(?=<Taxon>\s*<TaxId>\d+</TaxId>\s*<ScientificName>[^<]*</ScientificName>\s*(?:<OtherNames>|<ParentTaxId>))',x):
        i=re.search(r'<TaxId>(\d+)',t); m=re.search(r'<MGCId>(\d+)',t); l=re.search(r'<Lineage>([^<]*)',t); al=re.findall(r'<AkaTaxIds>.*?</AkaTaxIds>',t,re.S)
        if i and m: 
            M[i[1]]=(m[1],l[1] if l else ''); 
            for a in al:
                for j in re.findall(r'<TaxId>(\d+)',a): M[j]=M[i[1]]
    time.sleep(.5)
print('table-3 records',len(T3),'species ids',len(ids),'with taxonomy',sum(i in M for i in ids)); print('taxonomy code',C.Counter(M.get(d['taxid'],('?',))[0] for d in T3))
NC='TCAG'; COD=[a+b+c for a in NC for b in NC for c in NC]
def lin(d): 
    l=M.get(d['taxid'],('',''))[1].split('; '); return next((x for x in l if x.endswith('aceae')),next((x for x in l if x.endswith('ales')),'?'))
by=C.defaultdict(lambda:[0,0,0]); 
def wrong(d):
    w=n=0
    for g,t,a,loc in d['cds']:
        if t==3 and a: n+=len(a)
    return n
fam=C.defaultdict(C.Counter)
for d in T3: fam[lin(d)][M.get(d['taxid'],('?',))[0]]+=1
for f,c in sorted(fam.items(),key=lambda x:-sum(x[1].values())): print('  ',f,dict(c))
R=[d for d in T3 if d['acc'].startswith(('NC_'))]; print('RefSeq among them',len(R)); G=[d for d in T3 if not d['acc'].startswith('NC_') and M.get(d['taxid'],('?',))[0]=='4']; print('GenBank records table 3, taxonomy 4:',len(G),'species',len({d['org'] for d in G}),'long (>10 kb)',sum(d['length']>10000 for d in G)); print(C.Counter(d['date'][-4:] for d in G).most_common(12)); print(C.Counter(d['org'] for d in G).most_common(25))
pickle.dump((T3,M),open('work/data/gb_yeast_t3.pkl','wb'))
