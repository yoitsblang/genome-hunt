"""Are the 12 'mitochondrial' Pichia kudriavzevii genes really on nuclear chromosomes? Same question for M. bicuspidata COX6A. Then list weak-evidence records."""
import pickle,csv,subprocess,time,re,collections as C
D={d['acc']:d for d in pickle.load(open('work/data/gb_yeast_t3.pkl','rb'))[0]}
E='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
def get(u):
    for t in range(4):
        x=subprocess.run(['curl','-s','--max-time','170',u],capture_output=True,text=True,encoding='utf8').stdout
        if x.startswith('>') or '<' in x[:5]: return x
        time.sleep(4)
    return ''
Tt=str.maketrans('ACGTN','TGCAN'); G={}
for i in range(28773,28779):
    a=f'CP0{i}'; x=get(E+f'efetch.fcgi?db=nuccore&id={a}&rettype=fasta&retmode=text')
    if x: h,_,s=x.partition('\n'); G[a]=(h[:110],s.replace('\n','').upper())
    time.sleep(.5)
for a,(h,s) in G.items(): print(a,len(s),h)
for acc in sorted(k for k in D if k.startswith('MF7407')):
    s=D[acc]['seq'].upper(); L=[s[i:i+31] for i in range(0,len(s)-31,31)]; r=C.Counter()
    for a,(h,g) in G.items():
        for k in L:
            if k in g or k.translate(Tt)[::-1] in g: r[a]+=1
    print(acc,D[acc]['cds'][0][0],len(s),'31-letter pieces',len(L),'found on',dict(r))
for t in('4909','27322'):
    x=get(E+f'efetch.fcgi?db=taxonomy&id={t}&retmode=xml'); print(t,re.findall(r'<ScientificName>(.*?)</',x)[:1],'nuclear code',re.findall(r'<GCId>(\d+)',x)[:1],'mito code',re.findall(r'<MGCId>(\d+)',x)[:1]); time.sleep(.5)
R=list(csv.DictReader(open('release/data/all_yeast_records_to_correct.tsv',encoding='utf8'),delimiter='\t'))
print('--- taxonomy only'); [print(r['accession'],r['organism'],r['length'],r['last_update'],r['proteins'],r['wrong_residues'],D[r['accession']]['title'][:90]) for r in R if r['evidence']=='taxonomy only']
print('--- genes only'); [print(r['accession'],r['organism'],r['table_in_NCBI_taxonomy'],r['ATA_at_Met'],r['ATA_at_Ile'],r['CTN_at_Thr'],r['CTN_at_Leu']) for r in R if r['evidence']=='genes only']
print('--- records with no gene evidence of their own',sum(r['evidence'].startswith('taxonomy, and') for r in R)); print(C.Counter(r['organism'] for r in R if r['evidence'].startswith('taxonomy, and')).most_common(40))
