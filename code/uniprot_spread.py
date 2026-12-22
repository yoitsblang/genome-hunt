import csv,subprocess,json,time,re,collections as C
P='release/data/table3_records_to_correct.tsv'; rows=list(csv.DictReader(open(P,encoding='utf8'),delimiter='\t')); fa={}
tot=0; hit=0; seqs={}
for r in rows:
    a=r['source_record'].split('.')[0]
    u=f"https://rest.uniprot.org/uniprotkb/stream?query=xref:embl-{a}&fields=accession,sequence,reviewed&format=tsv"
    x=subprocess.run(['curl','-s','--max-time','40',u],capture_output=True,text=True).stdout.strip().split('\n')[1:]
    r['uniprot_entries']=len(x); r['uniprot_reviewed']=sum('\treviewed' in l for l in x); tot+=len(x); hit+=bool(x); seqs[r['refseq']]=[l.split('\t') for l in x]; time.sleep(.15)
print('records with UniProt entries',hit,'of',len(rows),'entries',tot,'reviewed (Swiss-Prot)',sum(r['uniprot_reviewed'] for r in rows))
import pickle; R={z['acc']:z for z in pickle.load(open('work/data/mito.pkl','rb'))}; same=diff=0; ex=[]
for r in rows:
    pub={c['aa'] for c in R[r['refseq']]['cds'] if c['aa']}
    for e in seqs[r['refseq']]:
        if e[1] in pub: same+=1
        else: diff+=1; ex.append((r['organism'],e[0],e[2],len(e[1])))
print('UniProt sequence identical to the wrongly translated one:',same,'not identical:',diff,ex[:12])
w=csv.DictWriter(open(P,'w',newline='',encoding='utf8'),list(rows[0]),delimiter='\t'); w.writeheader(); w.writerows(rows)
