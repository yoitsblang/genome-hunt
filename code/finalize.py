"""One record table for release: yeasts + the red alga, RefSeq rows linked to their GenBank original and whether that original is already fixed."""
import csv,re,shutil,subprocess,time,os,collections as C
O='release/data/'; rd=lambda f:list(csv.DictReader(open(O+f,encoding='utf8'),delimiter='\t'))
R=rd('all_yeast_records_to_correct.tsv'); T={r['refseq']:r for r in rd('table3_records_to_correct.tsv')}
E='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=gb&retmode=text&id='
def gb(a):
    for t in range(4):
        x=subprocess.run(['curl','-s','--max-time','90',E+a],capture_output=True,text=True,encoding='utf8').stdout
        if 'LOCUS' in x: return x
        time.sleep(3)
    return ''
b=T['NC_085549']; live={}
for a in ('NC_085549','OR885327'):
    x=gb(a); live[a]=(set(re.findall(r'/transl_table=(\d+)',x)),re.search(r'LOCUS.*?(\d+) bp.*?(\d\d-\w{3}-\d{4})',x).groups(),re.search(r'VERSION\s+(\S+)',x)[1]); time.sleep(.5)
print('red alga live',live)
for a,(t,(n,d),v) in live.items():
    if t=={'3'}: R.append(dict(accession=v,organism=b['organism'],taxid=b['taxid'],last_update=d,length=n,table_in_record=3,table_in_NCBI_taxonomy=b['table_in_NCBI_taxonomy'],proteins=b['proteins'],proteins_changed=b['proteins_changed'],residues=b['residues'],wrong_residues=int(b['ATA_Met_should_be_Ile'])+int(b['CTN_Thr_should_be_Leu']),percent_wrong=b['percent_wrong'],ATA_at_Met=b['ATA_at_conserved_Met'],ATA_at_Ile=b['ATA_at_conserved_Ile'],ATA_at_Leu=b['ATA_at_conserved_Leu'],CTN_at_Thr=b['CTN_at_conserved_Thr'],CTN_at_Leu=b['CTN_at_conserved_Leu'],evidence='genes only'))
have={r['accession'].split('.')[0] for r in R}; fixed={'MT442054','MT442069','MT442067','MT442056','MT442062','MT442058','MT442060'}
for r in R:
    a=r['accession'].split('.')[0]; s='' 
    if a.startswith('NC_'): s=T[a]['source_record'] if a in T else 'LT635763' if a=='NC_032030' else '?'
    r['genbank_original']=s; r['original_status']='' if not s else 'still table 3' if s in have else 'already changed to table 4 (15-APR-2025)' if s in fixed else '?'
print(C.Counter(r['original_status'] for r in R)); assert not any('?' in r['original_status']+r['genbank_original'] for r in R)
R.sort(key=lambda r:(r['organism'],r['accession']))
with open(O+'records_to_correct.tsv','w',encoding='utf8',newline='') as o: W=csv.DictWriter(o,list(R[0]),delimiter='\t'); W.writeheader(); W.writerows(R)
s=open(O+'corrected_proteins_all_yeast_records.faa',encoding='utf8').read(); old=open(O+'corrected_proteins_table4.faa',encoding='utf8').read().split('>'); alga=[x for x in old if 'NC_085549' in x.split('\n')[0]]; print('alga proteins',len(alga),alga[0].split('\n')[0])
open(O+'corrected_proteins.faa','w',encoding='utf8').write(s+''.join('>'+x for x in alga))
for f in('all_yeast_records_to_correct.tsv','table3_records_to_correct.tsv','corrected_proteins_all_yeast_records.faa','corrected_proteins_table4.faa'): shutil.move(O+f,'work/data/old_'+f)
q=lambda L,k:sum(int(r[k]) for r in L)
for n,L in(('all',R),('RefSeq',[r for r in R if r['accession'].startswith('NC_')]),('GenBank',[r for r in R if not r['accession'].startswith('NC_')])): print(n,len(L),'species',len({r['organism'] for r in L}),'proteins',q(L,'proteins'),'changed',q(L,'proteins_changed'),'residues',q(L,'residues'),'wrong',q(L,'wrong_residues'),'%.1f%%'%(100*q(L,'wrong_residues')/q(L,'residues')),'ATA',q(L,'ATA_at_Met'),q(L,'ATA_at_Ile'),q(L,'ATA_at_Leu'),'CTN',q(L,'CTN_at_Thr'),q(L,'CTN_at_Leu'),'tax',dict(C.Counter(r['table_in_NCBI_taxonomy'] for r in L)),'over 10 kb',sum(int(r['length'])>10000 for r in L))
print('proteins in fasta',open(O+'corrected_proteins.faa',encoding='utf8').read().count('>'))
