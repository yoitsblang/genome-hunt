"""v3: nuclear genes and weak-evidence records split off. Full lists: every yeast mitochondrial record (GenBank + RefSeq) on the wrong table, corrected proteins, UniProt entries with exact residue changes."""
import re,pickle,csv,collections as C
O='release/data/'; keep,hit,S,wt=pickle.load(open('work/data/gb_yeast_uni.pkl','rb')); D={d['acc']:d for d in pickle.load(open('work/data/gb_yeast_t3.pkl','rb'))[0]}
NC='TCAG'; COD=[a+b+c for a in NC for b in NC for c in NC]; T4=dict(zip(COD,'FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG')); T3=dict(T4); T3['ATA']='M'; CT=('CTT','CTC','CTA','CTG')
for x in CT: T3[x]='T'
Tt=str.maketrans('ACGTN','TGCAN')
def cut(d,loc):
    if re.search(r'[A-Z]\w*\.\d+:',loc): return None
    s=''.join(d['seq'][int(a)-1:int(b or a)] for a,b in re.findall(r'(\d+)(?:\.\.[<>]?(\d+))?',loc))
    if loc.startswith('complement('): return s.translate(Tt)[::-1]
    return None if 'complement(' in loc else s
changes={}; cor={}; rows=[]; stops=0
for r in keep:
    d=D[r['accession']]; w=n=pc=aa=0
    for g,t,a,loc in d['cds']:
        if t!=3 or not a: continue
        s=cut(d,loc); 
        if not s: continue
        off=max(range(3),key=lambda o:sum(T3.get(s[k:k+3],'X')==y for k,y in zip(range(o,len(s)-2,3),a))); cd=[s[k:k+3] for k in range(off,len(s)-2,3)][:len(a)]
        if sum(T3.get(x,'X')==y for x,y in zip(cd,a))<.9*len(a): continue
        nums=re.sub(r'[a-z(),]*','',loc); part5=off>0 or (loc.rstrip(')').split('..')[-1].startswith('>') if loc.startswith('complement(') else re.sub(r'^[a-z(]*','',loc).startswith('<'))  # no real start codon in the record
        new=list(a); ch=[]
        for i,(x,y) in enumerate(zip(cd,a)):
            if (i or part5) and (x=='ATA' or x in CT) and y==T3[x]: new[i]=T4[x]; ch.append(f'{y}{i+1}{T4[x]}')
        n+=1; aa+=len(a); w+=len(ch); pc+=bool(ch)
        if ch: changes[a]=ch; cor[(d['acc'],g or '?',d['cds'].index((g,t,a,loc))+1)]=(d['org'],''.join(new),len(ch))
    ev='genes and taxonomy' if (r['CTN_Leu']+r['ATA_Ile']>r['CTN_Thr']+r['ATA_Met']) and r['taxonomy_code']=='4' else 'genes only' if r['taxonomy_code']!='4' else 'taxonomy, and genes of the same species' 
    rows.append(dict(accession=d['acc'],organism=d['org'],taxid=r['taxid'],last_update=d['date'],length=d['length'],table_in_record=3,table_in_NCBI_taxonomy=r['taxonomy_code'],proteins=n,proteins_changed=pc,residues=aa,wrong_residues=w,percent_wrong=round(100*w/max(1,aa),1),ATA_at_Met=r['ATA_Met'],ATA_at_Ile=r['ATA_Ile'],ATA_at_Leu=r['ATA_Leu'],CTN_at_Thr=r['CTN_Thr'],CTN_at_Leu=r['CTN_Leu'],evidence=ev))
sp=C.defaultdict(lambda:[0,0])
for r in rows: sp[r['organism']][0]+=r['CTN_at_Leu']+r['ATA_at_Ile']; sp[r['organism']][1]+=r['CTN_at_Thr']+r['ATA_at_Met']
for r in rows:
    if r['evidence'].startswith('taxonomy') and not sp[r['organism']][0]>sp[r['organism']][1]: r['evidence']='taxonomy only'
rows.sort(key=lambda r:(r['organism'],r['accession']))
T12=dict(T4); T12.update(ATA='I',TGA='*',CTG='S'); T1=dict(T4); T1['TGA']='*'
NUC={a:(1,'on nuclear chromosomes of strain CBS573 (CP028774 to CP028777)') for a in D if a.startswith('MF7407')}; NUC['OQ999353.1']=(12,'COX6A, a gene kept in the nucleus in other yeasts; not checked against a genome')
def tier(r):
    if r['accession'] in NUC: return 'nuclear'
    if not r['wrong_residues']: return 'none'
    return 'weak' if r['evidence']=='taxonomy only' else 'main'
B=C.defaultdict(list); [B[tier(r)].append(r) for r in rows]; main=B['main']; mainacc={r['accession'] for r in main}
def tsv(f,R,keys=None):
    with open(O+f,'w',encoding='utf8',newline='') as o: W=csv.DictWriter(o,keys or list(R[0]),delimiter='\t',extrasaction='ignore'); W.writeheader(); W.writerows(R)
tsv('all_yeast_records_to_correct.tsv',main); tsv('records_not_judged.tsv',B['weak'])
N=[]
for r in B['nuclear']:
    d=D[r['accession']]; code,why=NUC[r['accession']]; T={1:T1,12:T12}[code]
    for g,t,a,loc in d['cds']:
        s=cut(d,loc); off=max(range(3),key=lambda o:sum(T3.get(s[k:k+3],'X')==y for k,y in zip(range(o,len(s)-2,3),a))); cd=[s[k:k+3] for k in range(off,len(s)-2,3)][:len(a)]
        ch=[f'{y}{i+1}{T[x]}' for i,(x,y) in enumerate(zip(cd,a)) if i and T.get(x,'X')!=y and T3.get(x)==y]
        N.append(dict(accession=d['acc'],organism=d['org'],gene=g,table_in_record=3,correct_nuclear_table=code,length=len(a),wrong_residues=len(ch),final_stop_read_as_Trp=sum(c.endswith('*') and c[1:-1]==str(len(a)) for c in ch),basis=why,changes=','.join(ch)))
tsv('nuclear_genes_labelled_mitochondrial.tsv',N)
with open(O+'corrected_proteins_all_yeast_records.faa','w',encoding='utf8') as o:
    n=0
    for (a,g,nth),(org,s,k) in sorted(cor.items(),key=lambda x:(x[0][0],x[0][2])):
        if a in mainacc: n+=1; o.write(f'>{a}|{g}|CDS_{nth}|table4 [{org}] {k} residues changed\n'); [o.write(s[i:i+70]+'\n') for i in range(0,len(s),70)]
print('corrected proteins',n)
U=[]; un=[]; uw=[]
for k,v in hit.items():
    src=S[v[2]]; m=[a for a in src if a in mainacc]; q=[a for a in src if a in NUC]; c=changes.get(v[2],[])
    nm=v[1].split(' (')[0]; best=[z for z in m if D[z]['org']==nm]
    row=(k,v[0],nm,(best or m or q or src)[0],len(v[2]),len(c),','.join(c))
    if c: (U if m else un if q else uw).append(row)
U.sort(key=lambda u:(u[1]!='reviewed',u[2],u[0]))
H='uniprot\treviewed\torganism\texample_source_record\tlength\tresidues_that_change\tchanges\n'
with open(O+'uniprot_entries_to_correct.tsv','w',encoding='utf8') as o: o.write(H); [o.write('\t'.join(map(str,u))+'\n') for u in U]
nc={(x['accession']):x for x in N}
with open(O+'uniprot_entries_nuclear_genes.tsv','w',encoding='utf8') as o: o.write(H); [o.write('\t'.join(map(str,u[:5]+(nc[u[3]]['wrong_residues'],nc[u[3]]['changes'])))+'\n') for u in sorted(un)]
s=lambda R,k:sum(r[k] for r in R)
for nm,R in(('GenBank',[r for r in main if not r['accession'].startswith('NC_')]),('RefSeq',[r for r in main if r['accession'].startswith('NC_')]),('weak',B['weak'])): print(nm,'records',len(R),'species',len({r['organism'] for r in R}),'over 10 kb',sum(r['length']>10000 for r in R),'proteins',s(R,'proteins'),'changed',s(R,'proteins_changed'),'residues',s(R,'residues'),'wrong',s(R,'wrong_residues'),'%.1f%%'%(100*s(R,'wrong_residues')/s(R,'residues')),'ATA M/I/L',s(R,'ATA_at_Met'),s(R,'ATA_at_Ile'),s(R,'ATA_at_Leu'),'CTN T/L',s(R,'CTN_at_Thr'),s(R,'CTN_at_Leu'),dict(C.Counter(r['evidence'] for r in R)))
print('main species',len({r['organism'] for r in main}),'nuclear records',len(N),'final stops',sum(x['final_stop_read_as_Trp'] for x in N),'no change needed',len(B['none']))
print('UniProt main',len(U),'reviewed',sum(u[1]=='reviewed' for u in U),'species',len({u[2] for u in U}),'residues',sum(u[5] for u in U),'| nuclear',len(un),'| weak',[(u[0],u[1],u[2],u[3]) for u in uw])
print('species where the genes disagree with the call:',[(o,v) for o,v in sp.items() if v[1]>v[0]]); print('mixed signals (some table-3 votes):',[(o,v) for o,v in sorted(sp.items(),key=lambda x:-x[1][1]) if v[1]][:25])
