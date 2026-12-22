"""Correction files for mitochondrial RefSeq records translated with table 3 although their genes (and NCBI Taxonomy) say table 4."""
import pickle,gzip,re,csv,collections as C
OUT='release/data/'; Y=pickle.load(open('work/data/yeast3.pkl','rb')); D,tid=pickle.load(open('work/data/tax_mismatch.pkl','rb')); code=pickle.load(open('work/data/taxcodes.pkl','rb'))
bad=[r for r in Y if (r['lA']>20 and r['lC']>-3) or (r['lC']>20 and r['lA']>-3)]; R={r['acc']:r for r in pickle.load(open('work/data/mito.pkl','rb'))}; want={r['acc'] for r in bad}|{'NC_032030'}
src={}; cur=None; import glob
for f in glob.glob('work/data/ncbi_mito/*.gbff.gz'):
    com=False; buf=''
    for l in gzip.open(f,'rt',encoding='latin-1'):
        if l.startswith('LOCUS'): cur=l.split()[1]; com=False
        elif cur in want and l.startswith('COMMENT'): com=True; buf=l[12:].strip()
        elif com and l.startswith('   '): buf+=' '+l.strip()
        elif com:
            m=re.search(r'(?:identical to|derived from)\s+([A-Z]{1,6}_?\d+(?:\.\d+)?)',buf); src[cur]=m[1] if m else ''; com=False
F1="FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"; N='TCAG'; T4={a+b+c:F1[16*i+4*j+k] for i,a in enumerate(N) for j,b in enumerate(N) for k,c in enumerate(N)}
START={'TTA','TTG','CTG','ATT','ATC','ATA','ATG','GTG'}; fa=open(OUT+'corrected_proteins_table4.faa','w'); tot=C.Counter(); rows=[]; stop=0; same=0; other=C.Counter()
for r in sorted(bad,key=lambda r:r['org']):
    x=R[r['acc']]; np=nc=nm=nt=0; aa=0
    for c in x['cds']:
        if c['tt']!=3 or not c['seq'] or not c['aa'] or c['pseudo']: continue
        s=c['seq'][c['cs']-1:]; p=''.join(T4.get(s[i:i+3],'X') for i in range(0,len(s)-2,3)); p=p[:-1] if p.endswith('*') else p
        if s[:3] in START and c['aa'][0]=='M': p='M'+p[1:]
        np+=1; aa+=len(c['aa']); stop+='*' in p
        if len(p)!=len(c['aa']): other['length differs']+=1; continue
        ch=[(i+1,a,b,s[3*i:3*i+3]) for i,(a,b) in enumerate(zip(c['aa'],p)) if a!=b]
        for i,a,b,k in ch: tot[(k,a,b)]+=1; nm+=k=='ATA'; nt+=k[:2]=='CT'
        nc+=bool(ch); fa.write('>%s_table4 %s %s [%s] %d residues differ from the published record\n'%(c['pid'],c['gene'] or c['product'],r['acc'],r['org'],len(ch))); fa.write('\n'.join(p[i:i+70] for i in range(0,len(p),70))+'\n')
    rows.append(dict(refseq=r['acc'],source_record=src.get(r['acc'],''),organism=r['org'],taxid=tid[r['acc']],table_in_record=3,table_in_NCBI_taxonomy=code.get(tid[r['acc']],''),proteins=np,proteins_changed=nc,ATA_Met_should_be_Ile=nm,CTN_Thr_should_be_Leu=nt,residues=aa,percent_wrong=round(100*(nm+nt)/aa,1),ATA_at_conserved_Met=r['ATA'].get('M',0),ATA_at_conserved_Ile=r['ATA'].get('I',0),ATA_at_conserved_Leu=r['ATA'].get('L',0),CTN_at_conserved_Thr=r['CTN'].get('T',0),CTN_at_conserved_Leu=r['CTN'].get('L',0)))
fa.close(); w=csv.DictWriter(open(OUT+'table3_records_to_correct.tsv','w',newline='',encoding='utf8'),list(rows[0]),delimiter='\t'); w.writeheader(); w.writerows(rows)
print('records',len(rows),'proteins',sum(r['proteins'] for r in rows),'changed',sum(r['proteins_changed'] for r in rows),'residues',sum(r['residues'] for r in rows),'ATA',sum(r['ATA_Met_should_be_Ile'] for r in rows),'CTN',sum(r['CTN_Thr_should_be_Leu'] for r in rows))
print('changes by codon',dict(tot)); print('proteins with an internal stop after correction',stop,'| ',dict(other)); print('source known',sum(bool(r['source_record']) for r in rows)); print([ (r['organism'],r['percent_wrong']) for r in rows if 'auris' in r['organism'] or 'hansenii' in r['organism'] or 'polymorpha' in r['organism']])
print('percent wrong range',min(r['percent_wrong'] for r in rows),max(r['percent_wrong'] for r in rows))
