"""Every AAG at a conserved position (>60% one amino acid) in the ten genomes of the table, with what is conserved there. Same tally for ATG, true Leu codons and AAA. Writes the public list."""
import pickle,csv,collections as C,numpy as np
D='F:/GenomeHunt/data/'; AA='ARNDCQEGHILKMFPSTWYV'; res={}
for x in 'ABC': res.update({f:r['p'] for f,r in pickle.load(open(D+f'mito_aln_{x}.pkl','rb')).items()})
M,_=pickle.load(open(D+'exch.pkl','rb')); cm=pickle.load(open(D+'cm1.pkl','rb')); g=lambda v:v[0] if isinstance(v,tuple) else v; S={}
S['Globomyces pollinis-pini Arg68 (BK073065.1)']={k:g(v) for k,v in cm['Globomyces pollinis-pini'].items()}
for n,k in(('Globomyces sp. JEL0801','Globomyces_JEL0801'),('Boothiomyces sp. JEL0838','Boothiomyces_JEL0838'),('Boothiomyces macroporosus PLAUS21','Boothiomyces_PLAUS21'),('Terramyces sp. JEL0728','Terramyces_JEL0728')): S[n]={a:g(v) for a,v in M[k].items()}
S['Rhizophydium sp. 136 (NC_003053.1)']={k:g(v) for k,v in cm['Rhizophydium sp. 136'].items()}
def blind(f):
    m={}
    for h in sorted((h for h in pickle.load(open(D+f'asm/{f}.pkl','rb'))['hits'] if h['assign']=='Rhizophydiales'),key=lambda h:-h['cov']*h['len']):
        for j,c in zip(h['cols'],h['cods']): m.setdefault((h['gene'],int(j)),c)
    return m
S['Collimyces mutans (DRR194238 reads)']=blind('blind_coll')
for n,k in(('Kappamyces sp. JEL0680','Kappamyces_JEL0680'),('Kappamyces sp. JEL0829','Kappamyces_JEL0829')): S[n]={a:g(v) for a,v in M[k].items()}
S['Operculomyces laminatus (SRR5579326 reads)']=blind('blind_oper')
LEU={'TTA','TTG','CTA','CTT','CTC','CTG'}; T=C.defaultdict(C.Counter); rows=[]; pos=C.defaultdict(set)
for n,m in S.items():
    c=C.Counter(); k3=0
    for (f,j),w in sorted(m.items()):
        p=res[f][j]
        if p.max()<=.6: continue
        a=AA[p.argmax()]; q='Leu codons' if w in LEU else w
        if q in('AAG','ATG','AAA','Leu codons'): T[q][a]+=1
        if w=='AAG': c['M' if a=='M' else 'K' if a=='K' else 'other']+=1; rows.append((n,f,j,a,'%.2f'%p.max())); pos[a].add((f,j))
        k3+=w=='AAA' and a=='K'
    print(n.ljust(46),c['M'],c['K'],c['other'],k3)
for q in('AAG','ATG','Leu codons','AAA'): s=sum(T[q].values()); print(q,s,{a:f'{v} ({100*v/s:.0f}%)' for a,v in T[q].most_common(20)})
print('distinct Met positions',len(pos['M']),'distinct other',len(set().union(*(v for a,v in pos.items() if a!='M')))); hi=C.defaultdict(C.Counter)
for n,m in S.items():
    for (f,j),w in m.items():
        p=res[f][j]
        if p.max()>=.9: hi['Leu codons' if w in LEU else w][AA[p.argmax()]]+=1
print('at 90%+ positions: AAG',dict(hi['AAG'].most_common(6)),'| ATG',dict(hi['ATG'].most_common(6)),'| Leu codons',dict(hi['Leu codons'].most_common(6)))
with open('release/data/aag_every_conserved_position.tsv','w',encoding='utf8',newline='\n') as o:
    o.write('genome\tgene\tprofile_column\tconserved_amino_acid\tweight\n'); [o.write('\t'.join(map(str,r))+'\n') for r in rows]
print('rows written',len(rows))
