"""Operculomyces: which contigs carry the AAG evidence, how close are they to every known genome (codon by codon), and is any single contig or gene doing all the work?"""
import pickle,sys,collections as C,numpy as np
D='F:/GenomeHunt/data/'; AA='ARNDCQEGHILKMFPSTWYV'; res={}
for x in 'ABC': res.update({f:r['p'] for f,r in pickle.load(open(D+f'mito_aln_{x}.pkl','rb')).items()})
d=pickle.load(open(D+'asm/blind_oper.pkl','rb')); H=[h for h in d['hits'] if h['assign']=='Rhizophydiales']; mp={}
for h in sorted(H,key=lambda h:-h['cov']*h['len']):
    for j,c in zip(h['cols'],h['cods']): mp.setdefault((h['gene'],j),(c,h['cov'],h['contig'],h['len']))
M,_=pickle.load(open(D+'exch.pkl','rb')); cm=pickle.load(open(D+'cm1.pkl','rb')); print('known genomes',list(M)[:12])
NEU={'AAG','AAA','ATA','TGA','AGA','AGG','CTG'}
def cmp(mm):
    s=t=0
    for k,(c,*_) in mp.items():
        if k in mm: t+=1; s+=mm[k][0]==c
    return s,t
r=[]
for n,mm in M.items(): s,t=cmp(mm); r.append((s/max(t,1),s,t,n))
print('same codon at shared positions:',[(round(a,2),s,t,n) for a,s,t,n in sorted(r,reverse=True)[:8]])
print('contigs used:'); 
for h in sorted(H,key=lambda h:-h['len']):
    a=C.Counter(); 
    for j,c in zip(h['cols'],h['cods']):
        p=res[h['gene']][j]
        if c=='AAG' and p.max()>.6: a[AA[p.argmax()]]+=1
    print('  ',h['len'],'bp cov',h['cov'],h['gene'],'columns',len(h['cols']),'AAG at',dict(a),h['top'][:2])
print('each AAG at a conserved methionine:'); G=C.Counter()
for (f,j),(c,cv,cid,L) in sorted(mp.items()):
    p=res[f][j]
    if c=='AAG' and p.max()>.6: G[f,AA[p.argmax()]]+=1; print('  ',f,j,AA[p.argmax()],'%.2f'%p.max(),'cov',cv,'| others:',{n.split('_')[0][:12]:mm[(f,j)][0] for n,mm in M.items() if (f,j) in mm and 'Parvul' not in n})
print(dict(G)); u=C.Counter(c for c,*_ in mp.values()); print('codon use',{c:u[c] for c in('AAG','AAA','ATG','ATA','TGA','TGG')},'columns',len(mp))
with open(D+'operculomyces_full.tsv','w',encoding='utf8',newline='') as fh:
    fh.write('gene\tprofile_column\tcommon_amino_acid\tweight\tcodon\tcontig_coverage\tcontig_length\n')
    for (f,j),(c,cv,cid,L) in sorted(mp.items()): p=res[f][j]; fh.write(f'{f}\t{j}\t{AA[p.argmax()] if p.max()>.6 else "var"}\t{p.max():.2f}\t{c}\t{cv:g}\t{L}\n')
