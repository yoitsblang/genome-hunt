"""Which tryptic peptides would tell Lys from Ser at AGG, per species and gene (7-30 residues, fully cut)."""
import pickle,re,sys
NC='TCAG'; COD=[a+b+c for a in NC for b in NC for c in NC]; T5=dict(zip(COD,'FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG'))
R={z['acc']:z for z in pickle.load(open('F:/GenomeHunt/data/mito.pkl','rb')) if z['acc'] in sys.argv[1:]}
def dig(s):
    c=[0]+[i+1 for i in range(len(s)-1) if s[i] in 'KR' and s[i+1]!='P']+[len(s)]; return {s[c[i]:c[i+1]]:c[i] for i in range(len(c)-1) if 7<=c[i+1]-c[i]<=30}
for a in sys.argv[1:]:
    print('##',a,R[a]['org'])
    for c in R[a]['cds']:
        s=c['seq'][int(c['cs'] or 1)-1:].upper(); v={}
        for q in 'KS': v[q]=dig(''.join('M' if i==0 else q if s[i:i+3]=='AGG' else T5.get(s[i:i+3],'X') for i in range(0,len(s)-2,3)).rstrip('*'))
        k=[p for p in v['K'] if p not in v['S']]; t=[p for p in v['S'] if p not in v['K']]
        if k or t: print('  ',c['gene'],s[3::].count('AGG') and len([1 for i in range(3,len(s)-2,3) if s[i:i+3]=='AGG']),'if Lys',k,'| if Ser',t)
