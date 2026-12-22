"""Between the six Rhizophydiales genomes: what sits opposite AAG, opposite ATG, and opposite true Leu codons? Answers 'could AAG be leucine?'"""
import pickle,itertools,collections as C,numpy as np
M,cons=pickle.load(open('F:/GenomeHunt/data/exch.pkl','rb')); print({k:len(v) for k,v in M.items()})
want=['Terramyces_JEL0728','Boothiomyces_JEL0838','Globomyces_JEL0801','Boothiomyces_PLAUS21','Kappamyces_JEL0680','Kappamyces_JEL0829']
S=[next(k for k in M if w in k) for w in want]; LEU={'TTA','TTG','CTA','CTT','CTC','CTG'}; g=lambda v: v[0] if isinstance(v,tuple) else v
def tab(use):
    o={q:C.Counter() for q in('AAG','ATG','Leu')}
    for a,b in itertools.permutations(use,2):
        for k in M[a].keys()&M[b].keys():
            x,y=g(M[a][k]),g(M[b][k]); q='Leu' if x in LEU else x
            if q in o: o[q]['Leu' if y in LEU else y]+=1
    return o
o=tab(S)
for q,c in o.items():
    n=sum(c.values()); d={k:v for k,v in c.items() if k!=q}; m=sum(d.values()); print(q,'total pairs',n,'same',c[q],f'({100*c[q]/n:.0f}%) | when different:',{k:f'{v} ({100*v/m:.0f}%)' for k,v in sorted(d.items(),key=lambda z:-z[1])[:6]})
# rate that a Leu codon sits opposite, over all pairs
for q,c in o.items(): n=sum(c.values()); print('opposite',q,': any Leu codon',f"{100*c['Leu']/n:.1f}%",'| AAG or ATG',f"{100*(c['AAG']+c['ATG'])/n:.1f}%")
rng=np.random.default_rng(1); keys=sorted({k for s in S for k in M[s]}); r=[]
print('per pair of genera, share of AAG facing Leu vs true Leu facing Leu:')
gen=lambda s:s.split('_')[0]
for a,b in itertools.combinations(S,2):
    if gen(a)==gen(b): continue
    t=tab([a,b]); f=lambda q:100*t[q]['Leu']/max(1,sum(t[q].values())); print('  ',a,b,'AAG %.0f%%'%f('AAG'),'ATG %.0f%%'%f('ATG'),'Leu %.0f%%'%f('Leu'))
