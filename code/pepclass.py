"""Strict test on pepsearch output, for the small group of mitochondrial peptides.
A spectrum counts only if (1) its best match is a mitochondrial peptide the nuclear proteome cannot explain, (2) it scores above EVERY
decoy (reversed-sequence) match in that group, over all files given, and (3) it beats the runner-up by 4 or more.
usage: pepclass.py out.tsv file.pkl [...]"""
import sys,pickle,collections as C,numpy as np
R=[]; nn=0
for f in sys.argv[2:]:
    X=pickle.load(open(f,'rb')); X.sort(key=lambda r:-r['score']); g=[r for r in X[:4000] if not r['decoy'] and 'nuclear' in r['cls']]; mu=np.median([r['ppm'] for r in g]); sd=max(.5,1.4826*np.median(np.abs(np.array([r['ppm'] for r in g])-mu)))
    for r in X: r['dp']=(r['ppm']-mu)/sd; r['s']=r['score']-min(r['dp']**2,60)*.35; r['f']=f.split('/')[-1][:-4]
    X.sort(key=lambda r:-r['s']); d=0; k=0
    for i,r in enumerate(X):
        d+=r['decoy']
        if d<=.01*(i+1): k=i+1
    nn+=k; print(r['f'],'spectra',len(X),'identified at 1% error',k,'mass spread %.2f ppm'%sd); R+=[r for r in X if 'nuclear' not in r['cls']]
top=max([r['s'] for r in R if r['decoy']] or [0]); T=[r for r in R if not r['decoy'] and r['s']>top and r['s']-r['second']>=4]
print('all files: identified',nn,'| mitochondrial group: targets',sum(1-r['decoy'] for r in R),'decoys',sum(r['decoy'] for r in R),'best decoy %.1f'%top,'| accepted spectra',len(T),'peptides',len({r['pep'] for r in T}))
c=dict(ATA=C.Counter(),CTN=C.Counter()); p=dict(ATA=C.defaultdict(set),CTN=C.defaultdict(set)); L=C.defaultdict(list)
for r in T:
    L[r['pep']].append(r); K={i[0][0] for i in r['info']}
    if 'mt-neutral' in K or 'BOTH' in K: continue
    for w in c:
        a={i[0][1] for i in r['info'] if i[0][0]==w}
        if a: k='/'.join(sorted(a)); c[w][k]+=1; p[w][k].add(r['pep'])
for w in c: print(w,'read as: spectra',dict(c[w]),'| distinct peptides',{k:len(v) for k,v in p[w].items()})
o=open(sys.argv[1],'w',encoding='utf8'); o.write('peptide\tgene\tcodon_and_amino_acid_chosen\tspectra\truns\tbest_score\trunner_up\tb_ions\ty_ions\tcharge\tbest_spectrum\n')
for q,l in sorted(L.items(),key=lambda x:-max(r['s'] for r in x[1])):
    r=max(l,key=lambda r:r['s']); g=sorted({i[1] for i in r['info']}); a=sorted({'/'.join(map(str,i[0])) for i in r['info']}); row=[r['form'],','.join(g),' or '.join(a),len(l),len({x['f'] for x in l}),'%.1f'%r['s'],'%.1f'%r['second'],r['b'],r['y'],r['z'],r['title']]; o.write('\t'.join(map(str,row))+'\n'); print('  ',row)
