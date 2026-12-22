"""All mitochondrial records listed under table 3: is ATA=Met / CTN=Thr supported by their own genes? How many residues in the published proteins are affected?"""
import pickle,re,numpy as np,collections as C
exec(open('work/tools/tables.py').read().split('ids=sorted(TT)')[0])
R={r['acc']:r for r in pickle.load(open('work/data/mito.pkl','rb'))}; ix=lambda c:COD.index(c); CTN=('CTT','CTC','CTA','CTG'); rows=[]
for i,g in enumerate(G):
    if g['tt']!=3: continue
    a=K.get((i,ix('ATA')),C.Counter()); t=sum((K.get((i,ix(c)),C.Counter()) for c in CTN),C.Counter()); r=R[g['acc']]
    na=nm=nt=nT=nother=0
    for c in r['cds']:
        if not c['seq'] or not c['aa'] or c['tt']!=3: continue
        s=c['seq'][c['cs']-1:]
        for k,x in enumerate(c['aa']):
            q=s[3*k:3*k+3]
            if q=='ATA' and k>0: na+=1; nm+=x=='M'
            if q in CTN and k>0: nt+=1; nT+=x=='T'
    lA=S[i,ix('ATA'),AA.index('I')]-S[i,ix('ATA'),AA.index('M')]; lC=sum(S[i,ix(c),AA.index('L')]-S[i,ix(c),AA.index('T')] for c in CTN)
    rows.append(dict(acc=g['acc'],org=g['org'],tax=g['tax'],ATA=dict(a),CTN=dict(t),lA=float(lA),lC=float(lC),nATA=na,nATA_M=nm,nCTN=nt,nCTN_T=nT))
pickle.dump(rows,open('work/data/yeast3.pkl','wb')); print('records listed under table 3:',len(rows))
fam=C.defaultdict(list)
for r in rows: fam[r['tax'][-2] if len(r['tax'])>2 else '?'].append(r)
gen=C.defaultdict(list)
for r in rows: gen[(r['tax'][1],[t for t in r['tax'] if t.endswith('aceae') or 'incertae' in t][-1:] and [t for t in r['tax'] if t.endswith('aceae') or 'incertae' in t][-1],r['org'].split()[0].strip('[]'))].append(r)
f=lambda d,k:sum(x.get(k,0) for x in d)
for k,v in sorted(gen.items(),key=lambda z:-np.mean([x['lA']+x['lC'] for x in z[1]])):
    A=[x['ATA'] for x in v]; B=[x['CTN'] for x in v]
    print(k,'n',len(v),'| ATA at Met %d Ile %d Leu %d | CTN at Thr %d Leu %d | logodds ATA Ile-Met %.0f, CTN Leu-Thr %.0f | published: ATA->M %d/%d, CTN->T %d/%d'%(f(A,'M'),f(A,'I'),f(A,'L'),f(B,'T'),f(B,'L'),np.mean([x['lA'] for x in v]),np.mean([x['lC'] for x in v]),sum(x['nATA_M'] for x in v),sum(x['nATA'] for x in v),sum(x['nCTN_T'] for x in v),sum(x['nCTN'] for x in v)))
bad=[r for r in rows if r['lA']>20 and r['lC']>-3 or (r['lC']>20 and r['lA']>-3)]
print('contradicted on both codon sets (or one with the other silent):',len(bad),'residues affected ATA->M',sum(r['nATA_M'] for r in bad),'CTN->T',sum(r['nCTN_T'] for r in bad))
good=[r for r in rows if r['lA']<-20]; print('table 3 supported (ATA=Met):',len(good),'| mixed:',len(rows)-len(bad)-len(good),[ (r['org'],round(r['lA']),round(r['lC'])) for r in rows if r not in bad and r not in good])
