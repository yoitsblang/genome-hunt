import json,collections,csv,glob,re,pickle
par,rank,mer,sci,n2t,com=pickle.load(open('../stow/size/tax/names.pkl','rb')); del n2t,com
D=json.load(open('drag.json',encoding='utf8')); F=json.load(open('final.json',encoding='utf8')); acc={f['acc'] for f in F}
FIRST={'PRJEB21343':3183356,'PRJEB21368':203404,'PRJEB40320':1670606,'PRJEB4270':556182,'PRJEB64934':28930,'PRJEB37298':10090,'PRJEB35938':415540,'PRJEB19857':749906,'PRJEB2136':5833,'PRJEB21680':1313,'PRJEB2977':559292,'PRJEB32456':645582,'PRJEB9403':749906,'PRJEB5728':None}
def fam(t):
    t=mer.get(t,t);k=0
    while t not in(None,1) and k<60:
        if rank.get(t)=='family': return t
        t=par.get(t);k+=1
for p,b in FIRST.items():
    for r in D[p]['rows']:
        if len({x[0] for x in r})<3 or (p=='PRJEB2136' and r[0][0]==5855 and False): continue
        for x in r:
            if x[1] in acc or x[0]==b or x[0]==D[p]['base']: continue
            if b and p!='PRJEB19857' and x[0]<b: continue
            if p=='PRJEB2136': continue
            F.append(dict(acc=x[1],typed='',right=b,label=x[0],label_name=x[2],kind='counted up' if p!='PRJEB19857' else 'counted down',title=x[3],date=x[4],rel='another family' if b is None or (fam(x[0]) or -x[0])!=(fam(b) or -b) else 'same family',step=1)); acc.add(x[1])
print(len(F),collections.Counter(f['kind'] for f in F))
# project and reads
P={};R=collections.defaultdict(list)
for fn in glob.glob('st/PRJ*.tsv'):
    p=re.search(r'PRJ[A-Z]+\d+',fn)[0]
    for r in csv.DictReader(open(fn,encoding='utf8'),delimiter='\t',quoting=csv.QUOTE_NONE):
        if r['sample_accession'] in acc: P[r['sample_accession']]=p; R[r['sample_accession']].append(r['run_accession'])
for f in F: f['project']=P.get(f['acc'],''); f['runs']=sorted(set(R[f['acc']]))
H={9606}
print('human',sum(f['right'] in H for f in F),'with project',sum(bool(f['project']) for f in F),'runs',sum(len(f['runs']) for f in F))
no=[f for f in F if not f['project']]; print('no project known',len(no),collections.Counter((f['typed'][:28],f['kind'],f['date'][:4]) for f in no).most_common(40))
json.dump(F,open('final2.json','w',encoding='utf8'),ensure_ascii=False)
