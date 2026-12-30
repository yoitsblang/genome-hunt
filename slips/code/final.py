import json,collections,re,csv,pickle
O=json.load(open('census2.json',encoding='utf8')); D=json.load(open('census2_down.json',encoding='utf8'))
par,rank,mer,sci,n2t,com=pickle.load(open('../stow/size/tax/names.pkl','rb')); del n2t,com
BAD={'postmortem','premortem','true','false','not applicable','missing'}
def ok(x): return x[6].lower() not in BAD and 'd__' not in x[6] and x[2] not in('mixed sample','synthetic metagenome') and not re.match(r'whole organism',x[6],re.I)
RIGHT={'pseudomonas aeruginosa':208964,'salmonella enterica':28901,'plasmodium falciparum':5833,'escherichia coli':562}
def fam(t,w='family'):
    t=mer.get(t,t);k=0
    while t not in(None,1) and k<60:
        if rank.get(t)==w: return t
        t=par.get(t);k+=1
R=[x for x in O if ok(x)]; DN=[x for x in D if ok(x)]
print(len(O),len(R),'| down',len(D),len(DN)); print(collections.Counter((x[6][:25],x[2][:25]) for x in DN).most_common(12))
F=[]
for x in R:
    b=RIGHT.get(x[6].lower().replace('_',' '),x[7]); d=x[1]-b
    if x[8]=='counted up' and d<=0: continue
    rel='another family' if (fam(x[1]) or -x[1])!=(fam(b) or -b) else 'same family'
    F.append(dict(acc=x[0],typed=x[6],right=b,label=x[1],label_name=x[2],kind=x[8],title=x[3],date=x[4],rel=rel))
print(len(F),collections.Counter(f['kind'] for f in F),collections.Counter(f['rel'] for f in F),collections.Counter(f['acc'][:4] for f in F))
G=collections.defaultdict(list)
for f in F: G[(f['typed'].lower().replace('_',' ')[:32],f['right'],f['kind'])].append(f)
for k,v in sorted(G.items(),key=lambda kv:-len(kv[1])): print(len(v),*k,len({f['label'] for f in v}),'labels',min(f['label'] for f in v),max(f['label'] for f in v),sorted({f['date'][:4] for f in v}),'other family',sum(f['rel']=='another family' for f in v))
json.dump(F,open('final.json','w',encoding='utf8'),ensure_ascii=False)
