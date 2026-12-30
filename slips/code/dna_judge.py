import json,pickle,collections,sys
par,rank,mer,sci,n2t,com=pickle.load(open('../stow/size/tax/names.pkl','rb')); del n2t,com
def lin(t):
    s=[];k=0;t=mer.get(t,t)
    while t not in (None,1) and k<60: s.append(t);t=par.get(t);k+=1
    return s
def fam(t):
    L=lin(t)
    for w in ('family','order','class','phylum','kingdom','superkingdom','domain','acellular root'):
        for x in L:
            if rank.get(x)==w: return x
    return L[-1] if L else None
D={}
for f in sys.argv[2:]:
    for l in open(f,encoding='utf8'):
        r=json.loads(l); D[r['run']]=r
W=json.load(open(sys.argv[1])); EXP=json.load(open('expect.json')); R=collections.defaultdict(list)
for p,kind,acc,t,name,run in W:
    d=D.get(run)
    if not d or not d['tab'] or d['identified']<200: R[(p,kind)].append((None,acc,t,name,run)); continue
    c={x[0]:x[2] for x in d['tab']}; own=sum(x[3] for x in d['tab'] if x[0]==t and kind=='row' and x[3]>0.0*d['identified']); own=own if d['analysed'] and d['analysed']<0.98*d['total'] else 0; tot=max(1,d['identified']-own); e=EXP.get(p); fe=fam(e) if e else None; fl=fam(t)
    se=c.get(fe,0)/tot if fe else 0; sl=max(0,c.get(fl,0)-(own if c.get(fl,0)>=own else 0))/tot; top=None
    for x in sorted(d['tab'],key=lambda x:-x[2]):
        if x[0]!=t and rank.get(x[0]) in('species','genus','family'): top=x[1]; break
    v='too few' if tot<200 else 'same family' if fe==fl else 'firm' if se>=0.5 and sl<0.01 else 'label right' if sl>=0.5 and se<0.01 else 'label not seen' if (not e and sl<0.01) else 'open'
    R[(p,kind)].append((v,acc,t,name,run,round(se,3),round(sl,4),top,tot,round(own/d['identified'],2)))
json.dump({'|'.join(k):v for k,v in R.items()},open(sys.argv[1].replace('list','out'),'w'),ensure_ascii=False)
for k,v in sorted(R.items()):
    c=collections.Counter(x[0] for x in v); print(*k,dict(c)); 
    for x in [x for x in v if x[0] in('open','label right')][:4]: print('      ',x[1:])
