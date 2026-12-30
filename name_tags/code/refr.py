# second route: few or mixed own barcodes
import json,collections,pickle
B=json.load(open('ref/bc.json')); R={r['acc']:r for r in json.load(open('ref/ref.json'))}; F={x['acc'] for x in json.load(open('ref/k.json'))}
par,rank,*_r=pickle.load(open('size/tax/names.pkl','rb')); sci=_r[1]
def up(t,w):
    t=int(t)
    for _ in range(60):
        if rank.get(t)==w: return sci.get(t)
        p=par.get(t)
        if p in (None,t,1): return None
        t=p
sp2=lambda x:' '.join(x.replace('cf. ','').replace('aff. ','').split()[:2]); out=[]
for a,r in R.items():
    if a in F or ' x ' in r['org']: continue
    o=B['OWN'].get(a,[]); n=B['nown'].get(a,0); h=B['HIT'].get(a,[]); g=r['org'].split()[0]; fam=up(r['taxid'],'family')
    f=[t for t in h if t[0]>=.7 and sp2(t[3])!=sp2(r['org'])]; own=[t for t in o if t[0]>=.5]
    if len(f)<3: continue
    c=collections.Counter((t[1],t[2],sp2(t[3])) for t in f); (fa,ge,sp),k=c.most_common(1)[0]
    if ge==g or k<3: continue
    fr=len(own)/max(min(n,60),1)
    if (n>=5 and fr<=.2) or n<=1 and not own: out.append(('MIX' if n>=5 else 'FEW',fa!=fam,a,r['org'],fam,n,len(own),sp,fa,k,c.most_common(1)[0][1]/len(f)))
print(len(out))
for x in sorted(out,key=lambda x:(x[0],not x[1])): print(x[0],'FAM' if x[1] else 'gen',x[2],x[3],'(%s)'%x[4],'own',x[5],x[6],'|',x[7],'(%s)'%x[8],x[9],'%.2f'%x[10])
json.dump(out,open('ref/route2.json','w'))
