import json,numpy as np
N={x[0]:x for n in (1,2,3) for x in json.load(open(f'names_{n}.json'))}; J={x['c']:x for x in json.load(open('judge.json'))}
W=[];U=[];OK=[]
for lev in ('family','genus'):
    for r in json.load(open(f'barcode_{lev}.json')):
        x=J[r['c']]; m=[v[0] for v in r['v'] if v[2]=='matK' and v[0]>0]; b=[v[0] for v in r['v'] if v[2]=='rbcL' and v[0]>0]; own=N[r['c']][4]
        s=dict(c=r['c'],sp=r['sp'],like=r['like'],lev=lev,idf=x['idf'],share=x['share'],nm=len(m),mm=float(np.median(m)) if m else None,mx=max(m) if m else None,nb=len(b),bm=float(np.median(b)) if b else None,bx=max(b) if b else None)
        if (m and len(m)>=2 and s['mm']<98.3) or (not m and len(b)>=2 and s['bm']<98.5) or (len(m)==1 and m[0]<97 and b and s['bm']<98.6): W.append(s)
        elif not m and not b: U.append(s)
        elif (m and s['mm']>=99) or (b and s['bm']>=99.4): OK.append(s)
        else: U.append(s)
json.dump(dict(W=W,U=U,OK=OK),open('verdict.json','w'))
for t,l in (('WRONG',W),('UNDECIDED',U),('NAME FITS',OK)):
    print('==',t,len(l))
    for s in l: print(s['lev'],s['c'],s['sp'],'~',s['like'],s['idf'],'share',s['share'],'| matK n=%s med %s max %s | rbcL n=%s med %s max %s'%(s['nm'],s['mm'],s['mx'],s['nb'],s['bm'],s['bx']))
