import json,re,numpy as np,collections
V=json.load(open('verdict.json')); net={r['acc']:r for r in json.load(open('net.json'))}; z=np.load('bhits.npz'); D=json.load(open('bnames.json')); M=D['M']; ix={a:i for i,a in enumerate(M)}; b,g,s=z['b'],z['g'],z['s']; o=np.argsort(g,kind='stable'); b,g,s=b[o],g[o],s[o]; st=np.searchsorted(g,np.arange(len(M)+1))
def tax(h): m=re.search(r'f:([^,]*)_\d+,g:([^,]*)_\d+,s:(.*)_(\d+);?$',h); return m.groups()[:3] if m else ('','','')
extra=['OZ587266.1','OZ076404.1','OZ320404.1','OZ556145.1','OZ556007.1','OZ541191.1']
J={r['acc']:r for r in json.load(open('judge.json'))}
for x in [v for v in V if v['cl'][0] in 'AB']+[dict(acc=a,org=J[a]['org'],fam=J[a]['fam'],top=J[a].get('top',''),cl='x') for a in extra]:
    i=ix[x['acc']]; c=collections.Counter()
    for k in range(st[i],st[i+1]):
        if s[k]>=.6: c[tax(D['names'][b[k]][0])[2]]+=1
    n=net[x['acc']]; f=lambda t:t[0] if t[0] is not None else '-'
    print(x['cl'][0],x['acc'],x['org'][:26],'| barcodes >=97.5%:',c.most_common(4),'| whole mt: own genus %s(%d) own family %s(%d) | best %s'%(f(n['gen']),n['gen'][1],f(n['famb']),n['famb'][1],[(t[1][:24],t[2][:14],t[4]) for t in n['top'][:3]]))
