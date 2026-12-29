import json,numpy as np,glob; from chim import tax; from meta import info
N={x[0]:x for n in (1,2,3) for x in json.load(open(f'names_{n}.json'))}; X={a:tax(n) for a,n in N.items()}; S=json.load(open('short.json')); W={}
out=[]
for f in sorted(glob.glob('let/*.npz')):
    c=f.replace('\\','/').split('/')[-1][:-4]; z=np.load(f); O=z['O']; al=list(z['al']); me=X[c]
    for lev,k in (('family',2),('genus',1)):
        own=[i for i,a in enumerate(al) if X[a][k]==me[k]]; oth=[i for i,a in enumerate(al) if X[a][k]!=me[k]]
        if not oth or not own: continue
        o=O[own].max(0); best=None
        for i in oth:
            d=O[i]-o; sm=np.convolve(np.pad(d,2,mode='edge'),np.ones(5)/5,'valid'); si=np.convolve(np.pad(O[i],2,mode='edge'),np.ones(5)/5,'valid')
            fg=(sm>.02)&(si>.975); hm=(sm<-.01)
            # longest run of foreign (gaps up to 3 pieces allowed)
            runs=[];s=None;g=0
            for q in range(len(fg)):
                if fg[q]:
                    if s is None: s=q
                    e=q; g=0
                elif s is not None:
                    g+=1
                    if g>3 or hm[q]: runs.append((s,e)); s=None; g=0
            if s is not None: runs.append((s,e))
            runs=[r for r in runs if r[1]-r[0]>=4]; tot=sum(r[1]-r[0]+1 for r in runs)
            if tot and (best is None or tot>best[0]): best=(tot,i,runs,hm.sum(),float(np.median(d)))
        if best:
            tot,i,runs,h,md=best; n=O.shape[1]; idf=np.mean(np.concatenate([O[i][a:b+1] for a,b in runs])); ido=np.mean(np.concatenate([o[a:b+1] for a,b in runs])); rest=np.ones(n,bool); [rest.__setitem__(slice(a,b+1),False) for a,b in runs]
            out.append(dict(c=c,name=N[c][1],lev=lev,like=al[i],likename=N[al[i]][1],share=round(tot/n,2),home=round(h/n,2),idf=round(idf*100,2),ido=round(ido*100,2),rest_oth=round(O[i][rest].mean()*100,1) if rest.any() else None,rest_own=round(o[rest].mean()*100,1) if rest.any() else None,runs=[(a/2,(b+1)/2) for a,b in runs]))
            break
json.dump(out,open('judge.json','w'))
w=[x for x in out if x['home']<.06]; s=[x for x in out if x['home']>=.06]
print('STITCH-LIKE (parts of both)',len(s))
for x in sorted(s,key=lambda x:(x['lev'],-x['share'])): print(x['lev'],x['c'],x['name'],'~',x['like'],x['likename'],'| share',x['share'],'home',x['home'],'| in runs: other %s own %s | rest: other %s own %s |'%(x['idf'],x['ido'],x['rest_oth'],x['rest_own']),x['runs'][:7])
print('WHOLE',len(w))
for x in sorted(w,key=lambda x:(x['lev'],-x['share'])): print(x['lev'],x['c'],x['name'],'~',x['like'],x['likename'],'| share',x['share'],'home',x['home'],'| other %s own %s | rest %s %s'%(x['idf'],x['ido'],x['rest_oth'],x['rest_own']))
