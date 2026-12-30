import json,collections
B=json.load(open('ref/bc.json')); R={r['acc']:r for r in json.load(open('ref/ref.json'))}
sp2=lambda x:' '.join(x.replace('cf. ','').replace('aff. ','').split()[:2]); out=[]; ntest=0
for a,r in R.items():
    own=B['OWN'].get(a,[]); hit=B['HIT'].get(a,[]); n=B['nown'].get(a,0)
    if n>=2: ntest+=1
    if n<2 or not hit: continue
    best=own[0][0]; f=[h for h in hit if h[0]>=.7 and sp2(h[3])!=sp2(r['org'])]
    if best<.5 and len(f)>=2:
        c=collections.Counter((h[1],h[2],sp2(h[3])) for h in f); (fam,gen,sp),k=c.most_common(1)[0]
        lvl='genus same' if gen==r['org'].split()[0] else ('family same' if fam in r['lin'] else 'OTHER FAMILY')
        out.append((lvl,a,r['org'],n,best,sp,fam,k,f[0][0],r['com'][90:180]))
print('tested',ntest,'flag',len(out),collections.Counter(o[0] for o in out))
json.dump(out,open('ref/flag.json','w'))
for o in sorted(out):
    if o[0]!='genus same': print(o[0][:12],o[1],'|',o[2],'| own %d best %.2f |'%(o[3],o[4]),o[5],o[6],'n=%d %.2f'%(o[7],o[8]))
