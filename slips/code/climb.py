import json,re
S=json.load(open('base.json',encoding='utf8')); bad=re.compile(r'\bsp\.|Candidatus|uncultured|bacterium|\d{3}|phage|CAG|endosymb'); nat=lambda s:[(0,int(x),'') if x.isdigit() else (1,0,x) for x in re.split(r'(\d+)',s) if x]
Z=[]
for c in S:
    r=c['rows']
    if c['mention']>0.4 or not r: continue
    nm=c['names']; g=sum(not bad.search(n) for n in nm)/len(nm)
    if g<0.4: continue
    if re.match(r'Metagenome-assembled|BioSample entry|Binned|GCA_|metagenome-ass|MAG ',r[0][3]) : continue
    best=0
    for key in (lambda x:(len(x[0]),x[0]),lambda x:nat(x[3]),lambda x:nat(x[4])):
        s=sorted(r,key=key); k=m=1
        for a,b in zip(s,s[1:]): k=k+1 if b[1]==a[1]+1 else 1; m=max(m,k)
        best=max(best,m)
    c['climb']=best; c['good']=round(g,2)
    if best>=max(3,0.6*min(c['kinds'],60)): Z.append(c)
Z.sort(key=lambda c:(c['ar'],c['day'])); json.dump(Z,open('climb.json','w',encoding='utf8'),ensure_ascii=False); print(len(Z))
for c in Z:
    r=c['rows']; print('NED'[c['ar']],c['day'],'k',c['kinds'],'n',c['n'],'cl',c['climb'],'g',c['gen'],'m',c['mention'],c['t0'],c['t1'],'x%d'%c['nbig'],r[0][0],r[0][5][:10],'|',' / '.join(x[:17] for x in c['names'][:3]),'|',r[0][3][:24],'|',r[-1][3][:20],'|',r[0][4][:10])
