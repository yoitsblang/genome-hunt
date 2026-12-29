import json; from chim import tax
N={x[0]:x for n in (1,2,3) for x in json.load(open(f'names_{n}.json'))}; J={x['c']:x for x in json.load(open('judge.json'))}; V=json.load(open('verdict.json')); B={r['c']:r for l in('family','genus') for r in json.load(open(f'barcode_{l}.json'))}
right={'NC_036804.1','NC_036014.1','NC_086577.1','NC_041293.1','NC_067857.1','NC_049017.1','NC_058297.1','NC_058296.1','NC_068043.1','NC_068044.1','NC_058294.1','NC_041414.1','NC_046483.1','NC_026036.1','NC_016433.2','NC_039728.1','NC_081971.1'}
pre={'Adenophora triphylla','Berchemia lineata','Cinnamomum longipetiolatum','Corydalis bungeana','Cyclamen persicum','Cypripedium macranthos','Dendrobium trigonopus','Elymus antiquus','Eugenia brasiliensis','Gynochthodes nanlingensis','Heritiera elata','Ipomoea setifera','Lagerstroemia villosa','Microtropis biflora','Ostericum grosseserratum','Pedicularis cheilanthifolia','Pilea penninervis','Sinocarum schizopetalum','Tongoloa zhongdianensis','Zephyranthes bifida','Bauhinia binata'}
out=[]
for c,x in J.items():
    if c in right or x['share']<.3 and c not in('NC_059880.1',): continue
    if x['lev']=='family' and (x['home']<.06 or c=='NC_059880.1'): kind='family'
    elif x['lev']=='genus' and x['home']<.06:
        v=B.get(c,{}).get('v',[]); m=[q[0] for q in v if q[2]=='matK' and q[0]>0]; b=[q[0] for q in v if q[2]=='rbcL' and q[0]>0]
        if (m and max(m)<=97.5) or (not m and b and max(b)<=98.6): kind='genus'
        else: continue
    else: continue
    v=B.get(c,{}).get('v',[]); m=[q[0] for q in v if q[2]=='matK' and q[0]>0]; b=[q[0] for q in v if q[2]=='rbcL' and q[0]>0]; sp=tax(N[c])[0]
    out.append(dict(c=c,orig=N[c][4],name=N[c][1],fam=tax(N[c])[2],like=x['likename'],likefam=tax(N[x['like']])[2],idf=x['idf'],ido=x['ido'],kind=kind,matK=(len(m),max(m) if m else None),rbcL=(len(b),max(b) if b else None),pre=sp in pre))
json.dump(out,open('wrong_final.json','w'),ensure_ascii=False); print(len(out),'family',sum(o['kind']=='family' for o in out),'known from the preprint',sum(o['pre'] for o in out))
for o in out: print(o['kind'],o['c'],o['name'],o['fam'],'=>',o['like'],o['likefam'],o['idf'],'own',o['ido'],'matK',o['matK'],'rbcL',o['rbcL'],'PRE' if o['pre'] else '')
