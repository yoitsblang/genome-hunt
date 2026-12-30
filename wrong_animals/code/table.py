import json,re,csv,collections
L=json.load(open('wrong2.json')); C=json.load(open('cov.json')); D=json.load(open('gbk.json')); cite=json.load(open('cite.json'))
EX={'Cobitis ruppelli':'old name of the same fish','Eozubovskya planicaudata':'close relatives, family border unclear','Xiangelilacris zhongdianensis':'close relatives, family border unclear','Paralichthyidae sp. voucher':'family border moved','Lucanidae sp. MJTNT-2012':'name is right, family list odd','Conchoderma hunteri':'cannot tell which side is wrong','Dermogenys pusilla':'three separate records agree','Nothybus sumatranus':'no relative to compare with','Serranidae sp. JL-2015':'not named to species','Dictyosoma temminckii':'the original of Dictyosoma burgeri NC_053709'}
S21='Sangster & Luksenburg 2021'
KN={'Larus vegae':S21,'Passer ammodendri':S21,'Otus bakkamoena':S21,'Pseudopodoces humilis':S21,'Motacilla lugens':S21,'Erpobdella octoculata':'leech papers of 2016 and 2024','Semisulcospira libertina':'snail paper of 2024'}
G=collections.OrderedDict()
for x in sorted(L,key=lambda x:(x['cl'],x['ord'],x['sp'],not x['acc'].startswith('NC_'))):
    if x['unv'] or x['sp'] in EX: continue
    G.setdefault((x['sp'],x['is_']),[]).append(x)
rows=[]
for (sp,o),v in G.items():
    x=max(v,key=lambda x:(x['acc'].startswith('NC_'),x['len'])); c=C[x['acc']]; f=c['for_']
    whole=(len(x['d'])==2 and f>=.8 and sp!='Aphelinus certus') or f>=.93
    dt=(re.search(r'LOCUS.*?(\d\d-[A-Z]{3}-\d{4})',D.get(x['acc'],'')) or [0,''])[1]; ref=[y['acc'] for y in v if y['acc'].startswith('NC_')]
    rows.append(dict(record=x['acc'],same_sequence=' '.join(y['acc'] for y in v if y is not x),name_in_genbank=re.sub(r' (isolate|voucher|sp\. isolate)$','',sp),family=x['fam'],group=x['cl'],dna_is=o,dna_family=x['ifam'],dna_group=x['icl'],compared_with=x['is_acc'],cox1_differences_of_400=x['d'].get('c',[''])[0],cytb_differences_of_400=x['d'].get('b',[''])[0],share_of_other_animal=round(f,2),kind='whole' if whole else 'stitched',reference_record='yes' if ref else 'no',record_date=dt,noted_before=KN.get(sp,''),papers_naming_the_number=cite.get(sp+'|'+o,'')))
print(len(rows),collections.Counter(r['kind'] for r in rows),'reference',sum(r['reference_record']=='yes' for r in rows),'known',sum(bool(r['noted_before']) for r in rows),'other class',sum(r['group']!=r['dna_group'] for r in rows),'other order?')
print(collections.Counter(r['group'] for r in rows)); print('papers',sum(r['papers_naming_the_number'] or 0 for r in rows),sum((r['papers_naming_the_number'] or 0)>0 for r in rows))
w=csv.DictWriter(open('wrong_animals.csv','w',newline='\n',encoding='utf8'),rows[0].keys()); w.writeheader(); w.writerows(rows); json.dump(rows,open('rows.json','w'))
un=[x for x in L if x['unv']]; print('marked by GenBank already',len(un),len({x['sp'] for x in un}))
for r in rows:
    if r['kind']=='stitched' : print(r['record'],r['name_in_genbank'],'=',r['dna_is'],r['share_of_other_animal'],r['noted_before'])
