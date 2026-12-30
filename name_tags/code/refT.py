import json,csv,re,collections,urllib.request,time,pickle
K=json.load(open('ref/k2.json')); K2=json.load(open('ref/kr2b.json')); kn=json.load(open('ref/known.json')); B=json.load(open('ref/bc.json')); R={r['acc']:r for r in json.load(open('ref/ref.json'))}
par,rank,*_r=pickle.load(open('size/tax/names.pkl','rb')); sci=_r[1]
def up(t,w):
    t=int(t)
    for _ in range(60):
        if rank.get(t)==w: return sci.get(t)
        p=par.get(t)
        if p in (None,t,1): return None
        t=p
sp2=lambda x:' '.join(x.replace('cf. ','').replace('aff. ','').split()[:2]); bat=lambda ac: re.match(r'[A-Z]+_?\d{0,3}',ac)[0]
SKIP={'NC_047410.1':'own and other genome are the same: the two species share mitochondria','NC_062787.1':'own genome matches','NC_037847.1':'own genome matches','NC_029409.1':'own genome matches: the few foreign barcodes are wrong','NC_082958.1':'same species under an old genus name','NC_024424.1':'the barcodes are wrong, not the reference (insect hosts filed as their fungus)','NC_030323.1':'mixed: own record matches too','NC_034337.1':'other records of the same name match too','NC_064392.1':'','NC_070292.1':'','NC_064532.1':'','NC_064531.1':''}
rows=[]; drop=collections.Counter()
for x in K+K2:
    a=x['acc']; 
    if ' x ' in x['org']: drop['hybrid']+=1; continue
    if a in SKIP: drop['by hand']+=1; continue
    h=[t for t in B['HIT'].get(a,[]) if t[0]>=.7 and sp2(t[3])==sp2(x['oth'])]; near=len(h); nb=len({bat(t[4]) for t in h}); own=B['OWN'].get(a,[]); ownm=sum(t[0]>=.5 for t in own); nown=B['nown'].get(a,0)
    og=x['own_g'][0][0] if x['own_g'] else None; tg=x['oth_g'][0][0] if x['oth_g'] else None; wo,wt,nw=x.get('win_own'),x.get('win_oth'),x.get('nwin')
    ng=len({t[1].split('.')[0] for t in x['oth_g'] if t[0]>=.5 and not t[1].startswith('NC_')})
    indep=(near>=3 and nb>=2) or ng>=2
    if og is not None and wo is not None and wo>=2 and wt>=1 and og>=.3: cat='stitched'
    elif og is not None and og>=.6 and (tg or 0)<og: cat='stitched'
    elif tg is not None and tg>=.4 and (og is None or tg>og+.15): cat='whole'
    elif x.get('firm4') and tg is None: cat='barcode'
    elif og is not None and og<.4 and near>=3 and nb>=2 and (tg is None or tg<.4): cat='barcode'
    else: drop[x['lvl']]+=1; continue
    CHIM={'NC_028163.1','NC_029344.1'}   # stitched according to Sangster & Luksenburg 2021
    if a in CHIM: cat='stitched'
    f1,f2=up(R[a]['taxid'],'family'),x['fam']; g=sp2(x['oth']).split()[0]==x['org'].split()[0]
    lvl='same genus' if g else ('other genus' if f1==f2 else 'other family')
    ownok=(nown>=3 and ownm/min(nown,60)<=.2) or (og is not None and og<.45)
    firm=indep and (ownok or (lvl=='other family') ) and cat!='barcode' or (cat=='barcode' and x.get('firm4'))
    rows.append(dict(reference=a,source=x['src'],label=x['org'],label_family=f1,dna_says=x['oth'],dna_family=f2,level=lvl,kind=cat,grade='firm' if firm else 'likely',own_barcodes=nown,own_match=ownm,other_barcodes_near=near,best_genome_own=og,best_genome_other=tg,genome_other_acc=x['oth_g'][0][1] if x['oth_g'] else '',windows_own=wo,windows_other=wt,windows=nw,questioned_before=(' ; '.join(f'{p} ({y})' for y,p,t,w in kn.get(a,[])[:2]))))
print(len(rows),collections.Counter((r['level'],r['kind'],r['grade']) for r in rows)); print(drop)
rows.sort(key=lambda r:(['other family','other genus','same genus'].index(r['level']),r['kind'],r['label'])); json.dump(rows,open('ref/table.json','w'),indent=0,ensure_ascii=False)
for r in rows:
    if r['level']!='same genus': print(r['level'][6:9],r['kind'][:5],r['grade'][:4],r['reference'],r['label'][:34],'->',r['dna_says'],'|',r['own_barcodes'],r['own_match'],r['other_barcodes_near'],'|',r['best_genome_own'],r['best_genome_other'],r['windows_own'],r['windows_other'],r['windows'],'|',r['questioned_before'][:20])
