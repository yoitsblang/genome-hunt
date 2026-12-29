import json,csv,re,numpy as np,sys; from fast import ident,Genome
OUT=sys.argv[1]; rd=lambda a:open(f'gb/{a}.fa').read().split('\n',1)[1].replace('\n','').upper()
M={m['g']:m for m in json.load(open('micro3.json'))}; S={}; 
for x in json.load(open('second.json')): S.setdefault(x['c'],[]).append(x)
N={x[0]:x for n in (1,2,3) for x in json.load(open(f'names_{n}.json'))}
CN={'NC_046827.1':('Shasta daisy','hollyhock'),'NC_069066.1':('Roridula, a sticky bush','Grubbia, a South African shrub'),'NC_084257.1':('golden bladderwort','thale cress'),'NC_024560.1':('Paris verticillata, a woodland herb','lily'),'NC_037903.1':('mayapple','oak'),'NC_040935.1':('jojoba',"hare's ear"),'NC_041279.1':('sea lavender','Hanguana, a tropical herb'),'NC_042719.1':('white mangrove','guava'),'NC_028349.1':("Rehder's hop-hornbeam",'Eutrema, a mustard relative'),'NC_034295.1':('hop-hornbeam','walnut'),'NC_046854.1':('Oeder\'s lousewort','rose family'),'NC_032721.1':('Siberian elm','melon'),'NC_053700.1':('St Paul\'s wort','Chinese knotweed'),'NC_053375.1':('Salvia cavaleriei, a sage','whitlow-grass'),'NC_045041.1':('eyebright','rhubarb'),'NC_034910.1':('Tiantai hornbeam','walnut'),'NC_012224.1':('physic nut','cotton'),'NC_049025.1':('bush lily','Trillium'),'NC_060552.1':('gentian','grass of Parnassus'),'NC_060408.1':('cup plant','cockscomb'),'NC_028429.1':("Solomon's seal",'Easter lily'),'NC_031445.1':('white forsythia','tobacco'),'NC_080315.1':('Mainling poplar','wheat')}
s=rd('NC_037903.1'); sec=open('sec/Podophyllum_peltatum.fa').read(); q=re.sub(r'\s','',sec.split('>PV192923.1')[1].split('>')[0].split('\n',1)[1]).upper(); a=ident(s,Genome(q)); b=ident(s,Genome(rd('NC_081467.1'))); f=b>a+.004; r=[]; st=None
for i in range(len(f)+1):
    v=i<len(f) and f[i]
    if v and st is None: st=i
    if not v and st is not None: r.append((st*500,i*500,round(float(b[st:i].mean())*100,1),round(float(a[st:i].mean())*100,1))); st=None
print('mayapple runs',r)
json.dump(r,open('mayapple.json','w')); R=[]
for c,(h,d) in CN.items():
    m=M[c]; xs=S[c]
    pcs=[(x['a'],x['b'],x['donid'],x) for x in xs]
    if c=='NC_028349.1': pcs=[(m['A'],m['B'],m['don'][0][2],xs[0])]
    if c=='NC_037903.1': pcs=[(89000,109500,99.8,xs[0]),(134000,155000,99.8,xs[0])]
    for k,(A,B,di,x) in enumerate(pcs):
        o=x['others'] if c!='NC_034910.1' else []; rel=m['rel'][0]; don=max(m['don'],key=lambda z:z[2]); di=max(di,don[2]) if k==0 and c!='NC_037903.1' else di
        R.append(dict(refseq=c,genbank=N[c][4],labelled=N[c][1],common_name=h,genome_length=N[c][3],piece_start=A+1,piece_end=B,piece_length=B-A,piece_matches=don[0] if c!='NC_037903.1' else N['NC_081467.1'][1],piece_matches_common=d,piece_identity_pct=di,nearest_relative=rel[0] if k==0 else '',relative_inside_pct=rel[1] if k==0 else '',relative_left_pct=rel[2] if k==0 else '',relative_right_pct=rel[3] if k==0 else '',independent_genomes_same_species=len(o),highest_identity_of_piece_in_them_pct=max([z[3] for z in o]) if o else ''))
R.sort(key=lambda x:-x['piece_length']); json.dump(R,open('stitched.json','w'))
w=csv.DictWriter(open(OUT+'/data/stitched.csv','w',newline='',encoding='utf-8'),R[0].keys()); w.writeheader(); w.writerows(R)
for x in R: print(x['refseq'],x['common_name'],'<-',x['piece_matches_common'],x['piece_length'],x['piece_identity_pct'],'| rel',x['nearest_relative'],x['relative_inside_pct'],x['relative_left_pct'],x['relative_right_pct'],'| others',x['independent_genomes_same_species'],x['highest_identity_of_piece_in_them_pct'])
print(len(set(x['refseq'] for x in R)),sum({x['refseq']:x['independent_genomes_same_species'] for x in R}.values()),sum(1 for v in {x['refseq']:x['independent_genomes_same_species'] for x in R}.values() if v))
