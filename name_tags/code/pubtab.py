import json,csv,sys
O=sys.argv[1]+'/'
def w(name,head,rows):
    with open(O+name,'w',encoding='utf8',newline='') as f: c=csv.writer(f); c.writerow(head); c.writerows(rows)
    print(name,len(rows))
W='reads per 1000 matching the genome: '
G=[
('GCA_982553065.1','Aeromicrobium fastidiosum (a soil bacterium)','Phylloscopus inornatus (yellow-browed warbler)',1214886456,'2026-05-01','45.4 of 106 barcode words are yellow-browed warbler, next species (its relatives) at most 2.2; 28.7 per 1000 of its words are found in its own raw reads, at most 5.1 in those of other birds; the sample is described as "Bird specimen"','species number of a bacterium on a bird sample',''),
('GCA_965260645.1','Thermoanaerobacter sp. NA1 (a heat-loving microbe)','Vitis berlandieri (a wild American grape)',501797946,'2026-09-09','sample label says Vitis berlandieri; pieces match grape at 95.7 to 99.5 % in BLAST','last digit of the species number lost: 2983818 became 298381',''),
('GCA_902459835.1','Sander lucioperca betanodavirus (a fish virus)','Sander lucioperca (zander)',899800000,'2019','58.8 of 187 barcode words are zander, next species (its American sister) 36.5; the description speaks of the fish','number of the virus instead of its host','in ENA; not in the NCBI genome list'),
('GCA_990208332.1','Penicillium janthinellum (a mold)','Dascyllus trimaculatus (threespot damselfish)',962803406,'2026-11-27',W+'damselfish 9.3, grouper 1.4, catfish 0.5; the assembly name itself says Dascyllus trimaculatus','last digit lost: 50790 became 5079',''),
('GCA_990208390.1','Pangasianodon gigas (Mekong giant catfish)','Cephalopholis argus (peacock grouper)',1070839049,'2026-11-27',W+'grouper 60.3, damselfish 0.4, catfish 0.5; the assembly name itself says Cephalopholis argus','last digit lost: 309930 became 30993',''),
('GCA_964271035.1','Prunus brigantina (Alpine apricot)','Phaeosaccion multiseriatum (a brown alga relative)',67144605,'2024-09-29','project title and assembly name are those of the alga; 6 large pieces have no match in BLAST, an apricot would match other Prunus','linked to a sample of an apricot',''),
('GCA_982191755.1','Otiorhynchus rugosostriatus (strawberry root weevil)','a moth, species not known',397500462,'2026-03-08','ribosome genes in the raw reads: 63 moth, 0 weevil; mitochondrion of a moth (nearest known Tachystola acroxantha, 96.7 %); 31 chromosomes, two other Otiorhynchus have 11 and 12','sample mix-up (the reads are moth too)','second copy: GCA_982191845.1')]
w('whole_genomes.csv',['genome','label','dna_says','letters','released','evidence','likely_reason','remark'],G)
B=[('GCA_977968035.1','Acrocephalus dumetorum','Mixornis gularis',38.5,4.2,''),('GCA_977968465.1','Cincloramphus mariae','Crypsirina temia',40.1,3.0,41.7),('GCA_977968725.1','Cyanoptila cyanomelana','Picus canus',44.4,1.2,''),('GCA_977968625.1','Riparia riparia','Calidris pugnax',38.9,1.2,''),('GCA_977969515.1','Setophaga occidentalis','Criniger calurus',23.0,6.9,30.2),('GCA_977966535.1','Glareola maldivarum','Phoenicurus phoenicurus',34.4,9.8,36.6),('GCA_977968595.1','Ficedula mugimaki','Cyanoptila cyanomelana',38.1,8.5,40.8),('GCA_977966525.1','Onychognathus morio','Passer diffusus','','','')]
w('crossed_birds.csv',['genome','label_of_genome','label_of_sample','genome_words_found_in_sample_reads_per_1000','best_other_run_per_1000','barcode_words_of_the_sample_species','verdict'],[b+(('genome belongs to the sample; the name on the genome is wrong') if b[3] else 'not decided',) for b in B])
T=json.load(open('ref/table.json',encoding='utf8')); o={'other family':0,'other genus':1,'same genus':2}; T.sort(key=lambda r:(o[r['level']],r['label'])); k=list(T[0].keys())
w('reference_shelf_other_genus_or_family.csv',k,[[r[x] for x in k] for r in T if r['level']!='same genus']); w('reference_shelf_same_genus.csv',k,[[r[x] for x in k] for r in T if r['level']=='same genus'])
J={r['acc'][:-2]:r for r in json.load(open('judge.json',encoding='utf8'))}
F='OZ513336 OZ511140 OZ256451 OZ239169 OZ588204 OZ556001 OZ478448 OZ558221 OZ502111 OZ220344 OZ555996 OZ502676 OZ321427 OZ280978 OZ416190 OZ181715 OZ556212 OZ555990 OZ482224 OZ476468 OZ591542 OZ076404 OZ320404'.split()
N='OX328115 OZ392010 OZ374031 OZ574783 OZ568386 OZ568443 OZ564943 OZ375833 OZ556057'.split(); S='OZ261190 OZ556067 OZ541334 OZ556145 OZ556007 OZ587266'.split()
own='the reads hold the named animal and not the filed one: looks like a mixed-up file'; whole='the reads hold the filed animal: looks like a mixed-up sample'; zero='the record\'s own comment names the right animal; the last digit of the species number is missing'
R={a:own for a in 'OZ220344 OZ478448 OZ476468 OZ502676 OZ392010 OZ591542 OZ181715 OZ558221'.split()}
R.update({a:whole for a in 'OZ416190 OX328115 OZ320404 OZ513336 OZ511140'.split()}); R.update({a:zero for a in 'OZ555996 OZ556212 OZ555990 OZ556001'.split()}); R['OX328115']+='; paper retracted for this reason on 4 December 2025, before this work'
Q={'OZ502676':'Leptidea (genus)','OZ181715':'Neoschrammeniella','OZ320404':'Sibopathes','OZ564943':'Gnorimoschema','OZ076404':'Orbicella (whole mitochondrion; the barcode alone also fits Mussa angulosa)','OZ541334':'Epinephelus fuscoguttatus'}
rows=[]
for l,L in (('other family',F),('other genus',N),('other species of the genus',S)):
    for a in L:
        r=J[a]; ti=r.get('top_id') or [[None]]; ow=r.get('own_id') or []; top=r.get('top') or (r.get('tops') or [['']])[0][0]
        rows.append([r['acc'],r['org'],r['fam'],l,Q.get(a,top),r.get('top_fam') or (r.get('tops') or [['','']])[0][1],r['n_own'],ow[0] if ow else '',ti[0][0],r['date'].replace('/','-'),R.get(a,'')])
w('mitochondria_of_genome_projects.csv',['record','label','label_family','level','dna_says','dna_family','own_species_barcodes','best_match_own_percent','best_match_other_percent','record_date','remark'],rows)
for r in rows: print(r[:9])
P=[('OZ502541.1','Salix phylicifolia (tea-leaved willow)','goldenrod (Solidago), same as OZ482166.1','chloroplast','the older run ERR14231570 holds goldenrod chloroplasts only; the willow run ERR14231569 is clean'),
('OZ123623.1','Samolus (brookweed)','walnut (Juglans)','chloroplast','library ERR12015728 holds 77 walnut and 454 brookweed chloroplast reads; ERR12015729 is clean'),
('OZ335701.1','Corylus avellana (hazel)','slender speedwell (Veronica filiformis)','chloroplast','5,373 hazel and 0 speedwell chloroplast reads in both runs: looks like a mixed-up file'),
('OZ278783.1','Armoracia rusticana (horseradish)','a plant close to Bryonia','chloroplast','52 bryony-like and 2 horseradish reads in ERR13698294; ERR13698296 is clean'),
('OZ581601.1','Calendula arvensis (field marigold)','a plant close to Erigeron','chloroplast','23 marigold reads and none of the other in ERR18022487'),
('LT727841.1','Populus tremula (aspen)','spruce (Picea)','chloroplast','also LT727860 and LT727874, all from 2017')]
w('plants.csv',['record','label','dna_says','part','remark'],P)
