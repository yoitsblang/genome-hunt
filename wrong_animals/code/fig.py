import json
from PIL import Image,ImageDraw,ImageFont
J=json.load(open('ph/ph.json',encoding='utf8')); C=json.load(open('cov.json')); L={x['acc']:x for x in json.load(open('wrong2.json'))}
BG='#0b0d12'; INK='#f2f4f8'; MUT='#9aa3b2'; BL='#257de0'; OR='#f47230'; GR='#3a404c'
F=lambda s,b=False: ImageFont.truetype('FONTS/segoeui%s.ttf'%('b' if b else ''),s)
# photo pairs
P=[('Egyptian goose','Alopochen aegyptiaca',2,'a coot','Fulica atra',2,'OZ256451.1'),('Little egret','Egretta garzetta',2,'a bulbul, a garden songbird','Pycnonotus sinensis',0,'OR757053.1'),('Orange-headed thrush','Geokichla citrina',1,'a snipe','Gallinago gallinago',0,'OZ502111.1'),('Bee fly','Hemipenthes',3,'a wood roach','Cryptocercus',1,'NC_058310.1'),
('Dung fly','Scathophaga stercoraria',0,'a skin fly of small mammals','Oestromyia leporina',2,'OR039275.1'),('Capuchin monkey','Sapajus apella',0,'one sixth dog','Canis familiaris',1,'JN380205.1'),('Scops owl','Otus bakkamoena',2,'nearly half little tern','Sternula albifrons',1,'NC_028163.1'),('Grasshopper','Gastrimargus marmoratus',3,'half praying mantis','Mantis religiosa',2,'EU527334.1')]
W,H=1800,1180; im=Image.new('RGB',(W,H),BG); d=ImageDraw.Draw(im); d.text((40,26),'The name on the record, and what the DNA is',font=F(44,True),fill=INK); d.text((40,86),'Eight of 89 animal genomes in the public library that carry another animal\'s DNA. Blue frame: the name. Orange frame: the DNA.',font=F(24),fill=MUT)
cw=(W-80-3*24)//4; pw=(cw-10)//2; ph=330
FX={'ph/Canis_familiaris_1.jpg':.40,'ph/Scathophaga_stercoraria_0.jpg':.45,'ph/Gastrimargus_marmoratus_3.jpg':.5}
def crop(f,w,h):
    a=Image.open(f).convert('RGB'); s=max(w/a.width,h/a.height); a=a.resize((int(a.width*s+.5),int(a.height*s+.5)),Image.LANCZOS); x=int((a.width-w)*FX.get(f.replace(chr(92),'/'),.5)); y=(a.height-h)//2; return a.crop((x,y,x+w,y+h))
cr=[]
for k,(n1,s1,i1,n2,s2,i2,acc) in enumerate(P):
    x=40+(k%4)*(cw+24); y=140+(k//4)*480
    for q,(s,i,c) in enumerate(((s1,i1,BL),(s2,i2,OR))):
        o=[o for o in J[s] if o[0].endswith(f'_{i}.jpg')][0]; xx=x+q*(pw+10); im.paste(crop(o[0],pw,ph),(xx,y)); d.rectangle([xx,y,xx+pw-1,y+ph-1],outline=c,width=5); cr.append((s if o[4]==s else o[4],o[2],o[1],o[3]))
    d.text((x,y+ph+12),'Name: '+n1,font=F(25,True),fill=INK); 
    t='DNA: '+n2; f=F(25,True)
    while d.textlength(t,font=f)>cw: f=F(f.size-1,True)
    d.text((x,y+ph+48),t,font=f,fill='#ffa676'); d.text((x,y+ph+86),acc,font=F(20),fill=MUT)
by=[]; [by.append(c[1].split(',')[0].replace('(c) ','')) for c in cr if c[1].startswith('(c)') and c[1].split(',')[0].replace('(c) ','') not in by]; by.append('others who gave up their rights')
t='Photos: '+', '.join(by)+' via iNaturalist (CC0, CC BY, CC BY-SA). Photos show the species or a close relative, not the sampled animals.'; f=F(17); wds=t.split(); ln=''; yy=H-62
for w in wds:
    if d.textlength(ln+' '+w,font=f)>W-80: d.text((40,yy),ln,font=f,fill=MUT); yy+=24; ln=w
    else: ln=(ln+' '+w).strip()
d.text((40,yy),ln,font=f,fill=MUT); im.save('wrong_animals.jpg',quality=90); json.dump(cr,open('photo_credits.json','w'),ensure_ascii=False,indent=0)
# maps
K=[('EU527334.1','Grasshopper','praying mantis'),('NC_028163.1','Scops owl','little tern'),('NC_029344.1','Saxaul sparrow','a bunting'),('AP006024.1','Greater weever (fish)','a sandperch'),('NC_024108.1','Sixline soapfish','a monkfish'),('JN380205.1','Capuchin monkey','dog'),('NC_024574.1','A gudgeon (fish)','a catfish'),('NC_016672.1','Silver sillago (fish)','bigeye trevally'),('NC_012888.1','A plant bug','a shore bug'),('CM037087.1','A parasitic wasp','its victim, the soybean aphid')]
W,H=1800,1010; im=Image.new('RGB',(W,H),BG); d=ImageDraw.Draw(im); d.text((40,26),'Two animals in one genome',font=F(44,True),fill=INK)
x=40
d.text((40,88),'Ten mitochondrial genomes from the public library, letter 1 on the left. Each stripe is 100 letters.',font=F(24),fill=MUT)
y=132
for c,t in((BL,'found in the animal on the label'),(OR,'found in the other animal'),(GR,'found in neither set of records')):
    d.rectangle([x,y+6,x+24,y+26],fill=c); d.text((x+34,y),t,font=F(22),fill=INK); x+=60+int(d.textlength(t,font=F(22)))
y=190; x0=520; x1=W-40
for a,n,o in K:
    c=C[a]; p,q=c['prof'],c['p2']; m=len(p); s=(x1-x0)/max(len(C[k[0]]['prof']) for k in K)
    d.text((40,y),n,font=F(25,True),fill=INK); d.text((40,y+32),'+ '+o,font=F(23),fill='#ffa676')
    for i in range(m):
        col=OR if p[i]>=.4 and p[i]>q[i] else BL if q[i]>=.4 else GR
        d.rectangle([x0+i*s,y+4,x0+(i+1)*s-1,y+54],fill=col)
    d.text((x1-d.textlength(a,font=F(16)),y+57),a,font=F(16),fill=MUT); y+=80
im.save('stitched_animals.png'); print(im.size,[(k[0],C[k[0]]['nown'],round(C[k[0]]['for_'],2)) for k in K])
