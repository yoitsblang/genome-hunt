import json
from PIL import Image,ImageDraw,ImageFont
J=json.load(open('ph/ph.json',encoding='utf8'))
BG='#0b0d12'; INK='#f2f4f8'; MUT='#9aa3b2'; BL='#257de0'; OR='#f47230'
F=lambda s,b=False: ImageFont.truetype('FONTS/segoeui%s.ttf'%('b' if b else ''),s)
P=[('Vampire snail','Colubraria',0,'conger eel, most likely its victim','Conger conger',1,'Colubraria reticulata, CVMW01'),
('Cicada fungus','Massospora cicadina',3,'17-year cicada, its only host group','Magicicada septendecim',2,'Massospora cicadina, QMCF01'),
('Hermit crab','Pagurus longicarpus',2,'snail fur that grows on its shell','Hydractinia symbiolongicarpus',1,'Pagurus longicarpus, JAOXOF01'),
('Sickener mushroom','Russula emetica',2,'fungus gnat, raised in mushrooms','Mycetophila',0,'Russula emetica, WHVC01'),
('Egg wasp','Trichogramma',2,'flour moth, eaten inside the egg','Ephestia kuehniella',0,'Trichogramma kaykai, JBNRRD01'),
('Sea slug','Ancula gibbosa',3,'Barentsia, tiny animals it grazes','Barentsia',0,'Ancula gibbosa, JAUEKV01')]
W,H=1800,1270; im=Image.new('RGB',(W,H),BG); d=ImageDraw.Draw(im)
d.text((40,26),'Last meals, hosts and lodgers',font=F(44,True),fill=INK); d.text((40,88),'Blue frame: whose genome it is. Orange frame: the other animal whose DNA is in the same file.',font=F(24),fill=MUT)
cw=(W-80-2*30)//3; pw=(cw-10)//2; ph=370; cr=[]
FX={}
def crop(f,w,h):
    a=Image.open(f).convert('RGB'); s=max(w/a.width,h/a.height); a=a.resize((int(a.width*s+.5),int(a.height*s+.5)),Image.LANCZOS); x=int((a.width-w)*FX.get(f.replace(chr(92),'/'),.5)); y=(a.height-h)//2; return a.crop((x,y,x+w,y+h))
FX={'ph/Magicicada_septendecim_2.jpg':.75,'ph/Conger_conger_1.jpg':.55,'ph/Massospora_cicadina_3.jpg':.5}
for k,(n1,s1,i1,n2,s2,i2,acc) in enumerate(P):
    x=40+(k%3)*(cw+30); y=140+(k//3)*525
    for q,(s,i,c) in enumerate(((s1,i1,BL),(s2,i2,OR))):
        o=[o for o in J[s] if o[0].endswith(f'_{i}.jpg')][0]; xx=x+q*(pw+10); im.paste(crop(o[0],pw,ph),(xx,y)); d.rectangle([xx,y,xx+pw-1,y+ph-1],outline=c,width=5); cr.append((o[4],o[2],o[1],o[3]))
    d.text((x,y+ph+12),n1,font=F(27,True),fill=INK); t='+ '+n2; f=F(24,True)
    while d.textlength(t,font=f)>cw: f=F(f.size-1,True)
    d.text((x,y+ph+50),t,font=f,fill='#ffa676'); d.text((x,y+ph+88),acc,font=F(20),fill=MUT)
by=[]; [by.append(c[1].split(',')[0].replace('(c) ','')) for c in cr if c[1].startswith('(c)') and c[1].split(',')[0].replace('(c) ','') not in by]
if any(not c[1].startswith('(c)') for c in cr): by.append('others who gave up their rights')
t='Photos: '+', '.join(by)+' via iNaturalist (CC0, CC BY, CC BY-SA). Photos show the species or a close relative, not the sampled animals.'; f=F(17); ln=''; yy=H-62
for w in t.split():
    if d.textlength(ln+' '+w,font=f)>W-80: d.text((40,yy),ln,font=f,fill=MUT); yy+=24; ln=w
    else: ln=(ln+' '+w).strip()
d.text((40,yy),ln,font=f,fill=MUT); im.save('last_meals.jpg',quality=90); json.dump(cr,open('photo_credits3.json','w'),ensure_ascii=False,indent=0)
