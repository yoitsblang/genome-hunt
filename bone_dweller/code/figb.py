import json
from PIL import Image,ImageDraw,ImageFont
BG='#0b0d12'; INK='#f2f4f8'; MUT='#9aa3b2'; BL='#257de0'; OR='#f47230'; GR='#3a404c'
F=lambda s,b=False: ImageFont.truetype('FONTS/segoeui%s.ttf'%('b' if b else ''),s)
# 1 genomes
W,H=1800,1000; im=Image.new('RGB',(W,H),BG); d=ImageDraw.Draw(im)
d.text((40,26),"Three extinct birds, and the bacterium in their DNA",font=F(44,True),fill=INK)
d.text((40,88),'Mitochondrial genomes in GenBank, letter 1 on the left. The birds lived in New Zealand.',font=F(24),fill=MUT)
x=40
for c,t in((BL,'bird'),(OR,'bacterium (matched protein by protein)'),(GR,'letters that could not be read')):
    d.rectangle([x,138,x+24,158],fill=c); d.text((x+34,132),t,font=F(22),fill=INK); x+=60+int(d.textlength(t,font=F(22)))
a=Image.open('ph/duck.jpg').convert('RGB'); a=a.resize((int(a.width*700/a.height),700),Image.LANCZOS); im.paste(a,(W-40-a.width,190)); xr=W-40-a.width-50
c=json.load(open('cases.json'))
B=[("Finsch's duck",'Chenonetta finschi','PQ723595.1',[(15588,19288)],'3,700 letters of bacterium after the last bird gene'),("Scarlett's duck",'Malacorhynchus scarletti','PQ723602.1',[(13205,14564)],'1,360 letters of bacterium between two bird genes'),('North Island goose','Cnemiornis gracilis','PQ723619.1',[(15661,17343)],'1,680 letters of bacterium at the end')]
y=210; s=(xr-40)/19400
for n,l,acc,b,t in B:
    q=c[acc][1]; m=len(q); d.text((40,y),n,font=F(30,True),fill=INK); xx=40+d.textlength(n+'  ',font=F(30,True)); d.text((xx,y+7),f'{l}, {acc}, {m:,} letters',font=F(20),fill=MUT)
    for i in range(0,m,100):
        p=q[i:i+100].upper(); un=sum(ch not in 'ACGT' for ch in p)/len(p); mid=i+50
        col=OR if any(u<=mid<=v for u,v in b) else GR if un>.5 else BL
        d.rectangle([40+i*s,y+50,40+min(m,i+100)*s,y+112],fill=col)
    d.text((40,y+122),t,font=F(23),fill='#ffa676'); y+=226
d.text((40,H-62),"Drawing: Finsch's duck, H. Glyn Young, Simon J. Tonge and Julian P. Hume, CC BY-SA 3.0, via Wikimedia Commons.",font=F(17),fill=MUT); im.save('three_birds.jpg',quality=92)
# 2 map
W,H=1800,1330; im=Image.new('RGB',(W,H),BG); d=ImageDraw.Draw(im)
d.text((40,26),'Where the same bacterium turns up',font=F(44,True),fill=INK)
d.text((40,88),"Dig sites whose old DNA contains the bacterium of Finsch's duck: 31 sites, about 300 to 9,200 years old.",font=F(24),fill=MUT)
mx0,my0,mw,mh=40,140,W-80,780; la1,la0=78,-52; lo0,lo1=-135,190
def P(lo,la):
    if lo<lo0: lo+=360
    return mx0+(lo-lo0)/(lo1-lo0)*mw, my0+(la1-la)/(la1-la0)*mh
m=Image.new('RGB',(W,H),BG); md=ImageDraw.Draw(m)
for f in json.load(open('../slips/map/c_110m.geojson',encoding='utf8'))['features']:
    g=f['geometry']; ps=g['coordinates'] if g['type']=='MultiPolygon' else [g['coordinates']]
    for p in ps:
        for sh in (0,360):
            md.polygon([(mx0+(lo+sh-lo0)/(lo1-lo0)*mw,my0+(la1-la)/(la1-la0)*mh) for lo,la in p[0]],fill='#232833',outline='#3a404c')
im.paste(m.crop((mx0,my0,mx0+mw,my0+mh)),(mx0,my0)); d=ImageDraw.Draw(im)
S=json.load(open('sites.json',encoding='utf8'))
for n,la,lo,co,k,mxn,ages,sp,ma in S:
    if n.startswith('Gda'): lo=18.652 # the list says 16.652, a slip
    X,Y=P(float(lo),float(la)); d.ellipse([X-8,Y-8,X+8,Y+8],fill=OR,outline=BG,width=2)
def lab(X,Y,t,t2,dx,dy,anc='l'):
    f1,f2=F(22,True),F(19); w=max(d.textlength(t,font=f1),d.textlength(t2,font=f2)); x=X+dx if anc=='l' else X+dx-w
    d.line([X,Y,X+dx+(-6 if anc=='l' else 6),Y+dy+20],fill=MUT,width=2); d.text((x,Y+dy),t,font=f1,fill=INK); d.text((x,Y+dy+28),t2,font=f2,fill=MUT)
for lo,la in((171,-43.5),(166.2,55)):
    X,Y=P(lo,la); d.regular_polygon((X,Y,15),4,rotation=0,fill=BL,outline=INK)
X,Y=P(171,-43.5); lab(X,Y,"Finsch's duck",'extinct, New Zealand',-60,-40,'r')
X,Y=P(166.2,55); lab(X,Y,"Steller's sea cow",'extinct, ear bone from Bering Island',-70,50,'r')
X,Y=P(-97.46,17.49); lab(X,Y,'Teposcolula Yucundaa','Mexico, cemetery of about 1545',-10,60,'l')
X,Y=P(-109.8,37.5); lab(X,Y,'Boomerang Shelter','Utah, about 2,000 years',20,-75,'l')
X,Y=P(25.444,35.177); lab(X,Y,'Hagios Charalambos cave','Crete, 4,100 years',40,45,'l')
X,Y=P(33.76,48.91); lab(X,Y,'Dereivka','Ukraine, 4,200 years',60,0,'l')
X,Y=P(-8.2,54); lab(X,Y,'Kilteasheen','Ireland, 1,000 years',-60,-30,'r')
# bars
y=965; d.text((40,y),'Share of old samples that carry it',font=F(30,True),fill=INK); d.text((40,y+42),'"Carry" means at least 3 of 18 pieces of the bacterium, each with a fifth or more of its words.',font=F(20),fill=MUT); y+=86
R=[('Teeth and bones',43,195),('Dental plaque',1,163),('Old mud, ice and soil',1,207),('Old dung',0,30)]
x0=330; sc=1100/25
for n,a_,b_ in R:
    v=100*a_/b_; d.text((40,y),n,font=F(23),fill=INK); d.rounded_rectangle([x0,y+3,x0+max(3,v*sc),y+31],4,fill=OR); d.text((x0+max(3,v*sc)+14,y),f'{v:.0f} %' if v>=1 else f'{v:.1f} %' if v else '0',font=F(23,True),fill=INK); d.text((x0+max(3,v*sc)+100,y),f'{a_} of {b_} samples',font=F(21),fill=MUT); y+=44
d.text((40,H-62),"Sample list: AncientMetagenomeDir (SPAAM community). Search: Pebblescout (NCBI). Map: Natural Earth. The two blue squares are not from that list.",font=F(17),fill=MUT)
im.save('bone_map.png')
