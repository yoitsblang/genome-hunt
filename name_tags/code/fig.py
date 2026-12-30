from PIL import Image,ImageDraw,ImageFont
import json,math
J=json.load(open('ph/ph.json',encoding='utf8')); BG=(11,13,18); F=lambda s,b=False:ImageFont.truetype('FONTS/'+('segoeuib.ttf' if b else 'segoeui.ttf'),s)
W,H=330,248; used=[]
def tile(txt):
    im=Image.new('RGB',(W,H),(24,28,38)); d=ImageDraw.Draw(im); y=H/2-len(txt)*17
    for t in txt: d.text((W/2,y+14),t,font=F(23),fill=(190,196,210),anchor='mm'); y+=34
    return im
def photo(k,i,fit=False):
    f='ph/%s_%d.jpg'%(k.replace(' ','_'),i); im=Image.open(f).convert('RGB'); o=next(x for x in J[k] if x[0]==f); used.append((k,o))
    if fit:
        s=min(W/im.width,H/im.height); im=im.resize((round(im.width*s),round(im.height*s)),Image.LANCZOS); c=Image.new('RGB',(W,H),(24,28,38)); c.paste(im,((W-im.width)//2,(H-im.height)//2)); return c
    s=max(W/im.width,H/im.height); im=im.resize((math.ceil(im.width*s),math.ceil(im.height*s)),Image.LANCZOS); x=(im.width-W)//2; y=(im.height-H)//2; return im.crop((x,y,x+W,y+H))
def sheet(rows,title,sub,out,cols=2):
    n=math.ceil(len(rows)/cols); cw=2*W+74; X=36; top=150; rh=H+92; im=Image.new('RGB',(cols*cw+(cols+1)*X,top+n*rh+18),BG); d=ImageDraw.Draw(im)
    d.text((X,24),title,font=F(38,True),fill=(255,255,255)); d.text((X,78),sub,font=F(23),fill=(190,196,210))
    for c in range(cols):
        x=X+c*(cw+X); d.text((x,118),'The label says',font=F(21,True),fill=(244,114,48)); d.text((x+W+74,118),'The DNA says',font=F(21,True),fill=(0,184,148))
    for m,(a,ta,b,tb) in enumerate(rows):
        x=X+(m%cols)*(cw+X); y=top+(m//cols)*rh
        for q,(p,t) in enumerate(((a,ta),(b,tb))):
            xx=x+q*(W+74); im.paste(p,(xx,y)); d.rectangle((xx,y,xx+W-1,y+H-1),outline=(244,114,48) if q==0 else (0,184,148),width=2); d.text((xx,y+H+6),t[0],font=F(23,True),fill=(255,255,255))
            if len(t)>1: d.text((xx,y+H+38),t[1],font=F(18),fill=(170,178,195))
        cx=x+W+37; cy=y+H/2; d.line((cx-20,cy,cx+14,cy),fill=(230,234,242),width=5); d.polygon([(cx+24,cy),(cx+8,cy-12),(cx+8,cy+12)],fill=(230,234,242))
    im.save(out,quality=92); print(out,im.size)
P=photo
sheet([(P('Idea leuconoe',0),('Paper kite butterfly',),P('Danaus chrysippus',0,True),('Plain tiger',)),
 (P('Tapirus bairdii',2),("Baird's tapir",),P('Tapirus terrestris',0),('Lowland tapir',)),
 (P('Hemipenthes',0),('A bee fly','a relative is shown'),P('Cryptocercus',1),('A wood-eating cockroach','a relative is shown')),
 (P('Pipistrellus pipistrellus',0),('Common pipistrelle',),P('Hypsugo savii',2),("Savi's pipistrelle",)),
 (P('Echis carinatus',0,True),('Saw-scaled viper',),P('Vipera berus',1,True),('Common adder',)),
 (P('Libellula quadrimaculata',2),('Four-spotted chaser',),P('Libellula depressa',0),('Broad-bodied chaser',)),
 (P('Fukomys damarensis',0),('Damaraland mole-rat',),P('Heterocephalus glaber',2),('Naked mole-rat',)),
 (P('Negaprion brevirostris',0),('Lemon shark',),P('Carcharhinus acronotus',0),('Blacknose shark',))],
 'Wrong animals on the reference shelf',"8 examples from NCBI's reference collection of animal mitochondria, live on 29 December 2026",'pub/shelf.jpg')
sheet([(tile(['A soil bacterium','(no photo)']),('Aeromicrobium fastidiosum',),P('Phylloscopus inornatus',1),('Yellow-browed warbler',)),
 (tile(['A heat-loving microbe','(no photo)']),('Thermoanaerobacter',),P('Vitis berlandieri',2),('A wild American grape',)),
 (P('Penicillium',1),('A blue mold','a relative is shown'),P('Dascyllus trimaculatus',1),('Threespot damselfish',)),
 (tile(['A fish virus','(no photo)']),('Betanodavirus',),P('Sander lucioperca',2),('Zander, the fish itself',)),
 (P('Prunus brigantina',3),('Alpine apricot tree',),tile(['A brown alga relative','(no photo)']),('Phaeosaccion',)),
 (P('Otiorhynchus rugosostriatus',0),('Strawberry root weevil','a wingless beetle'),P('Tachystola acroxantha',2),('A small moth','closest known relative shown')),
 (P('Riparia riparia',1),('Sand martin',),P('Calidris pugnax',2),('Ruff, a wader',)),
 (P('Glareola maldivarum',2,True),('Oriental pratincole',),P('Phoenicurus phoenicurus',0),('Common redstart',)),
 (P('Cyanoptila cyanomelana',2,True),('Blue-and-white flycatcher',),P('Picus canus',1),('Grey-headed woodpecker',)),
 (P('Ficedula mugimaki',0),('Mugimaki flycatcher',),P('Cyanoptila cyanomelana',2,True),('Blue-and-white flycatcher',))],
 'Whole genomes under a wrong name','10 examples from the public DNA archives, live on 29 December 2026','pub/giants.jpg')
s={}; 
for k,o in used: s[o[3]]=(k,o)
json.dump([dict(taxon=o[4],credit=o[2],licence=o[1],link=o[3]) for k,o in s.values()],open('pub/photo_credits.json','w',encoding='utf8'),ensure_ascii=False,indent=0); print(len(s),{o[1] for k,o in s.values()})
