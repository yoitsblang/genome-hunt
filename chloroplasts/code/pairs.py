import json,sys,glob,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from PIL import Image
OUT=sys.argv[1]; P=json.load(open('photos.json')); BG='#0b0d12'; Q=[('ashwagandha','jerusalem','Ashwagandha','Jerusalem cherry','100.0 %'),('catnip','basil','Catnip','Basil','99.9 %'),('pothos','calla','Pothos','Calla lily','99.6 %'),('cordweed','eelgrass','Sea lace, a brown alga','Eelgrass, a flowering plant','99.8 %')]
fig=plt.figure(figsize=(13,9.4),facecolor=BG)
def ph(k,x,y,lab,small,col):
    im=Image.open(glob.glob(f'ph/{k}.*')[0]).convert('RGB'); m=min(im.size); im=im.crop(((im.width-m)//2,(im.height-m)//2,(im.width+m)//2,(im.height+m)//2)).resize((600,600),Image.LANCZOS); a=fig.add_axes([x,y,.20,.2766]); a.imshow(im); a.set_xticks([]); a.set_yticks([]); [s.set_edgecolor(col) or s.set_linewidth(3) for s in a.spines.values()]
    fig.text(x+.10,y+.292,small,color='#aab2c5',ha='center',fontsize=11.5); fig.text(x+.10,y-.032,lab,color='white',ha='center',fontsize=13.5,weight='bold')
for i,(a,b,la,lb,p) in enumerate(Q):
    x=.03+.495*(i%2); y=.545 if i<2 else .125; ph(a,x,y,la,'name on the record','#7d869c'); ph(b,x+.245,y,lb,'DNA in the record','#f47230'); fig.text(x+.2225,y+.15,'→',color='#f47230',ha='center',va='center',fontsize=20); fig.text(x+.345,y-.06,'match '+p,color='#ffb48a',ha='center',fontsize=11.5)
fig.text(.5,.945,'The label says one plant, the DNA says another',color='white',ha='center',fontsize=23,weight='bold'); fig.text(.5,.908,'Four of the 51 official chloroplast genomes that belong to a different plant than their name',color='#c9cfdd',ha='center',fontsize=13)
c='; '.join(f"{n}: {P[k]['artist'].replace('Photo by ','') or '?'} ({P[k]['lic']})" for q in Q for k,n in ((q[0],q[2].split(',')[0]),(q[1],q[3].split(',')[0]))); h=c.split('; '); fig.text(.5,.006,'Photos, cropped, from Wikimedia Commons. '+'; '.join(h[:3])+';\n'+'; '.join(h[3:6])+';\n'+'; '.join(h[6:])+'. This picture: CC BY-SA 4.0.',color='#7d869c',ha='center',fontsize=9,linespacing=1.35)
fig.savefig(OUT+'/figures/wrong_plant.png',dpi=130,facecolor=BG); print(c)
