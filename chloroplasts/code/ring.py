import numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, json,sys,glob; from PIL import Image,ImageDraw; from fast import ident,Genome
OUT=sys.argv[1]; rd=lambda a:open(f'gb/{a}.fa').read().split('\n',1)[1].replace('\n','').upper()
s=rd('NC_046827.1'); a=ident(s,Genome(rd('NC_047461.1'))); b=ident(s,Genome(rd('NC_053839.1'))); n=len(a); BG='#0b0d12'; D='#f3efe2'; H='#d6409f'
fig=plt.figure(figsize=(12,7.2),facecolor=BG); ax=fig.add_axes([.29,.09,.42,.70],polar=True,facecolor=BG); ax.set_theta_zero_location('N'); ax.set_theta_direction(-1)
th=(np.arange(n)+.5)/n*2*np.pi; w=2*np.pi/n
win=b>a+.004; k=0
while k<n:
    e=k
    while e<n and win[e]==win[k]: e+=1
    if e-k>=2 or not win[k]: ax.bar((k+e)/2*w,.30,width=(e-k)*w,bottom=1.0,color=H if win[k] else D,lw=0)
    print(k*500,e*500,'hollyhock' if win[k] else 'daisy'); k=e
g=lambda v:.35+.55*np.clip((v-.5)/.5,0,1)
t2=np.append(th,th[0]+2*np.pi); ax.plot(t2,np.append(g(a),g(a)[0]),color=D,lw=1.6); ax.plot(t2,np.append(g(b),g(b)[0]),color=H,lw=1.6,alpha=.95)
ax.set_ylim(0,1.32); ax.axis('off')
for q,l in ((1.0,'100 %'),(.5,'50 %')): ax.plot(np.linspace(0,2*np.pi,300),np.full(300,g(q)),color='#3a4052',lw=.7,zorder=0)
ax.text(0,0,'151,865\nletters',color='#aab2c5',ha='center',va='center',fontsize=13)
def ph(f,x,lab,sub,col):
    im=Image.open(f).convert('RGB'); k=min(im.size); im=im.crop(((im.width-k)//2,(im.height-k)//2,(im.width+k)//2,(im.height+k)//2)).resize((700,700),Image.LANCZOS); q=fig.add_axes([x,.27,.225,.375]); q.imshow(im); q.set_xticks([]); q.set_yticks([]); [sp.set_edgecolor(col) or sp.set_linewidth(3) for sp in q.spines.values()]
    fig.text(x+.1125,.215,lab,color='white',ha='center',fontsize=16,weight='bold'); fig.text(x+.1125,.18,sub,color='#aab2c5',ha='center',fontsize=11.5)
ph('ph/daisy.jpg',.03,'Shasta daisy','122,441 letters',D); ph('ph/hollyhock.jpg',.745,'Hollyhock','29,424 letters',H)
fig.text(.5,.94,'One official genome, two flowers',color='white',ha='center',fontsize=24,weight='bold'); fig.text(.5,.888,"The Shasta daisy's reference chloroplast genome (NC_046827.1), compared with a sister daisy and with a hollyhock",color='#c9cfdd',ha='center',fontsize=12.5)
fig.text(.5,.055,'Outer ring: the plant that matches better. Inner lines: how well each plant matches, from 50 % (inner circle) to 100 % (outer circle).',color='#aab2c5',ha='center',fontsize=10.5)
fig.text(.5,.02,"Photos: Captain-tucker (daisy) and PJDespa (hollyhock), Wikimedia Commons, CC BY-SA 3.0, cropped. This picture: CC BY-SA 3.0.",color='#7d869c',ha='center',fontsize=9.5)
fig.savefig(OUT+'/figures/two_flowers.png',dpi=150,facecolor=BG)
