import json,collections,math
import numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
plt.rcParams.update({'font.family':'Segoe UI','font.size':12,'text.color':'#e8eaf0','axes.labelcolor':'#aab0bf','xtick.color':'#aab0bf','ytick.color':'#aab0bf'})
BG='#0b0d12'; B,O,G,V='#257de0','#f47230','#00b894','#6a4ce2'
# 1 map
W=json.load(open('walk.json',encoding='utf8')); P=[]
for f in json.load(open('map/c_110m.geojson',encoding='utf8'))['features']:
    g=f['geometry']; P+=[np.array(q[0]) for q in (g['coordinates'] if g['type']=='MultiPolygon' else [g['coordinates']])]
fig,ax=plt.subplots(figsize=(13,8.6),facecolor=BG); ax.set_facecolor(BG)
ax.axhspan(-60,90,color='#121722',zorder=0); ax.add_collection(PolyCollection(P,facecolor='#262d3d',edgecolor='#3b4459',lw=.4,zorder=1))
ax.axhline(90,color='#e8eaf0',lw=1.4,zorder=2); ax.text(-176,91.5,'North Pole: the map ends here',fontsize=12,color='#e8eaf0',va='bottom')
for r in W:
    x=[a[2] for a in r['rows']]; y=[a[1] for a in r['rows']]; d=[a[3] for a in r['rows']]
    ax.plot(x,y,color=O,lw=1,alpha=.55,zorder=3); ax.scatter([a for a,k in zip(x,d) if k>50],[a for a,k in zip(y,d) if k>50],s=9,color=O,zorder=4,lw=0); ax.scatter([r['home'][2]],[r['home'][1]],s=34,color=G,zorder=5,edgecolor=BG,lw=1)
L=[('Finland to latitude 144°',(104,144),(60,139),'right'),('Sweden to 97°',(50.97,96.7),(20,108),'right'),('Switzerland to the Pole',(6,90),(-20,103),'right'),('Spain to 89°',(2.1,89.2),(-28,82),'right'),('Georgia, USA to 85°',(-83.4,84.9),(-108,79),'right'),('Texas to 80°',(-98.2,80.2),(-122,70),'right'),('Israel to 67°',(34.6,66.5),(52,83),'left'),('Chengdu to the Pacific',(163,31),(178,19),'right'),('Lake Biwa, Japan to Siberia',(135.6,60.1),(120,74),'left')]
for t,p,q,ha in L: ax.annotate(t,p,q,ha=ha,va='center',fontsize=11.5,color='#e8eaf0',arrowprops=dict(arrowstyle='-',color='#7b8296',lw=.8),zorder=6)
ax.set_xlim(-180,180); ax.set_ylim(-58,150); ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([-30,0,30,60,90,120]); ax.set_yticklabels(['30° S','equator','30° N','60° N','90° N','120°'])
for s in ax.spines.values(): s.set_visible(False)
ax.tick_params(length=0); ax.scatter([],[],s=34,color=G,label='true place'); ax.scatter([],[],s=14,color=O,label='place on file, outside the named country'); ax.legend(loc='upper left',bbox_to_anchor=(0,.985),frameon=False,fontsize=12)
fig.suptitle('DNA samples that walk off the map',x=.075,y=.965,ha='left',fontsize=23,fontweight='bold'); fig.text(.075,.898,'In 65 rows of samples the latitude or longitude goes up by exactly one degree per sample while the sampling place stays the same.',fontsize=13,color='#aab0bf')
fig.subplots_adjust(left=.075,right=.985,top=.885,bottom=.02); fig.savefig('fig/walks.png',dpi=150,facecolor=BG); plt.close()
# 2 ladder
F=json.load(open('final2.json',encoding='utf8')); q=sorted((int(f['acc'][5:]),f['label'],f['label_name']) for f in F if f['project']=='PRJEB21680' and f['right']==1313 and 5070000<int(f['acc'][5:])<5076000)
x0=q[0][0]; print(len(q),len({b for _,b,_ in q}),q[0],q[-1])
fig,ax=plt.subplots(figsize=(13,7.6),facecolor=BG); ax.set_facecolor(BG)
ax.scatter([a-x0 for a,_,_ in q],[b for _,b,_ in q],s=7,color=B,lw=0,zorder=3); ax.axhline(1313,color=G,lw=1.6,zorder=2); ax.text(752,1313-14,'1313, the right number: Streptococcus pneumoniae',color='#e8eaf0',ha='right',va='top',fontsize=12.5)
M={1392:'anthrax germ',1491:'botulism germ',1513:'tetanus germ',1717:'diphtheria germ',1769:'leprosy germ',1773:'tuberculosis germ',1897:'soil bacterium from an antibiotic factory',1948:'Streptomyces, soil',2187:'methane maker',2271:'hot-spring microbe',2365:'partner of the giant tube worm',2389:'jumping gene Tn10',2443:'plasmid ColE1'}
D={b:a-x0 for a,b,_ in q}
for t in (1392,1491,1717,1769,2187,2271,2365,2389,2443):
    if t not in D: print('no',t); continue
off={1392:26,1491:0,1717:-10,1769:12,2187:0,2271:-6,2365:-22,2389:4,2443:24}
for t,o in off.items():
    if t in D: ax.scatter([D[t]],[t],s=46,color=O,zorder=5,edgecolor=BG,lw=1.2); ax.annotate(f'{t}  {M[t]}',(D[t],t),(D[t]-28,t+o+6) if t!=1392 else (D[t]+26,t-28),ha='right' if t!=1392 else 'left',va='center',fontsize=12,color='#e8eaf0',zorder=6)
ax.set_xlabel('samples, in the order they were entered',fontsize=12.5); ax.set_ylabel('species number on file',fontsize=12.5); ax.grid(axis='y',color='#1d2330',lw=.8); ax.set_axisbelow(True)
for s in ax.spines.values(): s.set_visible(False)
ax.tick_params(length=0); fig.suptitle('One germ, %d names'%len({b for _,b,_ in q})+'',x=.07,y=.965,ha='left',fontsize=23,fontweight='bold'); fig.text(.07,.885,'Every dot is a sample of the same pneumonia germ. The species number was meant to be copied down the table, but it was counted up.',fontsize=13,color='#aab0bf')
fig.subplots_adjust(left=.07,right=.98,top=.865,bottom=.085); fig.savefig('fig/ladder.png',dpi=150,facecolor=BG); plt.close()
# 3 months
T=json.load(open('rndm4.json')); Q=[(y,k) for y in range(2017,2023) for k in range(4)]
def s(y,k,*n): return sum(T.get(f'{y}-{m:02d}',{}).get(w,0) for m in range(3*k+1,3*k+4) for w in n)
a=np.array([s(y,k,'aligned, read in full') for y,k in Q]); b=np.array([s(y,k,'aligned reads all on the label (plus some)','aligned reads all on the label, to the read','aligned reads left out','other') for y,k in Q])
print('window 2017-08..2021-02:',[sum(T.get(f'{y}-{m:02d}',{}).get(w,0) for y in range(2017,2022) for m in range(1,13) if (2017,8)<=(y,m)<=(2021,2)) for w in('aligned reads all on the label (plus some)','aligned reads all on the label, to the read','aligned reads left out','aligned, read in full')])
print('after 2021-05:',[sum(T.get(f'{y}-{m:02d}',{}).get(w,0) for y in range(2021,2023) for m in range(1,13) if (y,m)>=(2021,5)) for w in('aligned reads all on the label (plus some)','aligned reads all on the label, to the read','aligned reads left out','aligned, read in full')])
N=json.load(open('rnd_n.json')); print('BAM/CRAM runs in window',sum(v for k,v in N.items() if '2017-08'<=k<='2021-02'))
fig,ax=plt.subplots(figsize=(13,6.4),facecolor=BG); ax.set_facecolor(BG); x=np.arange(len(Q)); n=a+b; h=100*b/n
ax.bar(x,h,width=.72,color=O,zorder=3)
for i in x: ax.text(i,h[i]+1.5,f'{b[i]}/{n[i]}',ha='center',fontsize=10.5,color='#e8eaf0')
ax.set_xticks(x+0); ax.set_xticklabels([('%d'%y if k==0 else '') for y,k in Q],fontsize=12.5); ax.set_ylim(0,108); ax.set_yticks([0,25,50,75,100]); ax.set_yticklabels(['0','25 %','50 %','75 %','100 %']); ax.grid(axis='y',color='#1d2330',lw=.8); ax.set_axisbelow(True)
for s_ in ax.spines.values(): s_.set_visible(False)
ax.tick_params(length=0); fig.suptitle('When the DNA check took the label\'s word',x=.065,y=.96,ha='left',fontsize=22,fontweight='bold'); fig.text(.065,.845,'Share of randomly drawn DNA runs whose already aligned reads were not read but credited to the name on the label (or left out).\nBy the quarter in which the run became public; one run per project.',fontsize=12.5,color='#aab0bf')
fig.subplots_adjust(left=.065,right=.985,top=.82,bottom=.075); fig.savefig('fig/months.png',dpi=150,facecolor=BG); plt.close()
