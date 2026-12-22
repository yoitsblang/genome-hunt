import pickle,csv,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
AA='ARNDCQEGHILKMFPSTWYV'; OUT='release/'; res={}
for x in 'ABC': res.update(pickle.load(open(f'work/data/mito_aln_{x}.pkl','rb')))
D='work/data/'; R={**pickle.load(open(D+'asm/r1.pkl','rb')),**pickle.load(open(D+'asm/r2.pkl','rb'))}; cm=pickle.load(open(D+'cm1.pkl','rb')); cm.update(pickle.load(open(D+'cm2.pkl','rb')))
for k,v in cm.items(): R.setdefault(k,{q:(z[0],) for q,z in v.items()})
rows=[('Terramyces_JEL0728','Terramyces sp. JEL0728'),('Boothiomyces_JEL0838','Boothiomyces sp. JEL0838'),('Boothiomyces_PLAUS21','Boothiomyces macroporosus PLAUS21'),('Globomyces_JEL0801','Globomyces sp. JEL0801'),('Globomyces pollinis-pini','Globomyces pollinis-pini Arg68'),('Rhizophydium sp. 136','Rhizophydium sp. 136'),('Kappamyces_JEL0680','Kappamyces sp. JEL0680'),('Kappamyces_JEL0829','Kappamyces sp. JEL0829'),None,('Homolaphlyctis','Homolaphlyctis polyrhiza (same order)'),('Synchytrium microbalum','Synchytrium microbalum'),('Spizellomyces punctatus','Spizellomyces punctatus'),('Harpochytrium sp. JEL105','Harpochytrium sp. JEL105')]
pos=[r[0] for r in rows[:8]]; strong=lambda q:res[q[0]]['p'][q[1]].max()>.6 and AA[res[q[0]]['p'][q[1]].argmax()]=='M'
S=sorted({q for g in pos for q,v in R[g].items() if v[0]=='AAG' and strong(q)},key=lambda q:(['cox1','cox2','cob','nad4','nad5','atp9'].index(q[0]),q[1]))
with open(OUT+'data/aag_sites.tsv','w') as o:
    o.write('gene\tprofile_column\tMet_weight_in_other_life\t'+'\t'.join(r[1] for r in rows if r)+'\n')
    for q in S: o.write('%s\t%d\t%.2f\t'%(q[0],q[1],res[q[0]]['p'][q[1]].max())+'\t'.join(R[r[0]].get(q,('no data',))[0] for r in rows if r)+'\n')
ink,ink2='#1a1a1a','#666666'; AAG,ATG,OTH='#e8590c','#257de0','#c9c9c9'
fig=plt.figure(figsize=(11.5,5.6),dpi=200); ax=fig.add_axes([.255,.13,.545,.66]); n=len(rows)
for i,r in enumerate(rows):
    if r is None: continue
    y=n-1-i
    for j,q in enumerate(S):
        c=R[r[0]].get(q,(None,))[0]
        ax.add_patch(Rectangle((j+.06,y+.08),.88,.84,fc=AAG if c=='AAG' else ATG if c=='ATG' else OTH if c else 'white',ec='#dddddd' if c is None else 'none',lw=.6))
        if c=='AAG': ax.text(j+.5,y+.48,'AAG',ha='center',va='center',fontsize=5.6,color='white',fontweight='bold')
    ax.text(-.3,y+.5,r[1],ha='right',va='center',fontsize=8.5,color=ink,style='italic')
ax.set_xlim(0,len(S)); ax.set_ylim(0,n); ax.axis('off')
g0=0
for j in range(1,len(S)+1):
    if j==len(S) or S[j][0]!=S[g0][0]: ax.text((g0+j)/2,-.25,S[g0][0],ha='center',va='top',fontsize=8.5,color=ink); ax.plot([g0+.1,j-.1],[-.12,-.12],color=ink2,lw=.8,clip_on=False); g0=j
if ('cox2',232) in S: j=S.index(('cox2',232)); ax.annotate('copper-binding\nmethionine',(j+.5,n),(j+.5,n+.55),ha='center',va='bottom',fontsize=7.2,color=ink,arrowprops=dict(arrowstyle='-',color=ink2,lw=.8),annotation_clip=False)
bx=fig.add_axes([.825,.13,.15,.66]); bx.set_ylim(0,n); bx.axis('off'); bx.set_xlim(0,1)
bx.text(.25,n+.15,'AAG at\nMet sites',ha='center',va='bottom',fontsize=7.5,color=ink2); bx.text(.75,n+.15,'AAG at\nLys sites',ha='center',va='bottom',fontsize=7.5,color=ink2)
for i,r in enumerate(rows):
    if r is None: continue
    m=sum(v[0]=='AAG' and strong(q) for q,v in R[r[0]].items()); k=sum(v[0]=='AAG' and res[q[0]]['p'][q[1]].max()>.6 and AA[res[q[0]]['p'][q[1]].argmax()]=='K' for q,v in R[r[0]].items())
    bx.text(.25,n-1-i+.5,m,ha='center',va='center',fontsize=9.5,color=ink,fontweight='bold' if m else 'normal'); bx.text(.75,n-1-i+.5,k,ha='center',va='center',fontsize=9.5,color=ink); print(r[1],m,k)
fig.text(.02,.955,'AAG sits where other species use methionine, never where they use lysine',fontsize=13,fontweight='bold',color=ink)
fig.text(.02,.915,'Codon at %d mitochondrial positions that are methionine in most other life. Top: affected chytrid fungi. Bottom: relatives, which mostly use ATG there.'%len(S),fontsize=8.2,color=ink2)
for x,c,t in((.255,AAG,'AAG'),(.325,ATG,'ATG (normal methionine)'),(.50,OTH,'another codon'),(.61,'white','no data')):
    fig.patches.append(Rectangle((x,.035),.013,.024,transform=fig.transFigure,fc=c,ec='#cccccc' if c=='white' else 'none',lw=.8)); fig.text(x+.019,.047,t,fontsize=8,va='center',color=ink)
fig.savefig(OUT+'figures/fig1_aag_sites.png',facecolor='white'); print(len(S),'sites')
