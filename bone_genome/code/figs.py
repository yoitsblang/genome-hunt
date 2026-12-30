import json,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Segoe UI','text.color':'#e8ecf2','axes.labelcolor':'#e8ecf2','xtick.color':'#aab4c2','ytick.color':'#aab4c2','figure.facecolor':'#0b0d12','axes.facecolor':'#0b0d12','axes.edgecolor':'#2a3140'})
K=json.load(open('known.json'))
K=[k for k in K if k[2]>=5]
K.append(['Streptosporangium sp. NPDC006007 (grown, no name)','GCF_040614315.1',495,97.5])
K.sort(key=lambda x:x[3])
fig,ax=plt.subplots(figsize=(10.2,7.4))
c=['#f47230' if 'NPDC' in k[0] else '#257de0' for k in K]
ax.barh([k[0].replace(' subsp. ',' ssp. ')[:48] for k in K],[k[3] for k in K],color=c,height=.72)
ax.axvline(95,color='#00b894',lw=2,ls='--')
ax.text(95.2,0.2,'95% = same species',color='#00b894',fontsize=10,rotation=90,va='bottom')
for i,k in enumerate(K): ax.text(k[3]+.3,i,f'{k[3]:.1f}%',va='center',fontsize=9,color='#e8ecf2')
ax.set_xlim(78,101); ax.set_xlabel('DNA identity to the bacterium found in old bones (%)')
ax.set_title('The bone bacterium against every named species of its family',color='#e8ecf2',fontsize=13,pad=12)
ax.grid(axis='x',color='#1b2130'); ax.set_axisbelow(True)
for s in ('top','right'): ax.spines[s].set_visible(False)
plt.tight_layout(); plt.savefig('fig_identity.png',dpi=150); plt.close()

import glob,re
R=[]
for f in sorted(glob.glob('mk_binhB*.log')):
    t=open(f).read()
    m=re.search(r'markers found (\d+)/(\d+)',t)
    if m: R.append(100*int(m.group(1))/int(m.group(2)))
R.sort(reverse=True)
fig,ax=plt.subplots(figsize=(9.0,4.6))
vals=[52.8,100.0]+R; cols=['#f47230','#00b894']+['#3a4454']*len(R)
xs=[0,1.4]+[3.0+0.55*i for i in range(len(R))]
ax.bar(xs,vals,width=[0.9,0.9]+[0.45]*len(R),color=cols)
ax.axhline(50,color='#6a4ce2',lw=2,ls='--')
ax.text(xs[-1],52,'bar for a draft genome: 50%',color='#6a4ce2',fontsize=10,ha='right')
ax.text(0,55,'53%',ha='center',color='#e8ecf2',fontsize=11); ax.text(1.4,102,'100%',ha='center',color='#e8ecf2',fontsize=11)
ax.set_xticks([0,1.4,3.0+0.55*(len(R)-1)/2])
ax.set_xticklabels(['the genome\nwe built','a grown relative\nput through the\nsame count','15 bins grown from random pieces\n(the control)'],fontsize=10)
ax.set_ylabel('single-copy genes found (%)'); ax.set_ylim(0,112)
ax.set_title('How complete the genome is, next to its controls',color='#e8ecf2',fontsize=13,pad=10)
ax.grid(axis='y',color='#1b2130'); ax.set_axisbelow(True)
for sp in ('top','right'): ax.spines[sp].set_visible(False)
plt.tight_layout(); plt.savefig('fig_controls.png',dpi=150); plt.close()
print('figures written')
