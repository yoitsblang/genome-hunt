import json,sys,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
OUT=sys.argv[1]; R=json.load(open('stitched.json')); BG='#0b0d12'; G='#3f6b52'; F='#f47230'; T={}
for r in R: T.setdefault(r['refseq'],[]).append(r)
K=sorted(T,key=lambda c:-sum(x['piece_length'] for x in T[c])); fig,ax=plt.subplots(figsize=(12,11.2),facecolor=BG); ax.set_facecolor(BG)
cap=lambda s:s[0].upper()+s[1:]
for i,c in enumerate(K):
    y=-i; L=T[c][0]['genome_length']/1e3; ax.barh(y,L,height=.46,color=G,lw=0)
    for x in T[c]: a,b=x['piece_start']/1e3,x['piece_end']/1e3; ax.barh(y,max(b-a,.9),left=a,height=.46,color=F,lw=0)
    n=sum(x['piece_length'] for x in T[c]); ax.text(-2.5,y,cap(T[c][0]['common_name'].split(',')[0]),color='white',ha='right',va='center',fontsize=12.5); q='~41,500' if c=='NC_037903.1' else f'{n:,}'
    ax.text(167,y,cap(T[c][0]['piece_matches_common'].split(',')[0]),color='#ffb48a',ha='left',va='center',fontsize=12.5); ax.text(228,y,q,color='#aab2c5',ha='right',va='center',fontsize=11.5)
ax.text(-2.5,1.0,'Name on the record',color='#aab2c5',ha='right',fontsize=11.5); ax.text(167,1.0,'Orange part matches',color='#aab2c5',ha='left',fontsize=11.5); ax.text(228,1.0,'letters',color='#aab2c5',ha='right',fontsize=11.5)
ax.set_xlim(-50,230); ax.set_ylim(-len(K)-.9,1.6); ax.axis('off')
for x in (0,50,100,150): ax.plot([x,x],[-len(K)+.45,-len(K)+.25],color='#7d869c',lw=1); ax.text(x,-len(K)-.35,f'{x*1000:,}',color='#7d869c',ha='center',fontsize=10)
ax.text(75,-len(K)-.95,'position in the genome (letters)',color='#7d869c',ha='center',fontsize=10.5)
fig.text(.5,.955,'23 official chloroplast genomes with a piece of another plant inside',color='white',ha='center',fontsize=20,weight='bold'); fig.text(.5,.925,'Green: the plant on the label. Orange: another plant. Pieces under 900 letters are drawn slightly wider so they can be seen.',color='#c9cfdd',ha='center',fontsize=12)
fig.subplots_adjust(left=.02,right=.985,top=.915,bottom=.03); fig.savefig(OUT+'/figures/stitched.png',dpi=140,facecolor=BG)
