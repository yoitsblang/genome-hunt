"""Records whose tryptophan (and other fixed) positions carry a codon no relative uses: a sign of hand-altered or corrupted sequence."""
import pickle,re,numpy as np,collections as C
exec(open('work/tools/tables.py').read().split('S=np.zeros((n,65,21))')[0])
W=AA.index('W'); cnt=[C.Counter() for _ in G]; tot=np.zeros(n); per=[C.defaultdict(list) for _ in G]
for f,r in res.items():
    if f in('nad6','nad4l','atp8'): continue
    p=r['p']; w=(p.argmax(1)==W)&(p.max(1)>.75); ok=(r['cols']>=0)&np.repeat(r['sc']>60,np.diff(r['off']))
    m=ok.copy(); m[ok]=w[r['cols'][ok]]
    for g,c,j in zip(r['gi'][m],r['cod'][m],r['cols'][m]):
        tot[g]+=1; c=COD[c] if c<64 else 'NNN'
        if c not in('TGA','TGG'): cnt[g][c]+=1; per[g][c].append((f,int(j)))
tga=np.zeros(n)
rows=[]
for i,g in enumerate(G):
    if 'Streptophyta' in g['tax'] or tot[i]<15: continue
    b=cnt[i].most_common(1)
    if b and b[0][1]>=5: rows.append((b[0][1],b[0][0],int(tot[i]),g['acc'],g['org'],' > '.join(g['tax'][1:2]+g['tax'][-2:]),dict(cnt[i].most_common(4)),len({x[0] for x in per[i][b[0][0]]})))
rows.sort(reverse=True); print('genomes tested',int((tot>=15).sum()),'flagged',len(rows))
for r in rows[:45]: print(*r)
