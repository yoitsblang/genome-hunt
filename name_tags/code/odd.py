import json,collections,statistics as st
A=json.load(open('asm.json')); print(len(A)); G=collections.defaultdict(list)
for a in A:
    if a[6]>1e6 and a[7]: G[a[1].replace('[','').replace(']','').split()[0]].append(a)
rows=[]; tested=0
for g,L in G.items():
    sp=collections.defaultdict(list); [sp[' '.join(a[1].split()[:2])].append(a) for a in L]
    if len(sp)<3: continue
    med={s:(st.median(x[6] for x in v),st.median(x[7] for x in v),st.median([x[5] for x in v if x[5]] or [0])) for s,v in sp.items()}
    for s,v in sp.items():
        o=[med[t] for t in med if t!=s]; ms=[x[0] for x in o]; gc=[x[1] for x in o]; ch=[x[2] for x in o if x[2]]
        for a in v:
            tested+=1; dg=max(min(gc)-a[7],a[7]-max(gc),0); r=max(min(ms)/a[6],a[6]/max(ms),1); c=max(min(ch)/a[5],a[5]/max(ch),1) if ch and a[5] else 1
            sc=(dg>=1.5)+(r>=1.6)+(c>=1.5)
            if sc>=2 or dg>=3.5: rows.append((round(dg*1+3*(r-1)+2*(c-1),1),sc,g,len(sp),a[0],s,a[3],a[5],round(a[6]/1e6),a[7],'| others',(round(min(ms)/1e6),round(max(ms)/1e6)),(min(gc),max(gc)),(min(ch or [0]),max(ch or [0])),a[8][:24],a[4]))
print('tested',tested,'genomes in genera with at least 3 species; odd:',len(rows))
rows.sort(reverse=True); json.dump(rows,open('odd.json','w'))
for r in rows[:75]: print(*r)
