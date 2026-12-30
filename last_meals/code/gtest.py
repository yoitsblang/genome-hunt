import json,collections,os,re,random,sys
from tax import *
csv={}; REL={'eats','eatenBy','preysOn','preyedUponBy','kills','killedBy','parasiteOf','hasParasite','endoparasiteOf','hasEndoparasite','ectoparasiteOf','hasEctoparasite','parasitoidOf','hasParasitoid','hostOf','hasHost','pathogenOf','hasPathogen','vectorOf','hasVector','endoparasitoidOf','hasEndoparasitoid','ectoparasitoidOf','hasEctoparasitoid','symbiontOf','mutualistOf','commensalistOf','epibiontOf','hasEpibiont','dispersalVectorOf','hasDispersalVector','laysEggsOn','laysEggsIn','hasEggsLayedOnBy','livesOn','livedOnBy','livesInsideOf','livedInsideOfBy','inhabits','inhabitedBy','parasitizes'}
for f in os.listdir('globi'):
    d=collections.defaultdict(set)
    for l in open('globi/'+f,encoding='utf8',errors='replace').read().split('\n')[1:]:
        m=re.match(r'"?([^",]*)"?,"?(.*?)"?$',l)
        if m:
            for z in m[2].split(' | '): d[z].add(m[1])
    csv[f[:-4]]=d
print(len(csv),'families loaded'); allr=collections.Counter(r for d in csv.values() for v in d.values() for r in v); print([r for r,_ in allr.most_common(45) if r not in REL])
def link(a,b):
    x=csv.get(a,{}).get(b,set())|csv.get(b,{}).get(a,set()); return x&REL
P=json.load(open('cls.json')); bad={x['acc'] for x in json.load(open('wrong2.json'))}
U={}
for p in P:
    if not p['real'] or p['Aacc'] in bad or not p['al'].get('family') or not p['bl'].get('family') or not p['al'].get('order') or not p['bl'].get('order'): continue
    k=(p['al']['family'],p['bl']['species'] if 'species' in p['bl'] else p['Bt'])
    c=max(x[0] for x in p['g'].values())
    if k not in U or c>U[k][0]: U[k]=(c,p)
U=[v[1] for v in U.values()]; json.dump(U,open('uniq_pairs.json','w'))
random.seed(5)
def test(S,name):
    fa=[nm(p['al']['family']) for p in S]; fb=[nm(p['bl']['family']) for p in S]; ca=[p['al'].get('class') for p in S]
    real=sum(bool(link(a,b)) for a,b in zip(fa,fb)); R=[]
    for _ in range(1000):
        q=fb[:]; random.shuffle(q); R.append(sum(bool(link(a,b)) for a,b in zip(fa,q)))
    print(f"{name}: {len(S)} pairs, {real} known links ({real/max(1,len(S)):.0%}); random mean {sum(R)/1000:.1f}, most {max(R)}; times {real/max(.01,sum(R)/1000):.1f}; draws >= real: {sum(r>=real for r in R)}")
if __name__=='__main__':
    seen={('Achatinidae','Geoplanidae'),('Blattisociidae','Saturniidae'),('Brachionidae','Olindiidae'),('Pentatomidae','Eulophidae')}
    s=lambda p:(nm(p['al']['family']),nm(p['bl']['family'])) in seen
    test([p for p in U if p['lab'] is False and not s(p)],'other institutes (the frozen test)')
    test([p for p in U if p['lab'] is True],'neighbours in the lab')
    dc=lambda p:p['al'].get('class')!=p['bl'].get('class')
    test([p for p in U if p['lab'] is False and not s(p) and dc(p)],'other institutes, other class')
    test([p for p in U if p['lab'] is True and dc(p)],'lab neighbours, other class')
    for p in sorted([p for p in U if p['lab'] is False],key=lambda p:(not link(nm(p['al']['family']),nm(p['bl']['family'])),nm(p['bl'].get('class')))):
        l=link(nm(p['al']['family']),nm(p['bl']['family'])); print('*' if l else ' ',p['A'][:26],f"({nm(p['al']['family'])})",'in',p['Bn'][:30],f"({nm(p['bl']['family'])})",p['B'],'/'.join(f"{k}{v[0]:.0f}" for k,v in p['g'].items()),p['asm']['sub'][:34],p['asm']['date'][:4],','.join(sorted(l))[:50])
