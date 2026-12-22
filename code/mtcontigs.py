"""Write one FASTA per genome holding only its mitochondrial sequence (contigs with profile hits scoring >=150, or whole mitogenome records)."""
import pickle,gzip,re,collections as C
D='work/data/asm/'; A={'Terramyces_JEL0728':'GCA_027603945.1','Boothiomyces_JEL0838':'GCA_027604245.1','Globomyces_JEL0801':'GCA_027595885.1','Kappamyces_JEL0680':'GCA_027604405.1','Kappamyces_JEL0829':'GCA_027604465.1','Homolaphlyctis':'GCA_000235945.1','Parvularia_AMOEBA':'GCA_943704415.1'}
R={**pickle.load(open(D+'r1.pkl','rb')),**pickle.load(open(D+'r2.pkl','rb'))}
for g,a in A.items():
    c=C.Counter(v[1] for v in R[g].values() if v[4]>=150); S={};n=None
    for l in gzip.open(D+a+'.fna.gz','rt'):
        if l[0]=='>': n=l[1:].split()[0]; S[n]=[]
        elif n in c: S[n].append(l.strip().upper())
    with open(D+'mt_'+g+'.fa','w') as o:
        for n in c: o.write('>%s\n%s\n'%(n,''.join(S[n])))
    print(g,{n:(len(''.join(S[n])),c[n]) for n in c})
t=open('work/data/relatives/chy.gb',encoding='utf8').read().split('\n//\n')
for r in t:
    m=re.search(r'VERSION\s+(\S+)',r)
    if not m: continue
    o=re.search(r'ORGANISM\s+(.*)',r)[1]
    if re.search('Globomyces|Boothiomyces|Rhizophydium|Batrachochytrium|Spizellomyces|Nuclearia|Harpochytrium|Chytriomyces|Rhizoclosmatium|Synchytrium',o) and '\nORIGIN' in r:
        s=re.sub(r'[^a-z]','',r.split('\nORIGIN')[1].split('\n',1)[1]).upper(); open(D+'mt_'+o.replace(' ','_').replace('.','')+'_'+m[1]+'.fa','w').write('>%s\n%s\n'%(m[1],s)); print(o,m[1],len(s))
