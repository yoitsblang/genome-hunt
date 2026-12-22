"""CDS -> codon index arrays grouped by gene family."""
import pickle,re,numpy as np,collections as C
R=pickle.load(open('work/data/mito.pkl','rb'))
FAM=['cox1','cox2','cox3','cob','nad1','nad2','nad3','nad4','nad4l','nad5','nad6','atp6','atp8','atp9','nad7','nad9']
rom={'i':'1','ii':'2','iii':'3'}
def fam(c):
    g=(c['gene'] or '').lower().replace('-','').replace('_','').replace(' ','')
    g=re.sub(r'^mt','',g)
    m=re.fullmatch(r'(?:cox|co|coi*|coxi*)(\d|i{1,3})?',g)
    t={'cytb':'cob','cob':'cob','cyb':'cob','cytochromeb':'cob','cox1':'cox1','coi':'cox1','co1':'cox1','coxi':'cox1','cox2':'cox2','coii':'cox2','co2':'cox2','coxii':'cox2','cox3':'cox3','coiii':'cox3','co3':'cox3','coxiii':'cox3'}
    if g in t: return t[g]
    m=re.fullmatch(r'(?:nd|nad|nadh)(\d)(l?)',g)
    if m: f='nad'+m[1]+m[2]; return f if f in FAM else None
    m=re.fullmatch(r'atp(?:ase)?([689])',g)
    if m: return 'atp'+m[1]
    if g: return None
    p=c['product'].lower()
    m=re.search(r'nadh.*subunit (\d)( ?l)?\b',p)
    if m: f='nad'+m[1]+('l' if m[2] else ''); return f if f in FAM else None
    m=re.search(r'cytochrome (?:c )?oxidase.*subunit (iii|ii|i|1|2|3)\b',p)
    if m: return 'cox'+rom.get(m[1],m[1])
    if re.search(r'(apo)?cytochrome b\b',p): return 'cob'
    m=re.search(r'atp synthase.*subunit (6|8|9|a|c)\b',p)
    if m: return 'atp'+{'a':'6','c':'9'}.get(m[1],m[1])
    return None
M=np.full(256,64,np.int64)
for i,b in enumerate('TCAG'): M[ord(b)]=i
def cod(s):
    a=M[np.frombuffer(s.encode(),np.uint8)]; n=len(a)//3; a=a[:3*n].reshape(-1,3)
    x=a[:,0]*16+a[:,1]*4+a[:,2]; x[(a==64).any(1)]=64; return x.astype(np.int16)
G=[]; seen=C.Counter()
fams={f:dict(idx=[],seqs=[],cid=[]) for f in FAM}
for ri,r in enumerate(R):
    t=[x.strip(' .') for x in r['tax'].split(';')]
    G.append(dict(acc=r['acc'],org=r['org'],tax=t,tt=C.Counter(c['tt'] for c in r['cds']).most_common(1)[0][0] if r['cds'] else 0,n=len(r['seq'])))
    best={}
    for ci,c in enumerate(r['cds']):
        f=fam(c)
        if not f or not c['seq']: continue
        L=len(c['seq'])
        if f not in best or L>best[f][0]: best[f]=(L,ci)
    for f,(L,ci) in best.items():
        c=r['cds'][ci]; s=c['seq'][c['cs']-1:]
        if L<90 or L>6000: continue
        fams[f]['idx'].append(ri); fams[f]['seqs'].append(cod(s)); fams[f]['cid'].append(ci)
pickle.dump((G,fams),open('work/data/mito_codons.pkl','wb'),4)
print({f:len(v['idx']) for f,v in fams.items()})
