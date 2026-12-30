import pickle,re
par,rank,mer,sci,nam,com=pickle.load(open('WORK','rb')); mc={}; lm={}
def desc(x,a):
    for _ in range(70):
        if x==a: return True
        q=par.get(x,0)
        if not q or q==x: return False
        x=q
    return False
def tid(t,animal=False):
    k=(t,animal)
    if k in mc: return mc[k]
    p=re.sub(r'uncultured |\[|\]|Candidatus ','',t).split(); x=0
    for n in range(min(5,len(p)),0,-1):
        y=nam.get(' '.join(p[:n]))
        if y:
            y=sorted(y)
            if animal: y=[z for z in y if desc(z,33208)] or []
            if y: x=y[0]; break
    mc[k]=x; return x
def line(t):
    if t in lm: return lm[t]
    o={}; t0=t
    for _ in range(70):
        r=rank.get(t)
        if r in('genus','family','order','class','phylum','species'): o.setdefault(r,t)
        if t==33208: o['K']='animal'
        elif t==33090: o['K']='plant'
        elif t==4751: o['K']='fungus'
        elif t in(2,2157): o['K']='bacteria'
        elif t==2759: o.setdefault('K','other eukaryote')
        elif t==10239: o['K']='virus'
        q=par.get(t,0)
        if not q or q==t: break
        t=q
    lm[t0]=o; return o
nm=lambda t: sci.get(t,'?') if t else '-'
