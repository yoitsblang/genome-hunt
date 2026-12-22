"""Parse a RefSeq organelle .gbff.gz into a compact pickle: records, CDS, tRNA."""
import gzip, re, sys, pickle, time
src, dst = sys.argv[1], sys.argv[2]
COMP = str.maketrans('ACGTUNRYKMSWBDHVacgtunrykmswbdhv','TGCAANYRMKSWVHDBtgcaanyrmkswvhdb')
def rc(s): return s.translate(COMP)[::-1]
def segs(loc):
    """list of (start0,end,strand) in reading order"""
    loc = loc.replace(' ','')
    def rec(s):
        if s.startswith('complement('): return [(a,b,-st) for a,b,st in reversed(rec(s[11:-1]))]
        for k in ('join(','order('):
            if s.startswith(k):
                out=[]; d=0; cur=''
                for ch in s[len(k):-1]:
                    if ch=='(' : d+=1
                    if ch==')' : d-=1
                    if ch==',' and d==0: out+=rec(cur); cur=''
                    else: cur+=ch
                return out+rec(cur)
        if ':' in s: return [None]
        m=re.fullmatch(r'<?>?(\d+)(?:(?:\.\.|\^)<?>?(\d+))?',s)
        if not m: return [None]
        a=int(m[1]); b=int(m[2] or a); return [(a-1,b,1)]
    return rec(loc)
def extract(seq,loc):
    try: sg=segs(loc)
    except Exception: return None
    if any(x is None for x in sg): return None
    return ''.join(seq[a:b] if st==1 else rc(seq[a:b]) for a,b,st in sg)
def parse_feats(lines):
    feats=[]; cur=None
    for ln in lines:
        if len(ln)>5 and ln[5]!=' ':
            cur=[ln[5:21].strip(),[ln[21:].strip()]]; feats.append(cur)
        elif cur is not None: cur[1].append(ln[21:].rstrip())
    out=[]
    for k,ls in feats:
        if k not in('CDS','tRNA','source'): continue
        i=0; loc=''
        while i<len(ls) and not ls[i].startswith('/'): loc+=ls[i].strip(); i+=1
        q={}; key=None
        for l in ls[i:]:
            m=re.match(r'/([A-Za-z_0-9]+)(?:=(.*))?$',l)
            openq = key is not None and isinstance(q[key][-1],str) and q[key][-1].startswith('"') and not (len(q[key][-1])>1 and q[key][-1].endswith('"'))
            if m and not openq:
                key=m[1]; q.setdefault(key,[]).append(m[2] or '')
            elif key: q[key][-1]+=('' if key in('translation','anticodon','transl_except') else ' ')+l.strip()
        out.append((k,loc,{a:[v.strip('"') for v in b] for a,b in q.items()}))
    return out
recs=[]; t=time.time(); nskip=0
def finish(L):
    global nskip
    r=dict(acc='',org='',tax='',len=0,topo='',defn=''); sec=None; feat=[]; sq=[]; tax=[]
    for ln in L:
        h=ln[:12].strip()
        if ln.startswith('LOCUS'):
            p=ln.split(); r['acc']=p[1]; r['len']=int(p[2]); r['topo']='circular' if 'circular' in ln else 'linear'; sec='L'
        elif ln.startswith('FEATURES'): sec='F'
        elif ln.startswith('ORIGIN'): sec='S'
        elif ln.startswith('DEFINITION'): sec='D'; r['defn']=ln[12:].strip()
        elif ln.startswith('  ORGANISM'): sec='O'; r['org']=ln[12:].strip()
        elif ln[:1]!=' ' and sec!='S': sec='X'
        elif sec=='F': feat.append(ln)
        elif sec=='S': sq.append(ln[10:].replace(' ',''))
        elif sec=='O':
            if h: sec='X'
            else: tax.append(ln.strip())
        elif sec=='D': r['defn']+=' '+ln.strip()
    r['tax']=' '.join(tax)
    if ';' not in r['tax'].split('.')[0] and ';' in r['tax']:
        # organism name wrapped onto a second line
        i=r['tax'].find('Eukaryota'); 
        if i>0: r['org']+=' '+r['tax'][:i].strip(); r['tax']=r['tax'][i:]
    seq=''.join(sq).upper()
    if not seq: nskip+=1; return
    r['seq']=seq; r['cds']=[]; r['trna']=[]; r['src']={}
    for k,loc,q in parse_feats(feat):
        if k=='source': r['src']={a:q[a] for a in('organism','organelle','strain','isolate','db_xref','plasmid','chromosome') if a in q}; continue
        d=dict(loc=loc,gene=q.get('gene',[''])[0],product=q.get('product',[''])[0],note=' '.join(q.get('note',[])))
        d['seq']=extract(seq,loc)
        if k=='CDS':
            d.update(tt=int(q.get('transl_table',['1'])[0]),cs=int(q.get('codon_start',['1'])[0]),aa=q.get('translation',[''])[0].replace(' ',''),
                exc=q.get('transl_except',[]),exception=q.get('exception',[''])[0],pseudo=('pseudo' in q or 'pseudogene' in q),pid=q.get('protein_id',[''])[0])
            r['cds'].append(d)
        else: d['anticodon']=q.get('anticodon',[''])[0]; r['trna'].append(d)
    recs.append(r)
buf=[]
with gzip.open(src,'rt',encoding='latin-1') as f:
    for ln in f:
        if ln.startswith('//'): finish(buf); buf=[]
        else: buf.append(ln.rstrip('\n'))
pickle.dump(recs,open(dst,'wb'),4)
print(len(recs),'records with sequence;',nskip,'without;',sum(len(r['cds']) for r in recs),'CDS;',sum(len(r['trna']) for r in recs),'tRNA;',round(time.time()-t),'s')
