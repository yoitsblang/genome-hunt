"""Stream one RefSeq plastid gbff.gz -> codon arrays for well-conserved genes + per-record info. usage: plastid_parse.py N"""
import gzip,re,sys,pickle,time,numpy as np
k=sys.argv[1]; src=open('work/tools/parse_gbff.py').read(); sys.argv=['x','a','b']; exec(src.split('recs=[]; t=time.time()')[0]); pp=open('work/tools/prep.py').read(); exec(pp[pp.index('M=np.full'):pp.index('G=[]; seen')])
GEN=set('psaA psaB psbA psbB psbC psbD petB petD atpA atpB atpH atpI rbcL rpoB rpoC1 rps2 rps3 rps4 rps7 rps11 rps12 rps19 rpl2 rpl14 rpl16 tufA'.split()); low={g.lower():g for g in GEN}
G=[];F={g:dict(idx=[],seqs=[],tt=[]) for g in GEN}; t0=time.time()
def fin(L):
    acc=org='';tax=[];sec='';fe=[];sq=[]
    for ln in L:
        h=ln[:12]
        if sec=='S': sq.append(ln[10:].replace(' ','')); continue
        if h.startswith('ORIGIN'): sec='S'
        elif h.startswith('LOCUS'): acc=ln.split()[1]
        elif h.startswith('FEATURES'): sec='F'
        elif h.startswith('  ORGANISM'): sec='O'; org=ln[12:].strip()
        elif ln[:1]!=' ': sec='X'
        elif sec=='F': fe.append(ln)
        elif sec=='O':
            if h.strip(): sec='X'
            else: tax.append(ln.strip())
    s=''.join(sq).upper(); tx=' '.join(tax)
    if not s: return
    i=tx.find('Eukaryota')
    if i>0: org+=' '+tx[:i].strip(); tx=tx[i:]
    best={}; tts=[]; tr=[]
    for kk,loc,q in parse_feats(fe):
        if kk=='tRNA': tr.append((q.get('product',[''])[0],q.get('anticodon',[''])[0][-60:],q.get('note',[''])[0][:60])); continue
        if kk!='CDS': continue
        tt=int(q.get('transl_table',['1'])[0]); tts.append(tt); g=low.get(q.get('gene',[''])[0].lower())
        if not g or 'pseudo' in q: continue
        x=extract(s,loc)
        if not x or not 90<=len(x)<=9000: continue
        cs=int(q.get('codon_start',['1'])[0]); ex=len(q.get('transl_except',[])); 
        if g not in best or len(x)>len(best[g][0]): best[g]=(x,cs,ex,q.get('exception',[''])[0])
    gi=len(G); G.append(dict(acc=acc,org=org,tax=[z.strip(' .') for z in tx.split(';')],tt=max(set(tts),key=tts.count) if tts else 0,n=len(s),gc=round((s.count('G')+s.count('C'))/len(s),3),ed=sum('RNA' in b[3] for b in best.values()),exc=sum(b[2] for b in best.values()),trna=tr if 'Embryophyta' not in tx else []))
    for g,(x,cs,ex,e) in best.items(): F[g]['idx'].append(gi); F[g]['seqs'].append(cod(x[cs-1:])); F[g]['tt'].append(G[-1]['tt'])
buf=[]
with gzip.open(f'work/data/ncbi_plastid/plastid.{k}.genomic.gbff.gz','rt',encoding='latin-1') as f:
    for ln in f:
        if ln.startswith('//'): fin(buf); buf=[]
        else: buf.append(ln.rstrip('\n'))
pickle.dump((G,F),open(f'work/data/plastid_{k}.pkl','wb'),4); print(k,len(G),'records',round(time.time()-t0),'s')
