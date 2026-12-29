import json,csv,sys
R={(r['refseq'],r['piece_start']):r for r in json.load(open('stitched.json'))}; o=[]; own=[]
for r in json.load(open('blast.json'))['BlastOutput2']:
    s=r['report']['results']['search']; t=s['query_title'].split('_'); k=('NC_'+t[1],int(t[2])); x=R[k]; g=x['labelled'].split()[0]; seen=0; same=[]
    for h in s['hits']:
        z=h['hsps'][0]; d=h['description'][0]; n=d.get('sciname',''); i=round(100*z['identity']/z['align_len'],2); c=round(100*z['align_len']/s['query_len'])
        if n.split()[0]==g: same.append((d['accession'],n,i,c)); continue
        if seen<3: o.append(dict(refseq=k[0],labelled=x['labelled'],piece_start=k[1],letters_tested=s['query_len'],hit=n,hit_accession=d['accession'],identity_pct=i,covered_pct=min(c,100))); seen+=1
    own.append((k,x['labelled'],[q for q in same if q[2]>95 and q[3]>60]))
w=csv.DictWriter(open(sys.argv[1]+'/data/blast.csv','w',newline='',encoding='utf-8'),o[0].keys()); w.writeheader(); w.writerows(o)
for q in own: print(q)
