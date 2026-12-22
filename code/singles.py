"""Fresh look at single flagged records: live table, what each unusual codon is shown as, and exceptions."""
import re, sys, collections as C, urllib.parse
src = open('F:/GenomeHunt/tools/sponge_recount.py', encoding='utf8').read(); exec(src.split("if 'fresh' in sys.argv")[0]); exec('comp = ' + src.split('\ncomp = ')[1].split("rows = []; none = []")[0])
ids = 'NC_007438 NC_040107 NC_086717 NC_086718 NC_085549 NC_024758 NC_013935 NC_079587 NC_046395'.split()
t = get(E + 'efetch.fcgi', data=urllib.parse.urlencode(dict(db='nuccore', rettype='gbwithparts', retmode='text', id=','.join(ids))).encode())
for rec in t.split('\n//'):
    v = re.search(r'^VERSION\s+(\S+)', rec, re.M)
    if not v: continue
    seq = re.sub(r'[\s\d]', '', rec.split('\nORIGIN', 1)[1].split('\n', 1)[1]).upper(); c = C.defaultdict(C.Counter)
    for m in re.finditer(r'\n     CDS\s+(.*?)(?=\n     \S|\nORIGIN)', rec, re.S):
        b = re.sub(r'\n\s+', '\n', m[1])
        if '/translation=' not in b: continue
        loc = b.split('\n/')[0].replace('\n', ''); p = re.sub(r'\s', '', re.search(r'/translation="(.*?)"', b, re.S)[1]); cs = int((re.search(r'/codon_start=(\d)', b) or [0, 1])[1]); s = ''
        for x, y, r in parts(loc): s += seq[x - 1:y].translate(comp)[::-1] if r else seq[x - 1:y]
        s = s[cs - 1:]
        for i, q in enumerate(p):
            if i: c[s[3 * i:3 * i + 3]][q] += 1
    print(v[1], re.search(r'ORGANISM\s+(.*)', rec)[1], 'table', sorted(set(re.findall(r'/transl_table=(\d+)', rec))), 'exceptions', rec.count('/transl_except'), {k: dict(c[k]) for k in ('AAA', 'ATA', 'AGA', 'AGG', 'TGA', 'CTG', 'CTA') if c[k]})
