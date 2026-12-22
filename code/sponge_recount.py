"""Second, separately written count of the glass sponge records. Does not reuse sponge_census.py.
Differences on purpose: fresh download by accession, a feature-table parser that keeps join order and
complement(join()), /transl_except honoured, and every translation is rebuilt codon by codon under the listed
table and compared with the deposited protein, so a wrong reading frame shows up as mismatches.
usage: sponge_recount.py [fresh]    (without 'fresh' it reads the saved file)"""
import re, sys, time, urllib.request, urllib.parse, collections as C
D = 'F:/GenomeHunt/data/sponge/'
E = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'

def get(u, data=None, t=120):
    for k in range(6):
        try:
            return urllib.request.urlopen(u, data=data, timeout=t).read().decode('utf8', 'replace')
        except Exception as e:
            err = e; time.sleep(3 + 3 * k)
    raise SystemExit(f'failed: {err}')

TERM = 'Hexactinellida[organism] AND mitochondrion[filter]'
if 'fresh' in sys.argv:
    x = get(E + 'esearch.fcgi?db=nuccore&retmax=9999&term=' + urllib.parse.quote(TERM))
    ids = re.findall(r'<Id>(\d+)</Id>', x); print('NCBI search now lists', len(ids), 'records')
    out = []
    for i in range(0, len(ids), 100):
        out.append(get(E + 'efetch.fcgi', data=urllib.parse.urlencode(dict(db='nuccore', rettype='gbwithparts', retmode='text', id=','.join(ids[i:i + 100]))).encode())); time.sleep(.5)
    open(D + 'recount.gb', 'w', encoding='utf8').write(''.join(out))
txt = open(D + 'recount.gb', encoding='utf8').read()

AAS = {   # NCBI gc.prt order TCAG
 1: 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
 4: 'FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
 5: 'FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG'}
COD = [a + b + c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG']
TAB = {t: dict(zip(COD, a)) for t, a in AAS.items()}
RIGHT = dict(TAB[5], ATA='I')           # the proposed table
comp = str.maketrans('ACGTRYKMBVDHN', 'TGCAYRMKVBHDN')

def parts(loc):
    """list of (start, end, reversed) in reading order"""
    loc = loc.replace(' ', '')
    if loc.startswith('complement(') and loc.endswith(')') and _closed(loc[11:-1]):
        return [(a, b, not r) for a, b, r in reversed(parts(loc[11:-1]))]
    if loc.startswith(('join(', 'order(')):
        s = loc[loc.index('(') + 1:-1]; out = []; d = 0; cur = ''
        for ch in s + ',':
            if ch == ',' and d == 0: out += parts(cur); cur = ''; continue
            d += (ch == '(') - (ch == ')'); cur += ch
        return out
    m = re.fullmatch(r'<?(\d+)(?:\.\.>?(\d+))?', loc)
    if not m: raise ValueError(loc)
    return [(int(m[1]), int(m[2] or m[1]), False)]

def _closed(s):
    d = 0
    for ch in s:
        d += (ch == '(') - (ch == ')')
        if d < 0: return False
    return d == 0

rows = []; none = []; noseq = 0; weird = []; frame_bad = []; other = C.Counter(); prot_total = prot_wrong = 0; res_total = 0
for rec in txt.split('\n//'):
    v = re.search(r'^VERSION\s+(\S+)', rec, re.M)
    if not v: continue
    v = v[1]; org = re.search(r'^  ORGANISM\s+(.*)', rec, re.M)[1]; date = re.search(r'^LOCUS.*?(\S+)\s*$', rec, re.M)[1]
    lin = re.search(r'ORGANISM.*?\n(.*?)\n(?:REFERENCE|COMMENT|DBLINK)', rec, re.S); assert 'Hexactinellida' in lin[1], v
    if '\nORIGIN' not in rec: noseq += 1; continue
    seq = re.sub(r'[\s\d]', '', rec.split('\nORIGIN', 1)[1].split('\n', 1)[1]).upper()
    ft = rec.split('\nFEATURES', 1)[1].split('\nORIGIN', 1)[0]
    feats = []
    for line in ft.split('\n')[1:]:
        if re.match(r' {5}\S', line): feats.append([line[5:21].strip(), line[21:].strip(), []])
        elif feats:
            s = line[21:]
            if s.startswith('/'): feats[-1][2].append(s)
            elif feats[-1][2]: feats[-1][2][-1] += '\n' + s
            else: feats[-1][1] += s.strip()
    cnt = C.Counter(); tabs = set(); n = 0; wrong = 0
    for key, loc, q in feats:
        if key != 'CDS': continue
        Q = {}
        for s in q:
            k, _, val = s[1:].partition('='); Q.setdefault(k, []).append(val.strip('"'))
        if 'translation' not in Q: continue
        prot = re.sub(r'\s', '', Q['translation'][0]); tb = int(Q.get('transl_table', ['1'])[0]); cs = int(Q.get('codon_start', ['1'])[0])
        s = ''
        for a, b, r in parts(loc): s += seq[a - 1:b].translate(comp)[::-1] if r else seq[a - 1:b]
        s = s[cs - 1:]; n += 1; tabs.add(tb); exc = 'transl_except' in Q; partial5 = '<' in loc or '>' in loc
        bad = 0; w = 0; res_total += len(prot)
        for i, a in enumerate(prot):
            c = s[3 * i:3 * i + 3]
            if len(c) < 3 or set(c) - set('ACGT'): continue
            if i == 0 and a == 'M': continue       # start codon
            if TAB[tb].get(c) != a: bad += 1; other[(tb, c, a)] += 1
            if c in ('AGA', 'AGG', 'ATA', 'TGA', 'AAA'): cnt[c, a] += 1
            if RIGHT[c] != a: w += 1
        prot_total += 1; prot_wrong += w > 0; wrong += w
        if bad > 3: frame_bad.append((v, org, tb, loc[:50], bad, len(prot), exc))
    if not n: none.append((v, org, len(seq))); continue
    rows.append(dict(v=v, org=org, len=len(seq), n=n, tab='+'.join(map(str, sorted(tabs))), R=cnt['AGA', 'R'] + cnt['AGG', 'R'], S=cnt['AGA', 'S'] + cnt['AGG', 'S'], M=cnt['ATA', 'M'], I=cnt['ATA', 'I'], W=cnt['TGA', 'W'], wrong=wrong, date=date, cnt=cnt))
print('records with a protein', len(rows), '| no protein', len(none), '| no sequence', noseq)
print('proteins', prot_total, 'with at least one wrong residue', prot_wrong, '| residues', res_total, 'wrong', sum(r['wrong'] for r in rows))
for t in sorted({r['tab'] for r in rows}):
    z = [r for r in rows if r['tab'] == t]
    print('table', t, 'records', len(z), '| AGR as Arg: records', sum(r['R'] > 0 for r in z), 'residues', sum(r['R'] for r in z), '| ATA as Met: records', sum(r['M'] > 0 for r in z), 'records with 2+', sum(r['M'] > 1 for r in z), 'residues', sum(r['M'] for r in z), '| nothing wrong', sum(r['wrong'] == 0 for r in z), '| only one wrong', sum(r['wrong'] == 1 for r in z))
print('wrong residues that are neither AGR=Arg nor ATA=Met:', sum(r['wrong'] - r['R'] - r['M'] for r in rows))
print('deposited residue differs from its own listed table:', other.most_common(12))
print('proteins with more than 3 such differences:', len(frame_bad)); [print('  ', x) for x in frame_bad[:12]]
print('AAA as', C.Counter(a for r in rows for (c, a), k in r['cnt'].items() for _ in range(k) if c == 'AAA'), 'TGA as', C.Counter(a for r in rows for (c, a), k in r['cnt'].items() for _ in range(k) if c == 'TGA'))
print('RefSeq:', [(r['v'], r['org'], r['tab'], r['n'], 'R', r['R'], 'M', r['M'], 'I', r['I'], 'wrong', r['wrong'], r['date']) for r in rows if r['v'].startswith('NC_')])
print('species', len({r['org'] for r in rows}), '| affected (3+ wrong or table 4)', sum(r['wrong'] > 1 for r in rows))
old = {l.split('\t')[0]: l.rstrip('\n').split('\t') for l in open(D + 'census.tsv', encoding='utf8')}; old.pop('accession')
new = {r['v']: [r['v'], r['org'], str(r['len']), str(r['n']), r['tab'], str(r['R']), str(r['S']), str(r['M']), str(r['I']), str(r['W'])] for r in rows}
print('list compare: only in old', sorted(set(old) - set(new)), '| only in new', sorted(set(new) - set(old)))
dif = [(o, new[k]) for k, o in old.items() if k in new and o != new[k]]; print('rows that differ', len(dif)); [print('  ', a, b) for a, b in dif[:10]]
print('no-protein records longer than 10 kb:', [(a, b, c) for a, b, c in none if c > 10000])
