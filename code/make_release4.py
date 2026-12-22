"""Writes the public tables for note 4 (arthropod AGG, comb jelly TGA) and the frame column of the sponge list."""
import pickle, re, collections as C
D = 'F:/GenomeHunt/data/'; REL = 'release/data/'
o = pickle.load(open(D + 'arth/tiers.pkl', 'rb')); info = {x['acc']: x for x in pickle.load(open(D + 'grid_info.pkl', 'rb'))[0]}
W = {'K': 'Lys', 'S': 'Ser', '?': 'undecided', '-': 'too few AGG'}; ev = {'A': 'genes and both tRNAs', 'B': 'genes only, a tRNA is missing or unclear', 'conflict': 'genes say Lys but the tRNA-Lys disagrees, left out'}
with open(REL + 'arthropod_agg_genomes.tsv', 'w', encoding='utf8', newline='\n') as f:
    f.write('accession\torganism\tgroup\tfamily\tAGG_means\tevidence\tscore\tAGG_scored\tat_Lys_positions\tat_Ser_positions\ttRNA_Lys_anticodon\ttRNA_Ser_AGN_anticodon\tproteins\tproteins_with_AGG_as_Ser\tAGG_shown_as_Ser\n')
    for x in sorted(o, key=lambda x: ({'K': 0, 'S': 1, '?': 2, '-': 3}[x['v']], {'A': 0, 'B': 1, 'conflict': 2}.get(x.get('tier'), 0), x['grp'], x['org'])):
        f.write('\t'.join(map(str, (x['acc'], x['org'], x['grp'], x['fam'], W[x['v']], ev.get(x.get('tier'), ''), round(x['s'], 1), x['n'], x['ck'], x['cs'], x['lys'] or '', x['ser2'] or '', x['prot'], x['wrong'], x['agg'].get('S', 0)))) + '\n')
K = {x['acc']: x for x in o if x['v'] == 'K' and x['tier'] != 'conflict'}; n = r = 0
with open(REL + 'arthropod_corrected_proteins.faa', 'w', encoding='utf8', newline='\n') as f:
    for R in pickle.load(open(D + 'mito.pkl', 'rb')):
        if R['acc'] not in K: continue
        for c in R['cds']:
            s = (c['seq'] or '')[int(c['cs'] or 1) - 1:].upper(); a = c['aa'] or ''; p = [i for i in range(len(a)) if s[3 * i:3 * i + 3] == 'AGG' and a[i] == 'S']
            if not p: continue
            b = list(a)
            for i in p: b[i] = 'K'
            n += 1; r += len(p); f.write(f">{c['pid']} {c['gene'] or c['product']} [{R['org']}] {R['acc']} Ser to Lys at {','.join(str(i + 1) for i in p)}\n"); b = ''.join(b); f.write('\n'.join(b[i:i + 70] for i in range(0, len(b), 70)) + '\n')
print('genomes', len(K), 'corrected proteins', n, 'residues', r)
bad = {'LT627553.1': 'whole protein one base off', 'OX394271.1': 'whole protein one base off', 'OX394267.1': 'out of frame in the second part', 'OX394266.1': 'out of frame in the second part', 'FR848909.1': 'out of frame in the second part'}
L = [l.rstrip('\n').split('\t') for l in open(D + 'sponge/census.tsv', encoding='utf8')]; m = 0
with open(REL + 'glass_sponge_records.tsv', 'w', encoding='utf8', newline='\n') as f:
    f.write('\t'.join(L[0] + ['reading_frame']) + '\n')
    for l in L[1:]: m += l[0] in bad; f.write('\t'.join(l + [bad.get(l[0], '')]) + '\n')
print('sponge records', len(L) - 1, 'flagged', m)
T = [re.match(r'\s+(\S+) (.*?) (\d+) TGA shown as \{\'W\': (\d+)\}.*exceptions (\d+) (\S+)', l) for l in open('F:/GenomeHunt/out/cteno_tga.txt', encoding='utf8')]; T = [t.groups() for t in T if t]
COPEPOD = {'HM053522', 'HM053522.1'}   # labelled Pleurobrachia globosa, but 99.9% identical to the copepod HQ718595: TGA really is Trp there
T = [t for t in T if t[0] not in COPEPOD]
with open(REL + 'comb_jelly_records.tsv', 'w', encoding='utf8', newline='\n') as f:
    f.write('accession\torganism\tlength\tTGA_shown_as_Trp\tlast_changed\n'); [f.write('\t'.join((t[0], t[1], t[2], t[3], t[5])) + '\n') for t in T]
print('comb jelly', len(T), sum(int(t[3]) for t in T))
