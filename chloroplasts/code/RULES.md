# CHIMERA: reference chloroplast genomes that are stitched from two plants
Written 29 Dec 2026, 13:53, before any window comparison was run.

Question: the official reference collection (NCBI RefSeq, plastid release on disk since 22 Dec 2026) is used to name plants from their DNA. Are there genomes in it whose one half belongs to one plant and whose other half to another?
Known before: bacterial pieces in three plastid genomes (Robinson et al. 2022, https://pmc.ncbi.nlm.nih.gov/articles/PMC8793683); outliers, mostly wrong names, in a pan-genome study (https://arxiv.org/pdf/2504.20034). No study of stitched ones found on 29 Dec 2026 (two searches; that is not proof).

Method, fixed now:
1. Cut every genome into windows of 5,000 letters. For each window keep a sketch (smallest hashes of 21-letter words, both strands).
2. For each window find the genomes of OTHER species that share most hashes.
3. A genome is a candidate when at least 3 windows in a row fit family (or genus) A clearly better than its own label's group, and at least 3 other windows in a row fit group B, where A and B are not each other's closest relatives in the rest of the collection.
4. Wrong name = nearly all windows fit another genus or family than the label. Listed apart.
Controls: (a) 200 artificial chimeras made from two real genomes of different genera and of different families: share found = sensitivity. (b) The three known bacterial cases must show up as windows with no plant relative. (c) 200 random normal genomes looked at by the same rule after shuffling nothing: false alarms are counted by hand check with real alignments.
5. Every candidate is checked by letter-by-letter alignment on both sides of the seam before it is called one. Natural causes to keep apart: true transfer between plants, hybrids with chloroplast capture (whole genome, no seam), copies in the inverted repeat.

## 29 Dec 2026, 14:23: first pass
200 planted chimeras (parents taken out): 94 % (two genera of one family) and 99 % (two families) above a gain of 0.02. 15,209 real genomes: 208 above 0.02, 23 of them with two families, 6 above 0.05 with two families.
Letter check: NC_046827.1 Leucanthemum maximum holds 55.5-84 kb of Alcea rosea at 100.0 %; NC_084257.1 Utricularia aurea holds 15-27 kb of Arabidopsis at 99.9-100 %; NC_037903.1 Podophyllum peltatum has the inverted repeat of Quercus rubra; NC_069066.1 Roridula gorgonias has 120-128 kb of Grubbia tomentosa; NC_029962.1 Hanguana malayana and NC_041279.1 Limonium tenellum share 114-122 kb at 99.3 %.
Second scan, rule fixed now: a window (5,000 letters, at least 20 words) is FOREIGN when a genome of another family shares at least 85 % of its words and no genome of the own family (other than itself) shares more than that minus 25 points. A genome is WRONG NAME when genomes of another family (or genus) share at least 85 % of all words and the best of its own family (genus) at least 20 points less. Families with fewer than two genomes in the collection cannot be judged this way and are listed apart.

## 29 Dec 2026, 15:32: results
Letter check, donors, edges, other genomes of the same species, gene test, sensitivity: done.
STITCHED: 23 genomes (25 pieces, 536 to 29,424 letters, all from another plant family). Donor matches 99-100 % in 21, about 96 % in two (rose in Pedicularis oederi, Parnassia in Gentiana rubicunda). 18 of the 23 species have independent genomes, 55 in all: none has the piece. Carpinus tientaiensis KY174338.1 has it, but comes from the same department three days later, so it does not count. No second genome: Leucanthemum maximum (two sister species: 100 % outside, 78 % inside), Sigesbeckia, Euphrasia, Tripladenia.
Mayapple NC_037903.1: both inverted repeats are oak (about 89,000-109,500 and 134,000-155,000); the rest is true mayapple (99.9 % to PV192923.1).
WRONG PLANT: 51 records (29 other family, 22 other genus). 16 are in arXiv 2504.20034, Withania was left out as doubtful in PMC12234071. State on 29 Dec: NC_044864.1 corrected on 18 Dec 2026 by the owners; three replaced at the source but not in RefSeq (OP526391.2, OK649927.2, OR711909.2, checked: right plants now); NC_040204.1 wrong only in RefSeq; 46 unchanged.
Sensitivity (150 planted pieces each): 600 letters 63 %, 1,000 81 %, 2,000 83 %, 5,000 93 %, 10,000 97 %.
Changed after the first plan: the 5,000-letter windows were too coarse, so a finer scan (every 32nd word, own family against all others) was added; the 85 % rule was replaced by the letter check with 500-letter steps.
Mistakes found and mended: a count said 17 species with second genomes, it is 18; the mayapple comparison first read past the end of the file and compared the genome with itself.
Left aside: Tetraena simplex, Cressa cretica (weak); algae with shared pieces; about 30 changed genus names.
