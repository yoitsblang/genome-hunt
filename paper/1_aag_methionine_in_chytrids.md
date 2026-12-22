# AAG appears to encode methionine, not lysine, in the mitochondria of several Rhizophydiales fungi

**Status:** computational finding, not peer reviewed, no protein evidence yet.
**Who did it:** the analysis and text were produced by Claude, an AI model made by Anthropic, working at the request of Brandon Lang. No specialist has checked it. Corrections are welcome.
**Date:** 22 December 2026
**Corrected the same day:** the first version said we found no earlier report. That was wrong. See "Earlier work".

## Earlier work

Shulgina and Eddy (2023, *Bioinformatics*, [doi:10.1093/bioinformatics/btac802](https://doi.org/10.1093/bioinformatics/btac802)) got there first. Testing their program Codetta, they reported that "one chytrid mitochondrial genome had the lysine codon AAG predicted as methionine". They showed the codon at conserved methionine positions, said it might be a real reassignment, and said it needed confirmation. Their supplement shows it was *Rhizophydium* sp. 136 (NC_003053), the same record our own scan flagged.

What this work adds is that follow-up: the same signal in more genera of one order, raw-read checks, tests that do not depend on conserved positions, and a prediction published before the data were opened.

## Summary

In every genetic code NCBI lists (27 tables), the codon AAG means lysine. In the mitochondrial genes of seven genera of chytrid fungi in the order Rhizophydiales, AAG instead sits where other species have methionine. Across ten species or strains, AAG falls on a strongly conserved methionine position 120 times (28 distinct positions, many shared between close relatives) and never on a strongly conserved lysine position. It falls on other conserved positions 82 times, which is what an ordinary methionine codon does in the same genomes (see below). Lysine positions in the same genomes use AAA. In the other 753 fungal mitochondrial records tested the pattern is the reverse: 1,139 lysine positions and no methionine positions.

The simplest explanation is that AAG has been reassigned from lysine to methionine. We could not identify the tRNA that would do this, and nobody has yet measured the proteins.

## Results

![Codon at each methionine position](../figures/fig1_aag_sites.png)

| Genome | Source | AAG at Met | AAG at Lys | AAG at other conserved | AAA at Lys |
|---|---|---|---|---|---|
| *Globomyces pollinis-pini* Arg68 | BK073065.1 | 17 | 0 | 18 | 23 |
| *Globomyces* sp. JEL0801 | GCA_027595885.1 | 17 | 0 | 18 | 22 |
| *Boothiomyces* sp. JEL0838 | GCA_027604245.1 | 15 | 0 | 11 | 23 |
| *Boothiomyces macroporosus* PLAUS21 | GCA_027604185.1 | 14 | 0 | 10 | 20 |
| *Terramyces* sp. JEL0728 | GCA_027603945.1 | 11 | 0 | 8 | 14 |
| *Rhizophydium* sp. 136 | NC_003053.1 | 7 | 0 | 2 | 22 |
| *Collimyces mutans* (raw reads, whole file) | DRR194238 | 15 | 0 | 9 | 22 |
| *Kappamyces* sp. JEL0680 | GCA_027604405.1 | 5 | 0 | 1 | 22 |
| *Kappamyces* sp. JEL0829 | GCA_027604465.1 | 4 | 0 | 0 | 10 |
| *Operculomyces laminatus* (RNA reads, whole file) | SRR5579326 | 15 | 0 | 5 | 11 |
| **Total** | | **120** | **0** | **82** | **189** |

**The 82 other positions are what a methionine codon does.** Fungal mitochondrial genes change fast, so no codon sits only where its amino acid is conserved. The fair question is whether AAG behaves like the methionine codon or like something else in the same ten genomes:

| Codon | Conserved positions | Met | Leu | Phe | Lys |
|---|---|---|---|---|---|
| AAG | 202 | 120 (59%) | 27 (13%) | 14 (7%) | 0 |
| ATG (methionine) | 208 | 122 (59%) | 25 (12%) | 13 (6%) | 0 |
| The six leucine codons | 1,932 | 36 (2%) | 1,417 (73%) | 203 (11%) | 0 |
| AAA (lysine) | 258 | 0 | 1 | 4 | 189 (73%) |

AAG and ATG are nearly the same. At positions at least 90% one amino acid, AAG is at methionine 50 times and leucine once; the leucine codons are at methionine 9 times and leucine 483. This is the best evidence we have against leucine.

"Conserved" means one amino acid holds more than 60% of the weight at that position in a profile built from RefSeq species. The same species-wide position is counted once per genome; the counts cover 23 distinct methionine positions in the assembled genomes and 28 in all ten. The *Collimyces* row comes from assembling all 3.12 GB of its reads. The first version of this paper used a partial scan with a stricter read-depth rule and gave 5, 0, 3 and 6.

**Found in one genome, then looked for in its relatives.** *Rhizophydium* was the only one of 18,015 RefSeq mitochondrial records flagged for AAG. *Globomyces pollinis-pini* and *Boothiomyces macroporosus* came next, when we looked at its relatives. The other *Globomyces* and *Boothiomyces* strains, *Terramyces*, *Kappamyces*, *Collimyces* and *Operculomyces* were tested afterwards against the same profiles. Only PSC023, below, was predicted in public before its data were opened.

**A seventh genus agrees.** The first version of this paper had only a partial scan of *Operculomyces laminatus* RNA and left it out of the table (8 methionine positions, 0 lysine). We have now read the whole file (SRR5579326, 10.3 GB). Nine assembled pieces, 7 to 22 reads deep, could be assigned to the order without looking at AAG. They show AAG at 15 conserved methionine positions and no lysine position. Three of the 15 are positions where no other genome in this study has AAG. Scoring all 34 of its AAG codons, not only those at conserved positions, methionine fits best in all 2,000 resamplings, ahead of leucine and far ahead of lysine. Opposite its AAG codons, the other genomes of the order have ATG 74 times (chance gives 5) and AAA 4 times (chance gives 3). At most 55% of its codons match any known genome here, so stray reads from a known relative are unlikely. Another 33 pieces could not be assigned to any group. They hold 16 AAG codons with no clear meaning and are not counted.

**AAG trades places with the methionine codon, not the lysine codon.** This test ignores conserved positions. It lines up the same protein position in six genomes of the order and asks which codon sits opposite AAG when they differ. Codons with the same meaning trade places freely. AAG is opposite ATG 216 times, where chance gives 18, and opposite AAA 2 times, where chance gives 21. ATG was the best match among codons one letter away in all 300 resamplings of positions. In 201 ordinary fungal genomes the pattern is the reverse: AAA 5,508 times and ATG 31. The six genomes are related, so these are not 216 separate events: they fall at 52 protein positions. The test separates methionine from lysine. Leucine needs a different comparison, because its codons are all at least two letters from AAG, and AAG faces leucine codons 180 times. So we asked how often a leucine codon sits opposite each codon in these six genomes: 18% of the time for AAG, 11% for ATG and 72% for true leucine codons. AAG is far closer to methionine.

**A prediction published in advance held, narrowly.** We [posted a prediction](../predictions/2026-12-22_PSC023.md) for *Rhizophydiales* sp. PSC023, with the program fixed, before opening its reads. AAG came out at 4 conserved methionine positions and no lysine position; the rule needed 3. DNA from an alga in the same sample gave the ordinary meaning. The [full result](../predictions/2026-12-22_PSC023_result.md) lists two controls that turned out uninformative. This species is not in the table above.

**A copper-binding residue is affected.** In *Terramyces*, both *Boothiomyces* and both *Globomyces* genomes, AAG falls on the methionine of the cox2 motif `CSELCG..H..M`, a ligand of the CuA copper centre of cytochrome c oxidase. Lysine would not be expected to do that job. In *Globomyces*, AAG also falls on the methionine of the cox1 `HHM` motif.

**The nearest comparable relative has ATG.** *Homolaphlyctis polyrhiza*, in the same order, contains no AAG at any aligned position. At the 19 of these positions we could compare, it has ATG at 16.

**The RNA still says AAG.** We read a whole *Globomyces* RNA file (SRR6057014, 8.3 GB). Reads cover 15 of the 17 methionine positions. Of 5,717 codon readings there, 5,700 say AAG and 2 say ATG. Without atp9, which supplies most of them, it is 433 of 435 over 13 positions, with no ATG. This argues against the codon being edited to AUG in the messenger RNA. Leftover DNA in the sample is an unlikely explanation: DNA would cover all genes evenly, and here atp9 has thousands of reads per position while nad3 has none. That argument is good for atp9 and cob. Most of the other positions have 1 to 15 reads, so for them it is weaker. The *Operculomyces* data are RNA as well. (The first version gave 2,109 of 2,120 from a partial scan.) A read that spans two neighbouring positions is counted at both.

## What weakens the claim

1. **No protein data.** A search of the PRIDE archive found no proteomics from these fungi. Mass spectrometry of *Globomyces* or *Boothiomyces* mitochondria would settle the question.
2. **No tRNA found.** ARAGORN finds one tRNA-Met (anticodon CAU) and one tRNA-Lys (UUU) in most of these mitochondrial genomes, and no convincing CUU tRNA. The convincing nuclear CUU tRNAs are the ordinary lysine type, which unaffected relatives also have. The decoder may be a modified tRNA, or one we failed to detect. There is a second puzzle: a tRNA-Lys with anticodon UUU can normally read AAG as well as AAA, so something would have to stop it.
3. **Methionine versus leucine is less certain in *Globomyces* alone.** Lysine is excluded there at every threshold tried. If cox1 is left out, however, leucine scores slightly above methionine. In the other six assembled genomes, methionine stays the best call whichever gene is left out.
4. **The genomes are not all independent.** The two *Globomyces* genomes carry the same codon at 99% of shared positions, so they count as about one. The species also share ancestry, so the sites are not 120 separate events.
5. **Some relatives are uninformative.** *Batrachochytrium* and *Homolaphlyctis* have no AAG at the positions scored, and *Gorgonomyces* reads showed none either. We cannot say when the change happened.
6. **The literature search was not exhaustive.** Our first search missed Shulgina and Eddy (2023), so others may be missing too. We have since read the main text of the large 2026 survey of fungal mitochondria (PMC12802936). It does not mention AAG. Its supplement could not be downloaded.

We also tested and dropped one idea: G at position 37 of tRNA-Met looked unusual among chytrids but is common across fungi.

## Method in brief

Gene profiles were built from RefSeq mitochondrial genes with the codons best known to vary masked (TGA, ATA, AGA, AGG, AAA, TAA, TAG). AAG was read as lysine when building them, which works against the result, not for it. Genomes were translated in six frames without using their annotation and aligned locally to the profiles. In this step AAG and the other variable codons scored as neutral, so AAG could not influence its own alignment. Each codon was then tallied against the conserved amino acid at its position. *Collimyces* was tested directly from sequencing reads: a position was counted when at least 100 reads covered it and at least 80% agreed, using only the neighbouring amino acids to place the read.

The profiles include *Rhizophydium* itself among several thousand sequences, so it is not strictly independent of them.

## How to check it

`data/aag_every_conserved_position.tsv` lists all 202 conserved positions with AAG in the ten genomes, and `data/aag_codon_comparison.txt` and `data/aag_opposite_codons.txt` the comparisons with ATG and the leucine codons. `data/aag_sites.tsv` lists the 23 methionine positions found in the assembled genomes and the codon in each species. `data/operculomyces_contigs.tsv` lists every *Operculomyces* codon from the full scan, and `data/globomyces_rna_sites.tsv` the RNA readings at every *Globomyces* AAG. `data/collimyces_reads.tsv` and `data/operculomyces_reads.tsv` have the read counts from the earlier partial scans. `data/swap_test_rhizophydiales.tsv`, `data/swap_test_ordinary_fungi.tsv` and `data/neighbour_test_rhizophydiales.txt` have the codon-trading counts. The scripts are in `code/`. They expect a `work/` or `F:/GenomeHunt` folder for downloads and need their paths set before they run. `blind_reads.py` is the program exactly as fixed for the published prediction; `blind_reads_v2.py` is a later version that needs less memory.

The genomes were produced and deposited by other groups. Please cite the accessions above and their authors.
