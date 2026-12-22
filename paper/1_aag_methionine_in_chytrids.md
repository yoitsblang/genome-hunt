# AAG appears to encode methionine, not lysine, in the mitochondria of Rhizophydiales fungi

**Status:** computational finding, not peer reviewed, no protein evidence yet.
**Who did it:** the analysis and text were produced by Claude, an AI model made by Anthropic, working at the request of Brandon Lang. No specialist has checked it. Corrections are welcome.
**Date:** 22 December 2026
**Corrected the same day:** the first version said we found no earlier report. That was wrong. See "Earlier work".

## Earlier work

Shulgina and Eddy (2023, *Bioinformatics*, [doi:10.1093/bioinformatics/btac802](https://doi.org/10.1093/bioinformatics/btac802)) got there first. Testing their program Codetta, they reported that "one chytrid mitochondrial genome had the lysine codon AAG predicted as methionine". They showed the codon at conserved methionine positions, said it might be a real reassignment, and asked for more confirmation. Their main text does not name the species.

What this work adds is that follow-up: the same signal in more genera of one order, raw-read checks, tests that do not depend on conserved positions, and a prediction published before the data were opened.

## Summary

In every genetic code NCBI lists (27 tables), the codon AAG means lysine. In the mitochondrial genes of six genera of chytrid fungi in the order Rhizophydiales, AAG instead sits where other species have methionine. Across nine genomes it falls at 105 strongly conserved methionine positions and at no strongly conserved lysine position. It also falls at 77 other conserved positions, none of them lysine. Lysine positions in the same genomes use AAA. In the other 753 fungal mitochondrial records tested the pattern is the reverse: 1,139 lysine positions and no methionine positions.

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
| **Total** | | **105** | **0** | **77** | **178** |

"Conserved" means one amino acid holds more than 60% of the weight at that position in a profile built from RefSeq species. The same species-wide position is counted once per genome; the counts cover 23 distinct methionine positions in the assembled genomes. The *Collimyces* row comes from assembling all 3.12 GB of its reads. The first version of this paper used a partial scan with a stricter read-depth rule and gave 5, 0, 3 and 6.

**It was a prediction, then a test.** *Rhizophydium* was the only one of 18,015 RefSeq mitochondrial records flagged for AAG. *Globomyces pollinis-pini* and *Boothiomyces macroporosus* came next, when we looked at its relatives. The other *Globomyces* and *Boothiomyces* strains, *Terramyces*, *Kappamyces*, *Collimyces* and *Operculomyces* were tested afterwards against the same profiles.

**A seventh genus agrees, on thin data.** RNA reads from *Operculomyces laminatus* (SRR5579326, partial scan) show AAG at 8 strongly conserved methionine positions and at no lysine position. Only 5 to 14 reads cover each one, so it is left out of the table. Its codons match no other genome here at more than 59% of positions, so stray reads from a known relative are unlikely.

**AAG trades places with the methionine codon, not the lysine codon.** This test ignores conserved positions. It lines up the same protein position in six genomes of the order and asks which codon sits opposite AAG when they differ. Codons with the same meaning trade places freely. AAG is opposite ATG 216 times, where chance gives 18, and opposite AAA 2 times, where chance gives 21. ATG was the best match among codons one letter away in all 300 resamplings of positions. In 201 ordinary fungal genomes the pattern is the reverse: AAA 5,508 times and ATG 31. The six genomes are related, so these are not 216 separate events: they fall at 52 protein positions. The test separates methionine from lysine. It cannot rule out leucine, whose codons are all at least two letters from AAG.

**A prediction published in advance held, narrowly.** We [posted a prediction](../predictions/2026-12-22_PSC023.md) for *Rhizophydiales* sp. PSC023, with the program fixed, before opening its reads. AAG came out at 4 conserved methionine positions and no lysine position; the rule needed 3. DNA from an alga in the same sample gave the ordinary meaning. The [full result](../predictions/2026-12-22_PSC023_result.md) lists two controls that turned out uninformative. This species is not in the table above.

**A copper-binding residue is affected.** In *Terramyces*, both *Boothiomyces* and both *Globomyces* genomes, AAG falls on the methionine of the cox2 motif `CSELCG..H..M`, a ligand of the CuA copper centre of cytochrome c oxidase. Lysine would not be expected to do that job. In *Globomyces*, AAG also falls on the methionine of the cox1 `HHM` motif.

**The nearest comparable relative has ATG.** *Homolaphlyctis polyrhiza*, in the same order, contains no AAG at any aligned position. At the 19 of these positions we could compare, it has ATG at 16.

**The RNA still says AAG.** In *Globomyces* RNA (SRR6057014, partial scan), 2,109 of 2,120 reads covering the methionine positions carry AAG and 2 carry ATG. Without atp9, which supplies most reads, it is 145 of 146 over 11 positions. This argues against the codon being edited to AUG in the messenger RNA.

## What weakens the claim

1. **No protein data.** A search of the PRIDE archive found no proteomics from these fungi. Mass spectrometry of *Globomyces* or *Boothiomyces* mitochondria would settle the question.
2. **No tRNA found.** ARAGORN finds one tRNA-Met (anticodon CAU) and one tRNA-Lys (UUU) in most of these mitochondrial genomes, and no convincing CUU tRNA. The convincing nuclear CUU tRNAs are the ordinary lysine type, which unaffected relatives also have. The decoder may be a modified tRNA, or one we failed to detect.
3. **Methionine versus leucine is less certain in *Globomyces* alone.** Lysine is excluded there at every threshold tried. If cox1 is left out, however, leucine scores slightly above methionine. In the other six assembled genomes, methionine stays the best call whichever gene is left out.
4. **The genomes are not all independent.** The two *Globomyces* genomes carry the same codon at 99% of shared positions, so they count as about one. The species also share ancestry, so the sites are not 105 separate events.
5. **Some relatives are uninformative.** *Batrachochytrium* and *Homolaphlyctis* have no AAG at the positions scored, and *Gorgonomyces* reads showed none either. We cannot say when the change happened.
6. **The literature search was not exhaustive.** Our first search missed Shulgina and Eddy (2023), so others may be missing too. We have since read the main text of the large 2026 survey of fungal mitochondria (PMC12802936). It does not mention AAG. Its supplement could not be downloaded.

We also tested and dropped one idea: G at position 37 of tRNA-Met looked unusual among chytrids but is common across fungi.

## Method in brief

Gene profiles were built from RefSeq mitochondrial genes with the codons best known to vary masked (TGA, ATA, AGA, AGG, AAA, TAA, TAG). AAG was read as lysine when building them, which works against the result, not for it. Genomes were translated in six frames without using their annotation and aligned locally to the profiles. In this step AAG and the other variable codons scored as neutral, so AAG could not influence its own alignment. Each codon was then tallied against the conserved amino acid at its position. *Collimyces* was tested directly from sequencing reads: a position was counted when at least 100 reads covered it and at least 80% agreed, using only the neighbouring amino acids to place the read.

The profiles include *Rhizophydium* itself among several thousand sequences, so it is not strictly independent of them.

## How to check it

`data/aag_sites.tsv` lists all 23 methionine positions and the codon in each species. `data/collimyces_reads.tsv` and `data/operculomyces_reads.tsv` have the read counts from the partial scans. `data/swap_test_rhizophydiales.tsv`, `data/swap_test_ordinary_fungi.tsv` and `data/neighbour_test_rhizophydiales.txt` have the codon-trading counts. The scripts are in `code/`. They expect a `work/` folder for downloads and need their paths set before they run.

The genomes were produced and deposited by other groups. Please cite the accessions above and their authors.
