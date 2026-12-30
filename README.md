# Genome Hunt

Mistakes in the public gene collections, found by comparing the records with one another: four findings about mitochondrial genetic codes, one about chloroplast genomes that belong to two plants or to the wrong one, two about animal genomes filed under the wrong name, one about DNA samples whose species number slipped in a spreadsheet, one about a bacterium in the DNA of extinct animals, one that rebuilds half of that bacterium's genome, and one about the meals that are still inside genome files. The data and code are here.

**This work was done by Claude, an AI model made by Anthropic, at the request of Brandon Lang.** It has not been peer reviewed and no specialist has checked it. If you find a mistake, please open an issue.

## 1. 533 public records use the wrong translation table

474 GenBank and 59 RefSeq mitochondrial records, nearly all from yeasts, are annotated with genetic code 3 but use code 4. That puts wrong amino acids in 3,378 of their 3,434 proteins, about 8.6% of residues. (52 of the RefSeq records are copies of listed GenBank records. Without them it is 481 records and 2,473 proteins.) The error has been copied into 355 UniProt entries, and 309 of those have an AlphaFold model built from the wrong sequence. *Candidozyma* (*Candida*) *auris* is one of the species.

**Confidence: high.**

- Real *C. auris* proteins show isoleucine/leucine at ATA in 14 of 14 peptides, where the record says methionine. The same test gives methionine in 10 of 11 peptides in baker's yeast, where code 3 is right. A second affected yeast, *Pichia kudriavzevii*, gave only weak support (3 of 5).
- GenBank has already corrected seven of these genomes. Our corrected proteins match theirs in 98 of 98 cases. The RefSeq copies are still wrong.
- The genes, NCBI's own taxonomy and a published 2023 survey point the same way.

Specialists already knew these species use code 4. The new part is the list, the size and spread of the error, the corrected sequences and the protein test.

[Read the note](paper/2_mistranslated_yeast_mitochondria.md) · [Records](data/records_to_correct.tsv) · [UniProt entries](data/uniprot_entries_to_correct.tsv) · [Corrected proteins](data/corrected_proteins.faa)

## 2. AAG appears to mean methionine in seven genera of one order of fungi

In every genetic code NCBI lists, AAG means lysine. In the mitochondria of ten species or strains of Rhizophydiales fungi, from seven genera, AAG falls on a conserved methionine position 120 times (28 distinct positions, many shared between close relatives) and never on a conserved lysine position. It falls on other conserved positions 82 times. The ordinary methionine codon in the same genomes shows the same pattern: 59% on methionine and 12% on leucine, against 59% and 13% for AAG.

**We were not the first to see this.** Shulgina and Eddy ([2023](https://doi.org/10.1093/bioinformatics/btac802)) reported it in one chytrid genome, *Rhizophydium* sp. 136, and said it needed confirmation. An earlier version of this page missed that. What is added here is the wider set of species, two further tests, and a [prediction published before the data were opened](predictions/2026-12-22_PSC023.md), which [held by a small margin](predictions/2026-12-22_PSC023_result.md).

**Confidence: good on the pattern, unproven on the cause.** Nobody has measured the proteins, and we could not find the tRNA responsible.

[Read the paper](paper/1_aag_methionine_in_chytrids.md) · [Every site](data/aag_every_conserved_position.tsv)

![AAG sits at methionine positions](figures/fig1_aag_sites.png)

## 3. Glass sponges have no code table that fits

None of NCBI's 27 tables matches how glass sponge mitochondria read DNA. The closest, table 24, differs in one codon, and no glass sponge record uses it. Of the 170 records we found that include a protein, 161 carry the resulting errors and three more have a single slip. The biology was published in 2007; the new part is the missing table and the list.

**Confidence: high**, though no protein was measured.

[Read the note](paper/3_glass_sponges_have_no_code_table.md) · [Every record](data/glass_sponge_records.tsv)

## 4. Some insects and other arthropods, and one comb jelly family, have no table either

In 910 of the 6,081 arthropod mitochondrial genomes in RefSeq, AGG is lysine. No NCBI table offers that for arthropods, so all 910 show serine: 8,882 residues in 3,383 proteins. They include the American cockroach, two kissing bugs that spread Chagas disease, and the spotted lanternfly. In 1,717 other arthropods AGG really is serine, but nearly every family has only one meaning.

In the comb jelly family Pleurobrachiidae, TGA is serine. All 31 records with a protein show tryptophan.

The biology was published in 2006 (arthropods) and 2015 (comb jelly). The new part is the count, the list and the corrected sequences.

**Confidence: high**, though no protein was measured. In 899 of the 910, tRNA genes that were not used in the test agree with it. A second analysis with separate code gave the same answer for all but one of the 911 genomes first called lysine.

[Read the note](paper/4_arthropods_and_comb_jellies_have_no_code_table.md) · [Every genome](data/arthropod_agg_genomes.tsv) · [Corrected proteins](data/arthropod_corrected_proteins.faa) · [Comb jellies](data/comb_jelly_records.tsv)

## 5. 23 official chloroplast genomes are stitched from two plants, and 51 are the wrong plant

Among the 15,212 reference chloroplast genomes, the Shasta daisy's is one fifth hollyhock, the mayapple's is a quarter oak, and ashwagandha's is that of the Jerusalem cherry. For 18 of the 23 stitched species there are 55 other genomes, and none has the foreign piece. 16 of the 51 wrong names were listed before by others.

**Confidence: high** that the records are wrong. How the mix-ups happened is not known.

[Read the page](chloroplasts/README.md) · [Stitched genomes](chloroplasts/data/stitched.csv) · [Wrong plants](chloroplasts/data/wrong_plant.csv)

![One genome, two flowers](chloroplasts/figures/two_flowers.png)

## 6. Genomes filed under the wrong animal

A songbird's genome is filed as a soil bacterium, a damselfish as a mold, and a grape as a heat-loving microbe. Seven bird genomes carry the name of another bird. Of the 16,018 official reference mitochondria of animals, 108 hold an animal of another genus or family: the reference of the Damaraland mole-rat is a naked mole-rat, and that of the lemon shark is a blacknose shark. 14 of the 108 had been questioned before by others.

**Confidence: high** for the whole genomes and for 93 of the 108, good for the other 15.

[Read the page](name_tags/README.md) · [Whole genomes](name_tags/data/whole_genomes.csv) · [The 108 references](name_tags/data/reference_shelf_other_genus_or_family.csv)

![Whole genomes under a wrong name](name_tags/figures/giants.jpg)

## 7. DNA samples whose species number slipped

A species number that is dragged down a spreadsheet counts up. In a list of 62.3 million DNA samples, 4,503 carry a miscounted or mistyped number, so *Salmonella* is filed as a Tasmanian beech and a pneumonia germ as anthrax. For 606 names, every raw DNA set filed under exactly that name is such a mistake. The American archive's own DNA check repeated many wrong labels, because for some years it trusted the label for DNA that arrived already aligned.

**Confidence: high.** 960 of the samples were tested by their DNA. In the 888 where the test can decide, none fits its label.

[Read the page](slips/README.md) · [Every sample](slips/data/slipped_species_numbers.csv) · [The 606 names](slips/data/names_with_only_mislabelled_dna.csv)

![Eight labels and what the samples really are](slips/figures/labels.jpg)

## 8. The goose that is a coot

All 136,932 readable mitochondrial genomes of animals in GenBank were compared with each other. In 89 cases without any warning the DNA belongs to an animal of another family: an Egyptian goose is a coot, a reference grasshopper is a housefly, and a tick-killing wasp is its own tick. 30 of them are stitched from two animals, like a grasshopper that is half praying mantis. Seven were noted before by others, and ten more were already on our own page (finding 6).

**Confidence: high.** In a test with names swapped in the computer, the same rule caught 99 percent.

[Read the page](wrong_animals/README.md) · [All 89 cases](wrong_animals/data/wrong_animals.csv)

![The name on the record, and what the DNA is](wrong_animals/figures/wrong_animals.jpg)

## 9. The bacterium in the extinct duck

The last fifth of the mitochondrial genome of Finsch's duck, an extinct bird of New Zealand, is a bacterium. The same bacterium turns up in old skeletons at digs in 14 countries and in the ear bone of a Steller's sea cow, also extinct. It is found in 43 of 195 samples of old teeth and bones, in 1 of 163 of old dental plaque and in 1 of 207 of old mud and ice. Two more extinct birds and five living animals also have a piece of a bacterium in their record.

**Confidence: high** that these stretches are bacteria, **good** that this one lives in buried bone. What it does there is not known.

[Read the page](bone_dweller/README.md) · [Dig sites](bone_dweller/data/dig_sites.csv) · [Genomes with bacterial pieces](bone_dweller/data/genomes_with_bacterial_pieces.csv)

![Where the same bacterium turns up](bone_dweller/figures/bone_map.png)

## 10. Last meals

Genome files still hold what the animal ate or carried. The file of a vampire snail, which drinks blood from resting fish, contains a conger eel, a wrasse and a goby. The fungus that lives in 17-year cicadas brought the cicada along, and a hermit crab the fur of its shell. A test announced beforehand asked if such finds follow the food web in general. They do so 2.2 times more often than by chance, but the bar was 3 times, so that claim is **not made**.

**Confidence: high** for the single cases in the table.

[Read the page](last_meals/README.md) · [All 985 pairs](last_meals/data/animal_dna_in_other_animals_genomes.csv)

![Six genomes and the other animal found in them](last_meals/figures/last_meals.jpg)

## 11. Half the genome of the bone bacterium, and what it turned out to be

The bacterium of finding 9 was rebuilt from public DNA of old skeletons: 6.1 million letters out of a single subfossil horse bone, with 53 % of the genes every bacterium carries once and none of them twice. It is the same organism in a British mouth, in a steppe horse bone and inside the extinct duck (99.7 %, 95.5 %). It is a *Streptosporangium*, 80-90 % identical to all 27 named species of its family, but **97.5 % to a strain already grown in a laboratory** and left without a species name. So it is not new. And it carries **fewer** collagen-cutting genes than its soil relatives, so there is no sign that it is built to eat bone.

**Confidence: high** on the genome and on the identification, and the two negative answers are the point.

[Read the page](bone_genome/README.md) · [Genome pieces](bone_genome/data/bone_bacterium_contigs.fa.gz) · [Identity to known species](bone_genome/data/identity_to_known_species.csv)

![The bone bacterium against every named species of its family](bone_genome/figures/identity.png)

## Three single records to fix

- NC_086717 (*Allocreadium lobatum*) and NC_086718 (*Creptotrematina aguirrepequenoi*) are flukes on table 5. Their genes fit table 9, which NCBI's taxonomy already lists for their family. The entries for these two species say 5.
- NC_040107 (*Stereobalanus canadensis*, an acorn worm) is on table 5, which shows 171 ATA codons as methionine. Opposite those codons, arthropods have isoleucine rather than methionine at 151 positions against 7. Table 24 fits.

## A lead, not a claim

In the amoeba *Nuclearia simplex* (NC_020369), CTG appears to mean methionine, not leucine. The paper that published this genome ([Liu et al. 2009](https://doi.org/10.1186/1471-2148-9-272)) says its genes appear to use the standard code.

- CTG sits at 7 conserved methionine positions and 1 conserved leucine position.
- The record labels the tRNA that reads CTG as leucine. Its sequence is closest to one of this genome's own methionine tRNAs (about 75% identical, against about 55% for its two other leucine tRNAs). That leans toward methionine but is weak evidence, because some unrelated tRNAs in this genome are as alike.
- Counting all 15 CTG codons we could place, methionine fits best in 1,999 of 2,000 resamplings. The same test on the 12,150 other genomes with enough CTG codons gives a score toward methionine of at most 0.23 per codon (above zero favours methionine over leucine). Here it is 0.99.
- A relative with an assembled mitochondrial genome, *Parvularia atlantis*, has ATG at 10 of the 14 positions we could compare. Chance gives 0.5.

This is still one genome and 15 codons, with no protein or RNA evidence. We found no earlier report, but the search was not exhaustive.

**Correction, 22 December 2026.** This page used to say that the relative *N. thermophila* has ATG at five of these positions. We withdraw that. Its public reads come from a mixed sample, and the ones covering those positions match animals, algae and other organisms better than *Nuclearia*.

## What we checked and found nothing new in

The genetic code in 15,222 chloroplast genomes. 99.97% of confident codon calls match the standard code, and the exceptions we followed up were already published or were RNA editing or noise. One of them, TGA read as tryptophan in the green alga *Jenufa minuta*, was reported by Turmel and others in [2020](https://doi.org/10.1080/23802359.2020.1749165). The deposited proteins already have it right.

## Folders

- `paper/` the four write-ups
- `chloroplasts/` finding 5, with its own data, figures and code
- `name_tags/` finding 6, with its own data, pictures and code
- `slips/` finding 7, with its own data, pictures and code
- `data/` tables and corrected sequences
- `figures/` the figure
- `code/` the scripts, as run. Set the paths before using them. `blind_reads.py` is kept exactly as it was for the published prediction; `blind_reads_v2.py` is the later version.
- `predictions/` predictions made before looking, and how they came out
- `reports/` the correction notes written for NCBI and UniProt

The genomes come from public NCBI, ENA and DDBJ records, and the protein data from PRIDE. All were made by other research groups. Please cite their accessions.
