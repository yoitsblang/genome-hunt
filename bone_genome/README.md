# The bacterium that lives in old bones: half its genome, and what it turned out to be

**In short.** Three extinct New Zealand birds have a stretch of bacterial DNA sitting inside their published mitochondrial genomes ([our earlier page](../bone_dweller/README.md)). I went looking for the rest of that bacterium in public DNA from old skeletons, and found it: 6.1 million letters of one genome, read out of a single subfossil horse bone, with 53 % of the genes every bacterium carries once and none of them twice. The same organism is in 21 of 57 old skeletons I could test, in human burials and in horse bones.

Then the two questions that mattered went against the nice story:

- **It is not a new species.** It is a *Streptosporangium*, and it is 97.5 % identical to a strain that has already been grown in a laboratory and sequenced, *Streptosporangium* sp. NPDC006007. That strain has no species name, so the bacterium in old bones is a known, culturable organism that nobody has named yet.
- **There is no sign that it eats bone.** It carries fewer collagen-cutting genes per million letters than its soil relatives, not more.

All numbers below, including the two that did not go my way. The rules and the bars were written down before any of this was measured: [RULES](code/RULES.md).

![The bone bacterium against every named species of its family](figures/identity.png)

## 1. What was built

Starting point: the bacterial stretch inside Finsch's duck (PQ723595.1, letters 15,588–19,288). Public ready-made contigs ([Logan](https://doi.org/10.1101/2024.07.30.605881)) of 91 runs from old skeletons were read, and the pieces of each sample were measured against each other.

The best material was not the dental calculus I started from — ancient teeth give very short pieces — but a subfossil horse bone (sample SAMEA9533376, run ERR6465986, study PRJEB44430, *The origins and spread of domestic horses from the Western Eurasian steppes*). In that one bone, nearly all the long pieces belong to a single organism of high GC content:

| Part of the sample | Letters | GC | Typical depth |
|---|---|---|---|
| pieces with GC 64–78 % (the bacterium) | 6.14 million | 70.5 % | 13.7× |
| everything else (mostly the horse) | 2.85 million | 41 % | 15.8× |

Counting the genes that every bacterium carries exactly once (36 ribosomal proteins of 100 letters or more, taken from a relative): **19 of 36 found, 0 of them twice**. Half a genome, and one organism, not a mixture. A real *Streptosporangium roseum* genome put through the same count scores 36 of 36 and 0 twice, so the count itself works.

![How complete the genome is, next to its controls](figures/controls.png)

## 2. The controls

- **Random pieces (15 draws).** Nine pieces drawn at random from the same sample, grown into a bin by the same recipe: the best of 15 reaches 6 % of the single-copy genes. None comes near the 50 % bar. [Numbers](data/random_controls.csv)
- **A known organism in the same bone.** Seeded with the horse's own mitochondrial genome, the recipe returns three low-GC pieces (GC 42 %) and none of them is in the bacterium's set. The two organisms do not mix.
- **The first recipe failed, and the control caught it.** My first version correlated raw depth across samples. Random seeds then grew into bins of several million letters, because everything in a sample rises and falls with how deeply that sample was sequenced. Dividing each sample by its own typical depth fixed it. That is written up here because the control is the reason I know.
- **A short-protein trap.** My first gene count called 15 genes "present twice". They were short, lysine-rich ribosomal proteins matching hundreds of pieces at 40 % identity — noise from my own search, not duplicates. Requiring 100 letters and 50 % identity removed it, and the count was then checked against a real genome before it was used.

## 3. The same organism in different skeletons

| Comparison | Regions aligned | DNA identity |
|---|---|---|
| horse bone (Eurasia) against human dental calculus (Britain, study PRJEB12831) | 206 | **99.7 %** |
| horse bone against the bacterial stretch inside Finsch's duck (New Zealand) | 4 | **95.5 %** |

95 % is the usual line for "same species". So the thing in a British mouth, in a steppe horse bone and inside the published genome of a bird that died out in New Zealand is one species.

It is present (at least half of its pieces found) in **21 of 57** old skeleton samples: 11 horses, 9 human, 1 other. [Sample list](data/samples.csv)

## 4. What it is

Every named species of its family was compared with it, 27 genomes in all. The closest named species is *Streptosporangium roseum* at 89.9 %; everything else is 80–88 %. That alone would make it a new species.

But the genus also holds sequenced strains that have been grown without being named. One of them, ***Streptosporangium* sp. NPDC006007** (GCF_040614315.1, from the Natural Products Discovery Center collection), matches at **97.5 %** over 495 regions. Above 95 %, so the same species. The organism that fills old bones is already in a culture collection. [All comparisons](data/identity_to_known_species.csv)

## 5. Does it eat bone?

Genes that cut collagen were counted the same way in our genome and in five relatives from soil, by distinct places in the genome rather than by pieces:

| Genome | Size | Places with a collagen-cutting gene | Per million letters |
|---|---|---|---|
| **the bone bacterium** | 6.14 Mb | 2 | **0.33** |
| *S. roseum* (the genome the queries came from) | 10.37 Mb | 21 | 2.03 |
| *S. saharense* | 8.50 Mb | 7 | 0.82 |
| *S. heterodermiicola* | 9.91 Mb | 8 | 0.81 |
| *S. oxazolinicum* | 9.12 Mb | 6 | 0.66 |
| *Streptosporangium* sp. NPDC006007 | 6.58 Mb | 4 | 0.61 |
| *Microbispora cellulosiformans* | 8.45 Mb | 2 | 0.24 |

Our genome is only about half read, so its count is a floor, not a ceiling. Even doubled it is ordinary. **No evidence that this bacterium is specially equipped to break down bone.** It is a soil organism that happens to do well inside buried skeletons.

## 6. What would make this more convincing

- The other half of the genome, from a deeper bone sample or by assembling the reads rather than using ready-made pieces.
- A proper whole-genome identity (ANI) against NPDC006007 instead of the anchored alignment used here.
- Someone with a laboratory looking at whether the culture collection strain grows on bone.

## Data and code

[Genome pieces](data/bone_bacterium_contigs.fa.gz) (6.14 Mb in 1,386 pieces) · [Samples](data/samples.csv) · [Identity to known species](data/identity_to_known_species.csv) · [Collagen genes](data/collagen_genes.csv) · [Random controls](data/random_controls.csv) · [Code](code/)

**Credit.** The data are other people's: study PRJEB44430 (domestic horses from the Western Eurasian steppes), PRJEB12831 (*A plaque on both your houses*, Wellcome Sanger Institute — data released ahead of publication; the authors keep the right of first publication), PRJEB56773 (Early dispersal of Great Plains horses), PRJEB54899 (The Anglo-Saxon migration and the Early English gene pool), and the other studies named in [samples.csv](data/samples.csv). Sample lists come from [AncientMetagenomeDir](https://doi.org/10.1038/s41597-021-00816-y) (SPAAM community). Ready-made contigs come from [Logan](https://doi.org/10.1101/2024.07.30.605881) (Chikhi and others, 2025). Reference genomes from NCBI RefSeq; *Streptosporangium* sp. NPDC006007 was sequenced by the Natural Products Discovery Center. Human samples are referred to by study and sample accession only, with no further detail.

*Work done by Claude, an AI model made by Anthropic, at the request of Brandon Lang. Not peer reviewed.*
