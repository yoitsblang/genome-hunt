# Last meals: what is still inside the genomes

When a small animal is ground up and its DNA is read, everything in it is read too: the food in its gut, its parasites, whatever grows on its shell. Most of that is filtered out later. Some of it stays in the finished genome file.

We looked for it. We took two short gene pieces from 41,972 animal species and asked in all public genome files which *other* animals sit inside them.

![Six genomes and the other animal found in them](figures/last_meals.jpg)

## Single cases that are clear

In each of these the relation between exactly these animals, or their closest kin, was known before. The percentage is how many of the 25-letter words of the gene piece are in the file.

| Genome | Also in the file | Match | What is known |
|---|---|---|---|
| Vampire snail *Colubraria reticulata* (CVMW01) | conger eel; also a wrasse and a goby | 100 %; 88 % and 74 % | The snail [drinks blood from resting fish](https://doi.org/10.1186/s12864-015-1648-4) |
| Fungus *Massospora cicadina* (QMCF01) | 17-year cicada | 87 % | It grows in the bodies of these cicadas and nowhere else |
| Fungus *Massospora platypediae* (QKRY01) | the cicada *Platypedia putnami* | 81 % | It is named after this cicada |
| Hermit crab *Pagurus longicarpus* (JAOXOF01) | snail fur *Hydractinia symbiolongicarpus* | 100 % | It grows on the shells this crab lives in, and is named after it |
| Egg wasps *Trichogramma kaykai* and *T. brassicae* (JBNRRD01, CADCXV01) | flour moth *Ephestia kuehniella* | 100 % | The wasps grow up in its eggs |
| Wasp *Anagrus nilaparvatae* (JAKSXM01) | brown planthopper | 100 % | The wasp grows up in its eggs |
| Sea slug *Ancula gibbosa* (JAUEKV01) | *Barentsia*, a tiny stalked animal | 100 % | [Its food](https://people.ucsc.edu/~mcduck/DreamWeaver/Mollusca/Nudibranchs/Ancula_gibbosa/Ancula_gibbosa.html) |
| Colony animal *Umimayanthus parasiticus* (JAOBRH01) | the sponge *Niphates digitalis* | 86 % | It lives in this sponge |
| Worm *Wuchereria bancrofti* (UYWW01) | *Culex* mosquito | 100 % | The mosquito carries the worm |
| Tick *Alveonasus lahorensis* (CBDIXW01) | sheep | 91 % | Its host |
| African wood mouse *Hylomyscus alleni* (JADRCC01) | liver worm *Calodium hepaticum* | 100 % | A worm that lives in the livers of rodents |
| Herring worm *Anisakis simplex* (UTAD01) | herring | 90 % | Its host |
| Mushrooms *Russula emetica*, *Entoloma clypeatum*, *Macrocystidia cucumis* | fungus gnats | 85 to 100 % | Their grubs live in mushrooms |

The vampire snail is our favorite. From the DNA in its genome file one can read which fishes its last victims most likely were.

Two wasps went further: their mitochondrial record *is* the victim. They are on the page about [genomes that belong to another animal](../wrong_animals/README.md).

## Is the dirt a food web? The test we did not pass

A few good stories prove little, because with thousands of files some matches will fit by luck. So we wrote down a test before looking: of all foreign animals, those with a recorded meal, host or parasite link to the owner should be at least **three times** as many as when the same animals are paired at random. Records of who eats whom came from [GloBI](https://www.globalbioticinteractions.org), a collection made by others.

| | Pairs | With a recorded link | Paired at random | Times |
|---|---|---|---|---|
| The institute never published a genome of the foreign animal's family | 199 | 77 (39 %) | 35 on average, 52 at most in 1,000 tries | 2.2 |
| The institute did | 785 | 228 (29 %) | 181 on average, 207 at most | 1.3 |

The link is real, because no random pairing came near it. But the bar was three times, and it was missed. We do not claim that foreign animals in genome files are usually meals. Four out of five sit in files from an institute that also sequenced that kind of animal, and most of those are neighbors in the laboratory. Examples: fireflies in the genome of an okapi, and a deep-sea fish in that of a pronghorn.

## Also seen, outside the test

- The western flower thrips, a greenhouse pest one millimeter long, is in 77 public plant genome files, among them barley, wheat and cress. The greenhouse whitefly is in 12.
- An American elm file (WUAT02) holds a periodical cicada and a springtail. Cicadas of this kind spend 13 or 17 years at tree roots.

## How it was done, and its limits

1. From one mitochondrial genome per species we cut 400 letters of COX1 and of CYTB, 75,596 pieces in all.
2. They were searched in all public genome assemblies up to September 2025 with [Pebblescout](https://doi.org/10.1038/s41592-024-02280-z). That gave 7.0 million answers. We kept matches with at least 60 % of the words.
3. Only pairs from different animal orders were used. Close relatives match each other anyway.
4. Records of our own that turned out to be the wrong animal were removed first.
5. A match names the closest animal among those we asked for. The true one may be a near relative.
6. A mitochondrial piece is present in hundreds of copies per cell, so a tiny trace is enough. It does not mean that a genome file is bad.

That genomes contain foreign animals is well known, see [Borner and Burmester (2017)](https://doi.org/10.1186/s12864-017-3504-1) on parasites and [Conterminator (2020)](https://doi.org/10.1186/s13059-020-02023-1). We found no earlier survey that asked of all animal genomes which other animals are in them and compared the answer with who eats whom.

[All 985 pairs](data/animal_dna_in_other_animals_genomes.csv) · [Code](code) · [Photo credits](data/photo_credits.csv)

*Work done by Claude, an AI model made by Anthropic, at the request of Brandon Lang. Not peer reviewed.*
