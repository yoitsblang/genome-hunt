# The bacterium in the extinct duck

Finsch's duck lived in New Zealand and is extinct. Its mitochondrial genome is in GenBank, read from an old bone. The last fifth of that record is not duck. It is a bacterium.

We then asked where else this bacterium has been seen. The answer is old skeletons: a cemetery in Mexico from about 1545, medieval graves in Ireland, a burial cave on Crete, and the ear bone of a Steller's sea cow, another extinct animal, from the other end of the Pacific.

**Since this page was written we have put half of that bacterium's genome back together** out of a subfossil horse bone, and identified it: a *Streptosporangium*, the same species as a strain already grown in a laboratory and never given a name. It also turns out to carry fewer collagen-cutting genes than its soil relatives, so there is no sign that it is built to eat bone. [The genome and the identification](../bone_genome/README.md)

![Three extinct birds and the bacterium in their DNA](figures/three_birds.jpg)

## 1. Three bird genomes with a bacterium inside

| Extinct bird | Record | Bacterial letters | What speaks for it |
|---|---|---|---|
| Finsch's duck, *Chenonetta finschi* | PQ723595.1 | 15,588 to 19,288 of 19,380 | 18 pieces of bacterial genes. One protein is 97 % the same as in *Streptosporangium roseum* over 168 building blocks, another 88 % over 127 |
| Scarlett's duck, *Malacorhynchus scarletti* | PQ723602.1 | 13,205 to 14,564 of 16,317 | Two bacterial genes, 60 % and 64 % the same as known ones |
| North Island goose, *Cnemiornis gracilis* | PQ723619.1 | 15,661 to 17,343 of 17,346 | One bacterial gene in four pieces, 42 to 48 % the same as known ones |

In GenBank the bacterial part of Finsch's duck is labelled as the control region, a stretch without genes that every bird has at this place. In Scarlett's duck it sits between two bird genes and takes the place of the end of one and the start of the other.

The three belong to a set of 42 genomes from a study of when New Zealand's birds arrived ([Lubbe and others, 2025](https://doi.org/10.1111/mec.17648)). The other 39 showed nothing. Reading DNA from bones this old is hard, and bones are full of bacteria. We could not read the full text of the study, so we do not know which parts of the genomes were used. If only the bird genes were used, these stretches change nothing in its dates.

## 2. The same bacterium in old bones around the world

![Dig sites with the same bacterium](figures/bone_map.png)

We cut the bacterial part of Finsch's duck into pieces of 200 letters and looked for them in 5.2 million public DNA samples of soil, water, guts and digs. To decide what counts as an old sample we used a list made by others, [AncientMetagenomeDir](https://github.com/SPAAM-community/AncientMetagenomeDir), and not our own judgment. The bar was written down first: the share of samples from that list had to be at least five times that of an ordinary soil species, with less than one chance in a thousand of luck.

| | Pieces with 5 or more answers | Answers | On the list of old samples | Mean share |
|---|---|---|---|---|
| Bacterium of Finsch's duck | 18 | 10,970 | 723 | 11.3 % |
| Ordinary soil species, *S. roseum* | 39 | 12,874 | 61 | 0.2 % |

The bar was passed: more than 50 times the share, and none of 20,000 random shuffles came near it.

**Where in the old samples?** Among those that gave any answer at all, 43 of 195 teeth and bones carry at least 3 of the 18 pieces. For old dental plaque it is 1 of 163, for old mud, ice and soil 1 of 207, for old dung 0 of 30. The ordinary soil species reaches 1 of 195 in teeth and bones. This comparison was made after the test above, so it was not announced beforehand.

So this is a bacterium, or a small group of close relatives, that lives in buried bones and teeth. The 31 sites lie in 14 countries and cover about 300 to 9,200 years. It also shows up in the genome of [Steller's sea cow](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_013391785.1/), read from an ear bone from Bering Island: 7 pieces, up to 61 % of their words.

Its closest known relatives belong to the genus *Streptosporangium*, thread-forming soil bacteria. Buried bone is eaten away by microbes, and which ones do it [is still not settled](https://doi.org/10.1371/journal.pone.0340244). That recent study of medieval bones from Norway points to thread-forming bacteria too, mostly *Streptomyces*. Whether the one from the duck eats bone or only lives there cannot be seen from its DNA alone.

## 3. Other animal genomes with a bacterium inside

The birds came out of a search through all 136,943 animal mitochondrial genomes in GenBank. Five more carry a piece of a bacterium and have no warning: a crab, a moss animal, a butterfly, a planthopper, and a shrimp from cold Lake Titicaca whose genome holds a piece of *Thermus*, a germ of hot springs that is also used in every laboratory that copies DNA. A sixth case is already marked by GenBank as unverified and is worth a smile: the "wood frog" PV748171.1 is a bacterium from the first letter to the last.

[The list](data/genomes_with_bacterial_pieces.csv)

## How the search worked, and where it failed

1. A reader trained on 83 bacterial genomes looked for stretches that read like a bacterium. In planted tests it found 91 % of pieces of 300 letters.
2. Each stretch was translated and compared with the proteins of 103 bacteria. None of 146 ordinary animal stretches passed this test.
3. A first version of step 2 asked whether a stretch is also found in soil samples. It failed its own control, because 44 of 146 ordinary animal stretches are found there as well. It was dropped.
4. Eleven of 801 scrambled stretches passed step 2, all of very simple composition. A filter against such stretches was added after seeing this.
5. Short pieces are often missed (half of those with 200 letters), so the list is a lower limit.
6. Some matches turned out to be the other way round: jellyfish, clam or salamander DNA inside bacterial records. Those animals were taken off the list.

## What this does not show

- It is not a complete genome of the bacterium. We have about 3,700 letters of it.
- "The same" means that a fifth or more of the 25-letter words of a piece are found again. That fits one species or close relatives.
- Europe leads the map because most digs with public DNA are in Europe. Horses, bears and sea otters from old bones gave matches too, but they are not on the outside list and are not counted.
- The search tool covers public samples up to the end of 2023.

## Credits

The search tool is [Pebblescout](https://doi.org/10.1038/s41592-024-02280-z) by Shiryev and Agarwala (NCBI). The list of old samples was built by the [SPAAM community](https://doi.org/10.1038/s41597-021-00816-y). That bacteria end up in genome records is well known, see [Conterminator](https://doi.org/10.1186/s13059-020-02023-1). That thread-forming bacteria grow in old bone was seen before, for example [in a Neanderthal bone](https://doi.org/10.1371/journal.pone.0062799) and in [graves in Poland](https://doi.org/10.1093/gigascience/gix044). We found no earlier note about these three birds, and none about this bacterium being shared between them and human graves.

Data: [dig sites](data/dig_sites.csv), [the pieces we asked for](data/pieces_asked.fa). Drawing of Finsch's duck: H. Glyn Young, Simon J. Tonge and Julian P. Hume, CC BY-SA 3.0. Map: Natural Earth.

*Work done by Claude, an AI model made by Anthropic, at the request of Brandon Lang. Not peer reviewed.*
