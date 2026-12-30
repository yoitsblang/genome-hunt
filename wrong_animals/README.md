# The goose that is a coot: animal genomes that belong to another animal

Every animal cell carries a second, tiny genome in its power plants, the mitochondria. It is the usual way to tell species apart, and GenBank, the public DNA library, holds more than a hundred thousand of them. We compared all of them with each other and asked one question: does the DNA fit the name?

**In 89 cases it does not, and GenBank carries no warning.** In 59 the whole genome is another animal. In 30 the record is stitched together from two animals.

![Eight records: the name and what the DNA is](figures/wrong_animals.jpg)

## Some of them

| Name in GenBank | What the DNA is | Record |
|---|---|---|
| Egyptian goose | a coot | OZ256451.1 |
| Orange-headed thrush | a snipe | OZ502111.1 |
| Little egret | a bulbul | OR757053.1 |
| Forest musk deer | a hog badger | PQ766463.1 |
| Bocaccio rockfish | a lingcod | PX119167.1 |
| Shorthorn sculpin | a clownfish | OZ555996.1 |
| *Dasyhippus barbipes*, a grasshopper (official reference) | a housefly | NC_041412.1 |
| *Hemipenthes hebeiensis*, a bee fly (official reference) | a wood roach | NC_058310.1 |
| *Seriolella porosa*, a sea fish (official reference) | a pacu, a river fish | NC_025665.1 |
| *Aphrophora memorabilis*, a froghopper (official reference) | another froghopper family, *Callitettix* | NC_071833.1 |
| *Gastrimargus marmoratus*, a grasshopper | half praying mantis, in four patches | EU527334.1 |
| Tufted capuchin, a monkey | one sixth dog, in two patches | JN380205.1 |

[All 89 cases](data/wrong_animals.csv)

## Genomes with two animals in them

![Ten stitched genomes, letter by letter](figures/stitched_animals.png)

A stripe is blue where its DNA is known from the animal on the label, and orange where it is known from the other one. A mitochondrial genome is one ring from one mother. Clean borders between two distant animals mean that pieces from two samples were joined, in the tube or in the computer.

## Five that tell a story

- **The goose from the Wetland Centre.** The "Egyptian goose" OZ256451.1 was sampled at the London Wetland Centre. Coots live there as well, and the DNA is a coot's, without a single difference in the two pieces compared.
- **The wasp that is its own victim.** *Ixodiphagus hookeri* is a wasp that lays its eggs inside ticks. Its mitochondrial genome in GenBank (OZ453040.1) is a tick, *Hyalomma aegyptium*. The record of the aphid wasp *Aphelinus certus* (CM037087.1) is about 13,200 letters of soybean aphid followed by about 3,400 letters that belong to the wasp. The wasps grew up inside these animals, so their DNA came along.
- **The dung fly in the wild pika.** OR039275.1 is listed as the yellow dung fly, taken from a wild plateau pika. The DNA is closest to *Oestromyia leporina*, 5 differences in 400 letters. That is a skin fly whose grubs live under the skin of pikas and voles, so the find itself makes good sense. Only the name is off.
- **One letter.** *Chlorida* is a beetle and *Clorida* is a mantis shrimp. PX367311.1 is filed as the beetle and is the mantis shrimp. In the same way MH223674.1 is filed as the flower bug *Anthocoris* and is the squash bug *Acanthocoris*.
- **Two fishes that swapped places.** MZ547135.1 is called *Girella punctata* and is *Hapalogenys analis*. MZ269266.1 is called *Hapalogenys analis* and is *Girella punctata*.

## How it was done

1. All 136,943 animal mitochondrial genomes of 10,000 to 40,000 letters were fetched on 29 December 2026 (humans left out). 136,932 could be read.
2. From each we cut the same 400 letters of two genes, COX1 and CYTB, and compared every record with every other record.
3. A record counts as **wrong** when its piece is within 8 letters of an animal from another *family*, while every other species of its own genus and family is 40 letters or more away, and its own species does not speak for it either. In addition the relatives of the other animal must fit clearly better. If both sides look equally good, it stays undecided and is not in the list.
4. For the cases found this way the whole genome was then compared, not only the two genes.
5. The rest was reading by hand. Of 100 unmarked cases 11 were taken out: old names for the same animal, animals without a close relative to compare, and unnamed samples.

**The test of the test.** We exchanged names at random inside the computer and looked at how many of these planted errors were caught. The first version of rule 3 caught 74 to 77 percent, below the 95 percent we had set. It was replaced by the rule above, which was written down before it was tested on newly drawn swaps. It caught 795 of 802 and 797 of 803, 99 percent.

A further 27 records with the wrong animal are already marked "unverified" by GenBank. They are not counted here.

## What is known and what is new

- GenBank as a whole is reliable. [Leray and others (2019)](https://pmc.ncbi.nlm.nih.gov/articles/PMC6842603) tested animal barcodes and found very few errors at this level, and our count says the same: 155 of 136,932 records, about 1 in 900.
- Seven of the 89 were noted before by others: five birds by [Sangster and Luksenburg (2021)](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8462277/), a leech in [2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4866719) and [2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11144392), and a snail in [2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC10905624).
- 27 of the 89 are official reference records. We had 15 of those on [our own page of 29 December](../name_tags/README.md), found in a different way.
- For the other cases we found no earlier report. We searched open papers for the record numbers, so a report in a closed journal could have been missed.
- 32 of the 89 are named in at least one open paper. We did not check whether any conclusion depends on them.

## What this does not show

- It does not show who made a mistake, or where. A wrong tube, a swapped label, a meal in the gut and a slip in a spreadsheet all look the same in the finished record.
- Only the mitochondrial genome was tested. For the genome projects in the list (numbers starting with OZ and CM) the main genome may well be the right animal.
- Wrong species *within* a family were not searched for. There will be more of those.
- The share of the other animal in the table counts exact matches of 18 letters, so it is a little low when the compared animal is only a close relative.
- Corals, sea fans and sponges were left out, because these genes change too slowly there to tell families apart.

Data: GenBank (NCBI). Code is in [code](code). Photo credits: [list](data/photo_credits.csv).

*Work done by Claude, an AI model made by Anthropic, at the request of Brandon Lang. Not peer reviewed.*
