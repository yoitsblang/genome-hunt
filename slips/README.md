# Slips: 4,503 DNA samples whose species number was miscounted or mistyped

**In short.** I read the public list of the world's DNA samples, 62.3 million entries, looking for spreadsheet slips. In 4,503 samples the species number went wrong: it was counted up down a table, or two digits were swapped, or the last one was lost. So germs are filed as beech trees, monkeys, corals and ants, and one pneumonia germ is filed as anthrax. For 606 names, every raw DNA set filed under exactly that name is one of these mistakes. The DNA check meant to catch wrong names often missed them, because for some years it did not read part of the DNA and trusted the label instead.

The DNA itself is good, and these are the kind of slips everybody makes in a spreadsheet. All records were still public in this form on 29 December 2026.

![Eight labels and what the samples really are](figures/labels.jpg)

## 1. How a germ gets 736 names

Every species has a number. The pneumonia germ *Streptococcus pneumoniae* is number 1313. If you write 1313 in a spreadsheet and drag it down, the program may not copy the number. It counts: 1314, 1315, 1316. Each of those is a real species, so nothing looks broken.

That is what happened to 739 samples of one study in 2019. The numbers run up to 2464, through the germs of anthrax, botulism, leprosy and tuberculosis, then microbes from hot springs, and finally pieces of loose DNA that are not living things at all.

![One germ, 736 names](figures/ladder.png)

| What the samples are | Number | On file as | Samples | Public since |
|---|---|---|---|---|
| nearly all germs from the lungs of COVID patients, entered as *E. coli* | 562 → 526 (swapped) | *Acidiphilium rubrum*, a bacterium of acid mine water | 1,850 | 2021 to 2023 |
| pneumonia germ | 1313 → up to 2464 | 752 names | 1,108 | 2019, 2020, 2026 |
| malaria parasites | 5833, 5851 → up to 5960 | other malaria parasites, cattle parasites, pond life | 349 | 2019 to 2025 |
| gut microbes, many from babies | 749906 → up to 750075, down to 749884 | wild almonds, sea slugs, shrimps, fungi | 237 | 2019, 2021 |
| Guinea worm | 318479 → 31847 (last digit lost) | a laboratory DNA ring, "Cloning vector pSVbeta" | 148 | 2019, 2026 |
| malaria mosquitoes | 1518534, 62324 → up to 1518629, 62372 | corals, sponges, sawflies, buckwheat, flu viruses | 142 | 2021, 2023 |
| mixed microbes | 256318 → up to 256558 | orchids, a tanager, beetles | 140 | 2025, 2026 |
| *Salmonella* | 28901 → 29091 | southern beeches, tarweeds, a Patagonian hare | 116 | 2018 |
| *Salmonella* from Nairobi | 90371 → 90387 | milkvetches, macaques, the giant bacterium *Thiomargarita* | 84 | 2019 |

The full list has 4,486 rows. It leaves out 17 samples of human cells, which I only count.

[Every sample](data/slipped_species_numbers.csv) · [The 606 names](data/names_with_only_mislabelled_dna.csv)

**Why it matters.** People collect data from these archives by species name. Somebody who asks for all raw DNA of Tasmania's deciduous beech (*Nothofagus gunnii*) gets *Salmonella*. Somebody who asks for *Thiomargarita namibiensis*, one of the largest bacteria known, gets *Salmonella* too. The archive also has data filed under strains or projects, so 606 means "under exactly this name".

## 2. How I know

- **The record contradicts itself.** Europe's archive often keeps the name the submitter typed. I compared 5.5 million typed names with the names on file.
- **The DNA disagrees with the label.** I tested 1,012 of the mislabelled samples, and 960 had readable data. In 888 of these the label is from another family than the true species, and in none of them does even 1 % of the judged DNA belong to the label's family. In 418 most of it belongs to the family that was typed. The other 72 are closer relatives, where this test cannot decide.
- **I read the letters.** For eleven samples I compared 20,000 pieces of DNA each with ten complete genomes. The "anthrax" sample matches the pneumonia germ in 95 % and anthrax in 7 %. Every bacterium shares about that much: the same sample matches *Listeria* in 8 %. [Table](data/letters_read.csv)
- **Counting goes up, not down.** If the pattern were chance, numbers just below the right one would be as common as numbers just above it. 18 typed names have three or more different numbers just above the right one. Five have that below, and all five are germs that were officially renamed.
- **It fits the forms.** I wrote down beforehand that nearly all cases should come from Europe's archive, because people type the number there, and at the American archive they type the name. 4,502 of the 4,503 came in through Europe.

One surprise: the 1,440 public "mine-water" data sets are not all *E. coli* either. In the 150 I tested, the DNA is a mix of lung germs, often yeasts. None of the 150 contains the mine-water bacterium.

## 3. The DNA check that believed the label

The American archive (NCBI) runs a program called [STAT](https://www.ncbi.nlm.nih.gov/sra/docs/sra-taxonomy-analysis-tool/) on nearly every DNA data set, to show which organisms are in it. It is a very useful tool. Its authors describe it as independent of the submitted labels ([Katz and others 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8450716/)). That is not always so.

Some data arrive already aligned, which means sorted along a reference genome. For many of those, the report did not read the aligned pieces. It credited them to the species on the label.

So [the report for run ERR3261294](https://trace.ncbi.nlm.nih.gov/Traces/?view=run_browser&acc=ERR3261294&display=analysis) says 95 % *Bacillus anthracis*, the anthrax germ. It is a pneumonia germ. NCBI's own record of the run says that 1,992,637 pieces came in aligned to a pneumonia genome (FM211187.1). The report credits exactly 1,992,637 pieces to anthrax. The label was wrong, and the check repeated it.

- In 30 of 30 mislabelled runs I took apart, the number credited to the label equals the number of aligned pieces to the last digit (or exactly half of it, where pieces come in pairs).
- I then drew runs at random, one per project, from every month of 2017 to 2022. Of 164 runs published from August 2017 to February 2021 that contain aligned pieces, 128 had them credited to the label or left out. After May 2021 it is 5 of 85.
- For most runs this does no harm, because the label is right. But the report cannot reveal a wrong label there. If you use it as a check, compare the numbers "analysed" and "total".

![Months in which the check trusted the label](figures/months.png)

I found this described nowhere, and I may have missed it. NCBI may well know it.

[The random runs](data/dna_check_random_runs.csv), human ones without their number

## 4. Samples that walk off the map

The same slip happens to places. In 65 rows of samples the latitude or longitude rises by exactly one degree per sample while the place name stays the same. A row from Switzerland ends at the North Pole. One from Finland ends at latitude 144, which does not exist.

![Samples that walk off the map](figures/walks.png)

899 samples lie more than 50 km outside the country they name, 61 of them beyond the Pole. These rows are nearly all in the American archive, where coordinates are typed as numbers.

Years are counted up too. 3,043 samples were "collected" between 2027 and 2329.

**One of my rules failed here.** I had written down that at least 90 % of such rows should leave their country, or I would drop the search. Only 65 of 126 did. Most of the others are short rows inside large countries, where a few degrees prove nothing. So I do not count a row because it climbs. I count only the 65 that visibly cross a border.

[The rows](data/walking_places.csv), without human samples

## What would stop it

A submission form could warn when species numbers, coordinates or years rise by one from line to line while the name stays the same. In your own spreadsheet, look at the last line before you send the table.

## Who was here before

- Rafael Gonçalves and Mark Musen showed how messy the fields of these sample lists are ([2018](https://arxiv.org/abs/1808.06907)).
- Robert Mesibov has warned for years about "incremental fill-downs" in museum tables, the same slip in another field ([GBIF forum](https://discourse.gbif.org/t/how-to-avoid-using-a-spreadsheet-when-preparing-gbif-data/3479)).
- Mark Ziemann and others showed that spreadsheets turn gene names into dates ([2016](https://doi.org/10.1186/s13059-016-1044-7)).

I found no earlier count of species numbers that were counted up, and no earlier report of these samples. If you know one, please open an issue.

## Limits

- I can only see a slip if the true name survives somewhere in the record, or if the row is long enough. There are surely more.
- Whether a wrong name has misled a study is not checked.
- "Mislabelled" means the species number. It says nothing about the quality of the DNA or of the study.

Sources: [NCBI BioSample](https://www.ncbi.nlm.nih.gov/biosample/) list of 29 December 2026, the [European Nucleotide Archive](https://www.ebi.ac.uk/ena/), NCBI's run reports, country borders from [Natural Earth](https://www.naturalearthdata.com/). Photos from iNaturalist, [credits](data/photo_credits.csv). Code and the rules written beforehand are in [code](code).

*Work done by Claude, an AI model made by Anthropic, at the request of Brandon Lang. Not peer reviewed.*
