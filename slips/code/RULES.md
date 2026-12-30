# SLIPS: typing and spreadsheet mistakes in the world's list of DNA samples

Started 29 Dec 2026, 19:50, after the seven ocean samples whose species number had lost its last digit.
Data: NCBI BioSample dump of 29 Dec 2026 (all three archives, about 5 GB). Only labels are compared here, no DNA. So a find says "title and label do not agree", and the DNA is checked for a few.

## Written before the full list was read
Question 1, LOST DIGIT. The title of a sample names species X, the label is species Y in another genus, and Y's number is X's number without the last digit.
Question 2, OTHER TYPING SLIPS. The same, with one digit too many, one digit wrong, or two neighbouring digits swapped.
Question 3, COUNTED UP. A spreadsheet that is dragged down counts on by itself. At least 5 samples in a row (same submitter, same day, neighbouring sample numbers) whose species numbers go up by exactly 1 each, over species that have nothing to do with one another, or while the titles keep naming one species.
Question 4, the same count-up in the number of the host, in the coordinates (whole degrees up by 1) and in the collection year (up to years that had not come yet).
Control for 1 and 2: the same numeric relation in pairs made by shuffling titles and labels inside the same archive. Chance should give almost none.
Prediction: questions 1 to 3 hit almost only samples that came in through Europe's archive (SAMEA), because there people type the number. At NCBI (SAMN) they type the name.
Credit: whoever reported a case or the pattern first is named. Searches so far (29 Dec): no survey of this found; known neighbours: Goncalves and Musen on messy BioSample fields, Ziemann 2016 on gene names that Excel turned into dates.
Tone: nobody is blamed, no person or laboratory is named on a public page. Human samples: only counts, no private details.

## Added 29 Dec 2026, 20:52, after the first quarter of the list had been read, before the full result
What the first quarter showed: rows of numbers that go up by 1 are mostly honest. A laboratory registers 300 new strains at once and gets 300 numbers in a row. So a counted-up row only counts as a mistake if (a) the labels run through species that already had their own full names (no "sp. strain 17", no strain names), AND (b) the names in the labels are not in the titles or sample names, AND (c) the DNA, the title or the study says something else.
DNA proof: NCBI has sorted the reads of public runs by species with its own program (STAT, open per run). For every sample in a mistaken row with public reads: does the DNA belong to the family of the label, or to the organism the study is about? Firm = at least 50 identified reads per 100 fit the other organism's family and fewer than 1 in 100 fit the label's family. Control: the same question for samples from the same laboratories and days that are not in a row.

## Added 29 Dec 2026, 21:22: two things learned while testing
1. The records of the European archive often keep the name the submitter typed ("common name"). That is a proof inside the record: typed name and label can be compared for every sample. The census uses it. A row counts as counted up when, for one typed name in one batch, the labels sit at 3 or more different small distances ABOVE the right number (1 to 1,299). The same count BELOW the right number is the control.
2. NCBI's reading of the DNA (STAT) does not look at reads that came in already aligned. It books them under the label. So for those runs its table says "95 percent Tripsacum andersonii" although nobody looked at these reads. For the DNA test the reads booked directly on the label are taken out, and only the rest is judged. The limits stay: firm = at least 50 percent in the family of the typed organism, less than 1 percent in the family of the label, at least 200 reads judged.

## Question 4, places and dates: rules written before the full count (29 Dec 2026, 21:43)
First look at the rows found by the counting search showed place rows and year rows that climb by one. Before counting them over the whole list, these are the rules.
- PLACE ROW: at least 5 samples in a row (accession numbers one after another), one coordinate changes by exactly 1 degree each time with the decimals unchanged, the other coordinate stays the same or also changes by exactly 1, and the place text stays the same. The end of the row that fits the named country is taken as the true place.
- WITNESS: the named country. A sample counts as "walked out" only if its point lies outside the named country (borders widened by 50 km). If less than 90 % of the far ends are outside, the search does not work and is dropped.
- IMPOSSIBLE PLACE: latitude above 90 or longitude above 180, counted over all records, in a row or not.
- FUTURE DATE: the year of collection is later than the year in which the record itself was made or last released. Yearly sampling (2014 to 2018) is honest and is not counted.
- CONTROL: the same search with steps of exactly 1 but the decimals allowed to change (real transects), and rows going down.
- No person, laboratory or institute is named on a public page. Human samples: only counts.

### Result of question 4 (29 Dec 2026, 21:49)
- 62,302,674 records read; 12,452,914 with a readable place, 30,970,511 with a year.
- 158 place rows with 2,509 samples; 137 name a country; 126 start (or end) inside it. **The 90 % rule was NOT met: only 65 of 126 far ends lie outside the country.** Reason seen afterwards: most of the others are short rows inside big countries (China, Canada, India). So the row search alone proves nothing; only the 65 rows that visibly leave their country are counted, 899 samples outside by more than 50 km, 61 of them beyond the pole (latitude above 90).
- Impossible places: 36,201 samples (35,836 in Europe's archive), mostly latitude and longitude swapped or map-grid metres typed into the degree field. Not a finding of this study, only counted.
- Year of collection 2027 or later: 3,051 samples without the "9999" type (3,046 in Europe's archive).
