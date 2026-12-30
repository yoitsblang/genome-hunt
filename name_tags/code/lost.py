import csv,sys
O=sys.argv[1]
H=['sample','their_number','title_of_the_sample','right_species_number','label','label_number_as_filed','other_records_with_the_label']
R=[('SAMEA123450382','OG483',"Amphiprion clarkii (Clark's anemonefish)",80970,'Myoxocephalus scorpius (a sculpin)',8097,'mitochondrion OZ555996.1'),
('SAMEA123450418','OG379','Anampses lennardi (Blue-and-yellow wrasse)',1119050,'Erebia montana (a butterfly)',111905,''),
('SAMEA123450439','OG318','Dascyllus trimaculatus (Threespot dascyllus)',50790,'Penicillium janthinellum (a mold)',5079,''),
('SAMEA123450490','OG682','Dascyllus trimaculatus (Threespot humbug)',50790,'Penicillium janthinellum (a mold)',5079,'genome GCA_990208332.1'),
('SAMEA123450368','OG351','Lethrinus variegatus',1874220,'Chloebia gouldiae (Gouldian finch)','187422, an old number now merged into 44316','mitochondrion OZ556001.1'),
('SAMEA123450378','OG345','Trachinotus baillonii (Smallspotted dart)',443730,'Ranoidea cyclorhynchus (a frog)','44373, an old number now merged into 681237','mitochondrion OZ555990.1'),
('SAMEA123450483','OG671','Cephalopholis argus (Peacock cod)',309930,'Pangasianodon gigas (Mekong giant catfish)',30993,'genome GCA_990208390.1, mitochondrion OZ556212.1'),
('SAMEA118088057','V046','Vitis berlandieri (grape)',2983818,'Thermoanaerobacter sp. NA1 (a microbe; only the genome GCA_965260645.1 carries it)',298381,'genome GCA_965260645.1')]
c=csv.writer(open(O,'w',encoding='utf8',newline='')); c.writerow(H); c.writerows(R); print(len(R))
