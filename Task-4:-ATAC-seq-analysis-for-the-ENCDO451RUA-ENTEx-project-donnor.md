# ATAC-seq analysis

We perform all the steps needed to obtain the ATAC-seq peaks that are found to be outside the gene coordinates. These peaks will be used in task 5 to perform de distal regulatory elements catalogue.

## We move to folder ATAC-seq, and create folders to store bigBed data files and peaks analyses files. We organise them in a consistent way (as done for ChIP-seq)

We start from epigenomics_uvic directory. We move to the created ATAC-seq folder and generate the new folders.

`cd ATAC-seq`

`mkdir analyses`

`mkdir analyses/peaks.analyses`

`mkdir annotation`

`mkdir data`

`mkdir data/bigBed.files`

`mkdir data/bed.files`


## We retrieve from a newly generated metadata file ATAC-seq peaks (bigBed narrow, pseudoreplicated peaks, assembly GRCh38) for stomach and sigmoid colon for the donor ENCDO451RUA. 

1. First, we need to obtain the link that allow us to obtain the metadata file. From ENCODE project web, we look for the ATAC-seq information belonging to the ENCD0451RUA donnor, both for stomach and sigmoid colon tissues and GRCh38 assembly. 

We obtain a .txt file that contains the following link: “https://www.encodeproject.org/metadata/?type=Experiment&replicates.library.biosample.donor.uuid=d370683e-81e7-473f-8475-7716d027849b&status=released&assay_title=ATAC-seq&biosample_ontology.term_name=sigmoid+colon&biosample_ontology.term_name=stomach” 

We download the metadata.tsv using the next code:

`../bin/download.metadata.sh “https://www.encodeproject.org/metadata/?type=Experiment&replicates.library.biosample.donor.uuid=d370683e-81e7-473f-8475-7716d027849b&status=released&assay_title=ATAC-seq&biosample_ontology.term_name=sigmoid+colon&biosample_ontology.term_name=stomach”`

2. Second, we are now able to filter for the information we want:

`grep -F "bigBed_narrow" metadata.tsv |\
grep -F "pseudoreplicated_peaks" |\ 
grep -F "GRCh38" |\ 
awk "BEGIN{FS=OFS="\t"}{print $1, $10, $22}" |\
sort -k2,2 -k1,1r |\ 
sort -k2,2 -u > analyses/bigBed.peaks.ids.txt
`

We obtain the following ids:

- ENCFF28TUHP for sigmoid colon

- ENCFF762IFP for stomach

3. At this point, we have the id's and can obtain the bigBed files:

`cut -f1 analyses/bigBed.peaks.ids.txt |\
while read filename; do
  wget -P data/bigBed.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed"
done
`

![bigBed](https://raw.githubusercontent.com/PatiGenius/EpigenomicsTask_MscOmics/main/bigBedfiles_ATAC-seq.png)


4. We comprove that msd5 values match with the ones obtained:

` ../bin/selectRows.sh <(cut -f1 analyses/"$file_type".*.ids.txt) metadata.tsv | cut -f1,45 > data/"$file_type".files/md5sum.txt
  cat data/"$file_type".files/md5sum.txt |\
  while read filename original_md5sum; do 
  md5sum data/"$file_type".files/"$filename"."$file_type" |\
awk -v filename="$filename" -v original_md5sum="$original_md5sum" 'BEGIN{FS=" "; OFS="\t"}{print filename, original_md5sum, $1}' 
  done > tmp 
  mv tmp data/"$file_type".files/md5sum.txt
  awk '$2!=$3' data/"$file_type".files/md5sum.txt
done`

We obtain the md5sum.txt file, stored in data folder, and we can check the equality of the names.

`less data/bigBed.files/md5sum.txt`

![md5values](https://raw.githubusercontent.com/PatiGenius/EpigenomicsTask_MscOmics/main/md5values_ATAC-seq_bigBedfiles.png)

We can see that the names correspond to the ones stored in the bigBed.peaks.ids.txt

5. We transform the data to bedFiles:

`cut -f1 analyses/bigBed.peaks.ids.txt |\
while read filename; do
  bigBedToBed data/bigBed.files/"$filename".bigBed data/bed.files/"$filename".bed
done`

At this point, we can work with the bed files.

## For each tissue, we run an intersection analysis using BEDTools and report the following:

### The number of peaks that intersect promoter regions

`while read filename tissue; do 
  bedtools intersect -a annotation/gencode.v24.protein.coding.non.redundant.TSS.bed -b data/bed.files/"$filename".bed -u |\
cut -f7 |\ (només genes_id)
  sort -u > analyses/peaks.analyses/genes.with.peaks."$tissue".txt
done`

The total number of peaks that intersect promoter regions in each tissue is:

- Sigmoid colon: 14830 peaks that intersect promoter regions

![SigmoidPeaks](https://raw.githubusercontent.com/PatiGenius/EpigenomicsTask_MscOmics/main/simgoid_peaks.png)


- Stomach: 15029 peaks that intersect promoter regions

![StomachPeaks](https://raw.githubusercontent.com/PatiGenius/EpigenomicsTask_MscOmics/main/stomach_peaks.png)

### The number of peaks that fall outside gene coordinates (whole gene body).

1. We need to obtain the gene coordinates for the whole gene body from the primary assembly file (gencode.v24.primary_assembly.annotation.gtf)

`awk '$3=="gene"' annotation/gencode.v24.primary_assembly.annotation.gtf |\
cut -d ";" -f1 |\ 
awk 'BEGIN{OFS="\t"}{print $1, $4, $5, $10, 0, $7, $10}' |\
sed 's/\"//g' |\
awk 'BEGIN{FS=OFS="\t"}$1!="chrM"{$2=($2-1); print $0}' > annotation/gencode.v24.whole.gene.body.bed`

We save this file in the annotation folder.

2. Now, we can look for the number of peaks that fall outside gene coordinates by computing the next:

- For stomach:

`../bin/discardRows.sh <(cat analyses/peaks.analyses/genes.with.peaks.stomach.txt) <(cat annotation/gencode.v24.whole.gene.body.bed |\
cut -d "." -f1) > analyses/peaks.analyses/genes.stomach.outside.gene.coord.txt`

![StomachOutside](https://raw.githubusercontent.com/PatiGenius/EpigenomicsTask_MscOmics/main/peaks_outsidecoord_stomach_ATAC-seq.png)

- For sigmoid colon:

`../bin/discardRows.sh <(cat analyses/peaks.analyses/genes.with.peaks.sigmoid_colon.txt) <(cat annotation/gencode.v24.whole.gene.body.bed |\
cut -d "." -f1) > analyses/peaks.analyses/genes.sigmoid_colon.outside.gene.coord.txt`

![SigmoidOutside](https://raw.githubusercontent.com/PatiGenius/EpigenomicsTask_MscOmics/main/peaks_outsidecoord_sigmoid_ATAC-seq.png)

For both tissues, we find 60688 peaks outside genes coordinates.
We save both files in peaks.analyses folder within analyses directory.

At this point, we have obtained the peaks that fall outside gene coordinates, for the whole gene body (not only protein coding genes), and for both stomach and sigmoid colon tissues.
We can use this data for the following exercise, [Task 5](https://github.com/PatiGenius/EpigenomicsTask_MscOmics/wiki/Task-5:-Sigmoid-colon-and-stomach-distal-regulatory-activity). 