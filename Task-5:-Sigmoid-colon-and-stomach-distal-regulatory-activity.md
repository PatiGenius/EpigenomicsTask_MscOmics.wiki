# Distal regulatory activity

In this final task we use the results from the previous section, in which we have obtained the peaks for both sigmoid colon and stomach that fall oustide gene body coordinates. This information will serve us to create a distal regulatory elements catalogue.

## We create a folder regulatory_elements inside the epigenomics_uvic. Here we save all the subsequent results.

`mkdir regulatory_elements`: to create the directory.

## From the starting catalogue of open regions in each tissue, we select the ones that overlaps peaks of H3K27ac and H3K4me1 in each tissue. We get a list of candidade distal regulatory elements.

**1. First, we need to obtain the peaks for H3K4me1 and H3K27ac. We select them from the metadata file available in the ChIP-seq folder. **

- For H3K4me1

`grep -F H3K4me1 ../ChIP-seq/metadata.tsv | grep -F "bigBed_narrowPeak" | grep -F "pseudoreplicated_peaks" | grep -F "GRCh38" | awk 'BEGIN{FS=OFS="\t"}{print $1,$10,$22}' | sort -k2,2 -k1,1r | sort -k2,2 -u > analyses/bigBed.peaks.H3K4me1.txt`

![peaksH3K4me1](https://raw.githubusercontent.com/PatiGenius/EpigenomicsTask_MscOmics/main/peaksH3K4me1.png)

- For H3K27ac

`grep -F H3K27ac ../ChIP-seq/metadata.tsv | grep -F "bigBed_narrowPeak" | grep -F "pseudoreplicated_peaks" | grep -F "GRCh38" | awk 'BEGIN{FS=OFS="\t"}{print $1,$10,$22}' | sort -k2,2 -k1,1r | sort -k2,2 -u > analyses/bigBed.peaks.H3K27ac.txt`

![peaksH3K27ac](https://raw.githubusercontent.com/PatiGenius/EpigenomicsTask_MscOmics/main/peaksH3K27ac.png)

**2. We need to obtain the bigBed files**

- For H3K4me1

`cut -f1 analyses/bigBed.peaks.H3K27ac.txt |\
while read filename; do
  wget -P data/bigBed.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed"
done`

- For H3K27ac

`cut -f1 analyses/bigBed.peaks.H3K4me1.txt |\
while read filename; do
  wget -P data/bigBed.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed"
done`

The results are the following:

![bigBedfiles_peaks](https://raw.githubusercontent.com/PatiGenius/EpigenomicsTask_MscOmics/main/bigBedfilespeaks.PNG)

**3. We may verify the md5 values**

`for file_type in bigBed; do

  ../bin/selectRows.sh <(cut -f1 analyses/"$file_type".peaks.*.txt) ../ChIP-seq/metadata.tsv | cut -f1,45 > data/"$file_type".files/md5sum.txt

  cat data/"$file_type".files/md5sum.txt |\
  while read filename original_md5sum; do 
    md5sum data/"$file_type".files/"$filename"."$file_type" |\
    awk -v filename="$filename" -v original_md5sum="$original_md5sum" 'BEGIN{FS=" "; OFS="\t"}{print filename, original_md5sum, $1}' 
  done > tmp 
  mv tmp data/"$file_type".files/md5sum.txt

  awk '$2!=$3' data/"$file_type".files/md5sum.txt

done`

![checkValues](https://raw.githubusercontent.com/PatiGenius/EpigenomicsTask_MscOmics/main/verify_md5_peaks.png)

We can see that they do correspond with the ones described above from the bigBed files.

**4. Now, we need to convert the bigBed files to bed files in order to be able to manipulate data and use the intersect functions from bedtools.**

- For H3K4me1

`cut -f1 analyses/bigBed.peaks.H3K4me1.txt |\
while read filename; do
  bigBedToBed data/bigBed.files/"$filename".bigBed data/bed.files/"$filename".bed
done`

- For H3K27ac

`cut -f1 analyses/bigBed.peaks.H3K27ac.txt |\
while read filename; do
  bigBedToBed data/bigBed.files/"$filename".bigBed data/bed.files/"$filename".bed
done `

At this point we have available 4 bed files, obtained for 2 histone marks (H3K4me1,H3K27ac) and 2 tissues (stomach, sigmoid colon).

Now we can perform the intersect between the obtained peaks falling outsinde genes coordinates and the peaks of each one of the marks both in stomach and in simgoid colon.

**5. Performing the intersect: from the starting catalogue of open regions (peaks obtained in task 4 ATAC-seq falling outside genes coordinates) we select those that overlap peaks of both histone marks in each tissue.**

- For sigmoid colon

`bedtools intersect -a ../ATAC-seq/analyses/peaks.analyses/genes.sigmoid_colon.outside.gene.coord.txt -b data/bed.files/ENCFF724ZOF.bed data/bed.files/ENCFF872UHN.bed -u |\
sort -u > analyses/peaks.analyses/genes.peaks.overlap.sigmoid_colon.txt`

![intSigmoid](https://raw.githubusercontent.com/PatiGenius/EpigenomicsTask_MscOmics/main/overlap_sigmoid.png)


- For stomach

`bedtools intersect -a ../ATAC-seq/analyses/peaks.analyses/genes.stomach.outside.gene.coord.txt -b data/bed.files/ENCFF844XRN.bed data/bed.files/ENCFF977LBD.bed -u |\
  sort -u > analyses/peaks.analyses/genes.peaks.overlap.stomach.txt`

![intStomach](https://raw.githubusercontent.com/PatiGenius/EpigenomicsTask_MscOmics/main/overlap_stomach.png)
