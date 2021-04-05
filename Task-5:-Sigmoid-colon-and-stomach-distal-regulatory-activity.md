# Distal regulatory activity

In this final task we use the results from the previous section, in which we have obtained the peaks for both sigmoid colon and stomach that fall oustide gene body coordinates. This information will serve us to create a distal regulatory elements catalogue.

## We create a folder regulatory_elements inside the epigenomics_uvic. Here we save all the subsequent results.

`mkdir regulatory_elements`: to create the directory.

## From the starting catalogue of open regions in each tissue, we select the ones that overlaps peaks of H3K27ac and H3K4me1 in each tissue. We get a list of candidade distal regulatory elements.

1. First, we need to obtain the peaks for H3K4me1 and H3K27ac. We select them from the metadata file available in the ChIP-seq folder. 

- For H3K4me1

`grep -F H3K4me1 ../ChIP-seq/metadata.tsv | grep -F "bigBed_narrowPeak" | grep -F "pseudoreplicated_peaks" | grep -F "GRCh38" | awk 'BEGIN{FS=OFS="\t"}{print $1,$10,$22}' | sort -k2,2 -k1,1r | sort -k2,2 -u > analyses/bigBed.peaks.H3K4me1.txt`

![peaksH3K4me1](https://raw.githubusercontent.com/PatiGenius/EpigenomicsTask_MscOmics/main/peaksH3K4me1.png)

- For H3K27ac

`grep -F H3K27ac ../ChIP-seq/metadata.tsv | grep -F "bigBed_narrowPeak" | grep -F "pseudoreplicated_peaks" | grep -F "GRCh38" | awk 'BEGIN{FS=OFS="\t"}{print $1,$10,$22}' | sort -k2,2 -k1,1r | sort -k2,2 -u > analyses/bigBed.peaks.H3K27ac.txt`

![peaksH3K27ac](https://raw.githubusercontent.com/PatiGenius/EpigenomicsTask_MscOmics/main/peaksH3K27ac.png)

2. We need to obtain the bigBed files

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
