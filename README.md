# depth_ratio.py

Copy number of chromosomes from read depth, relative to a parent strain.

The script compares the read depth of one or more strains with the read depth of their parent strain, in windows along the genome. For a haploid parent, a ratio of 1 means one copy, as in the parent, and a ratio of 2 means two copies.

It was written for the report of Group B in the course SBI.07107 "Sequencing a genome" (University of Fribourg, autumn 2026).

## Requirements

Python 3 with pysam and matplotlib:

    pip install pysam matplotlib

## Usage

    python depth_ratio.py WT.bam A2c1.bam E17c2.bam H33c1.bam L51c1.bam

The first BAM file is the parent. Every other strain is divided by it. All BAM files have to be mapped to the same reference genome. An index (.bai) is not needed, because each file is read from start to end.

## Method

1. Primary alignments with a mapping quality of at least 30 are counted in windows of 5 kb. The sequence named `Mito` is left out.
2. Each count is divided by the median count of all windows of the same sample. This removes the difference in sequencing depth between the samples.
3. The value of each strain is divided by the value of the parent in the same window. Windows in which the parent has less than 25% of its median depth are left out.
4. The ratio of a chromosome is the median ratio of its windows, without six windows (30 kb) at each chromosome end.

## Output

- A table of the chromosome ratios on the screen. A row is flagged when a strain differs from 1 by more than 0.15.
- `depth_ratio_50kb.tsv`: the median ratio of every block of 50 kb (ten windows).
- `depth_ratio.png`: one strip per strain, each dot is a window of 5 kb.

Both files are written to the current folder.

## Data

The BAM files are not part of this repository.
