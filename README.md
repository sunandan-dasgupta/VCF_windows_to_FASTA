**VCF/BCF window (at regular genomic intervals) to FASTA**

A lightweight toolkit for converting diploid VCF or BCF files into IUPAC-coded FASTA alignments using customisable genomic windows for phylogenomics and population genomics.

**Downloading and installing**
On GitHub, select **Code → Download ZIP**, extract the archive and open a terminal in the extracted folder. Alternatively, clone this repository with Git.

If you already have Conda installed, run these commands from the extracted folder:

```bash
conda env create -f environment.yml
conda activate vcf-window-fasta
chmod +x chromosome_VCF.sh generate_vcf-windows.py vcf_windows_to_fasta.py
```

If you already have Python 3.8+ and bcftools 1.20+ with the standard `fill-tags` plugin, conda environment creating step can be skipped. See the manual for installation on a cluster. I have deployed it in three different clusters and it should work on others too.

**1. Extract chromosomes**
Keep the terminal in the toolkit folder. Copy the following commands, changing only the input path and chromosome name to match your data. The example uses `chr1`; your VCF might use `1`, `LG01` or another name.

```bash
VCF="/path/to/your/filtered.vcf.gz"
CHR="chr1"
```

**2. Get your desired genomic windows**
```bash
mkdir -p windows
./generate_vcf-windows.py -i "chromosomes/$CHR.bcf" \
    --interval 100000 --window-length 10000 -o "windows/$CHR.bed"
```

This selects 10000 bp at 100000 bp intervals. Both values are in base pairs and you can set both to your need and preference. The interval is the distance between window starts, and must be at least the window length. Equal values select consecutive full windows.

**3. Generate the FASTA files for the genomic windows**
```bash
./vcf_windows_to_fasta.py -i "chromosomes/$CHR.bcf" \
    -w "windows/$CHR.bed" -o "alignments/$CHR" --positions
```

The FASTA alignment will now be ready in `alignments/chr1/alignment.fasta` (or the corresponding chromosome name). Heterozygote positions use IUPAC ambiguity codes (for example, A/G becomes R) and missing genotypes become N.


The more advanced options, such as repeat masking, sample subsetting, processing multiple chromosomes and chromosome concatenation, are explained separately in the technical manual.
