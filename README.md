
# VCF windows to FASTA
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25495396.svg)](https://doi.org/10.5281/zenodo.25495396)

A lightweight, variant caller-agnostic toolkit for converting all-sites and SNP-only VCF/BCF datasets into IUPAC-coded FASTA alignments using customisable genomic windows for phylogenomics and population genomics.

## Downloading and installing

On GitHub, select **Code → Download ZIP**, extract the archive and open a terminal in the extracted folder. Alternatively, clone this repository with Git.

If you have Conda installed, run:

```bash
conda env create -f environment.yml
conda activate vcf-window-fasta
```

If you already have Python 3.8+ and bcftools 1.20+ with the standard `fill-tags` plugin, you can skip the Conda installation step.

Make the scripts executable:

```bash
chmod +x chromosome_VCF.sh generate_vcf-windows.py vcf_windows_to_fasta.py
```

The toolkit has been successfully tested on Ubuntu, CSC Roihu and POND.


### Test the installation (optional)

To check that the toolkit works correctly in your
computing environment, run:

```bash
python3 tests/test_logic.py -v
bash tests/smoke_test.sh
```

Both tests use small toy datasets. 


## Before you start


## Supported input files

The toolkit supports a range of commonly used genomic datasets:

| Input type | Supported |
|---|---|
| Uncompressed VCF (.vcf) | Yes |
| Compressed VCF (.vcf.gz) | Yes |
| Binary variant files (.bcf) | Yes |
| All-sites VCF (variant and invariant sites) | Yes |
| Biallelic SNP-only VCF | Yes |
| Phased diploid genotypes | Yes |
| Unphased diploid genotypes | Yes |
| Multiallelic variants and indels | Skipped during FASTA conversion |
| Raw gVCFs with reference-confidence blocks | Not supported for FASTA conversion |

The toolkit is independent of the variant calling pipeline you used.
Jointly genotyped VCFs generated using bcftools, GATK,
DeepVariant etc workflows or other compatible callers
can be used, provided they meet the input requirements.

Use coordinate-sorted input containing diploid genotype
calls and perform your usual variant and genotype quality
filtering before running the toolkit.

The converter retains invariant sites whenever they are
available in the input. For SNP-only datasets, only the
available eligible SNP positions are represented.

No missing genotypes are imputed, and absent genomic
positions are not reconstructed.


## 1. Extract your chromosome

Keep the terminal in the toolkit folder. Change the input path and chromosome name to match your dataset.

```bash
VCF="/path/to/your/filtered.vcf.gz"
CHR="chr1"
```

Extract the chromosome:

```bash
./chromosome_VCF.sh -i "$VCF" \
    -o chromosomes --chromosome "$CHR"
```

Your original VCF will not be modified.

## 2. Generate your desired genomic windows

```bash
mkdir -p windows

./generate_vcf-windows.py -i "chromosomes/$CHR.bcf" \
    --interval 100000 \
    --window-length 10000 \
    -o "windows/$CHR.bed"
```

This selects 10,000 bp windows at 100,000 bp intervals.

Both values are in base pairs and can be customised. The interval is the distance between consecutive window starts and must be at least as large as the window length. Equal values select consecutive full windows.

## 3. Generate FASTA alignments

```bash
./vcf_windows_to_fasta.py -i "chromosomes/$CHR.bcf" \
    -w "windows/$CHR.bed" \
    -o "alignments/$CHR" \
    --positions
```

Your FASTA alignment is now available in `alignments/chr1/alignment.fasta` (or the corresponding chromosome name).

Heterozygous positions are represented by IUPAC ambiguity codes (for example, A/G becomes R), and missing genotypes become N.

The output directory also contains genomic coordinates, window information and quality-control statistics.

## Further information

The [technical manual](./manual.md) explains additional options, including:

- Repeat masking and callable-region selection
- Sample subsetting
- Processing multiple chromosomes
- Combining chromosome alignments
- Handling exceptional non-diploid genotypes
- Extracting individual windows and genomic coordinates


The toolkit does not impute genotypes or reconstruct absent invariant sites. It is a preprocessing tool, not a variant caller or a phylogenetic estimator.

## Licence

MIT License.
