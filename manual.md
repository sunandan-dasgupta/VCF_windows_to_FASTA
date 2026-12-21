# VCF Window to FASTA — detailed user manual

[Back to the quick start](../README.md) 

A small, dependency-light toolkit for preparing reference-coordinate phylogenomic alignments from jointly genotyped, diploid nuclear/autosomal VCFs or BCFs. 

## 1. Requirements and installation

Linux, Bash, Python 3.8+ (standard library only), and bcftools 1.20+ with the standard `fill-tags` plugin. Recent versions of bcftools support the explicit POS overlap options used here. No Python packages, R, bedtools or Slurm are required. The tools do not install or run CASTER itself.

For example, with conda/mamba:

```bash
conda create -n vcf-windows -c conda-forge -c bioconda 'bcftools>=1.20' 'python>=3.8'
conda activate vcf-windows
```

On a cluster use an existing bcftools/Python module or environment instead. Check:

```bash
bcftools --version
python3 --version
bcftools plugin -l | grep -x fill-tags
```

Unzip the distribution and use the scripts directly from its directory, or install to a user local bin directory:

```bash
mkdir -p "$HOME/.local/bin"
install -m 755 chromosome_VCF.sh generate_vcf-windows.py vcf_windows_to_fasta.py "$HOME/.local/bin/"
export PATH="$HOME/.local/bin:$PATH"
```

Add the export to your shell startup file if desired. All scripts have `--help`.


## 2. Inputs

- Coordinate-sorted, joint-called VCF or BCF with hard `FORMAT/GT` genotypes for multiple specimens. Either a per position all-sites VCF or a SNP-only VCF is acceptable for conversion.
- Diploid autosomes; select these explicitly. No inference of sex chromosomes! Contig IDs must match exactly across the VCF, BED and reference index.
- Biallelic single-nucleotide records (A/C/G/T) and reference-only records (`ALT=.`) are retained. Indels, MNPs, other non-ACGT alleles and multiallelic records are skipped and counted. No automatic decomposition of multiallelic variants. If such variants matter, normalize/filter upstream and examine the effect. Duplicate eligible records at the same position cause an error rather than arbitrarily choosing one.
- Phased and unphased diploid GTs are supported. Phase is deliberately not retained in this one_sequence_per_individual representation. Any partial or complete missing genotype becomes N; a single missing GT (`.`) is also accepted. Valid non-diploid GTs at eligible sites are rejected by default. The optional `--non-diploid missing` policy masks well-formed non-diploid calls as N and counts them; malformed calls and invalid allele indices remain errors. The program does not infer GTs from PL/GL/GP, phase genotypes or substitute a reference allele for missing genotypes.
- Raw gVCFs containing reference-confidence blocks are not supported for FASTA conversion. These must first be jointly genotyped and exported as per-position VCF records.
- There is no default missingness or minor allele frequency filter.

## 3. Workflow overview

```text
joint-called, quality-filtered VCF/BCF
           |
           | chromosome_VCF.sh (optional sample subset / BED mask)
           v
indexed per-chromosome BCFs
           |
           | generate_vcf-windows.py (physical reference grid)
           v
one BED3 file per chromosome
           |
           | vcf_windows_to_fasta.py (explicit diploid GT → IUPAC)
           v
one multi-sample FASTA per chromosome + coordinate and QC tables
```

### Step 1. Split chromosomes (optional masking)

```bash
chromosome_VCF.sh -i filtered.vcf.gz -o chromosomes \
    --chromosomes autosomes.txt --threads 4
```

`autosomes.txt` contains one **exact VCF contig ID per line**, in the desired order. Example:

```text
chr1
chr2
chr3
```

The script also accepts plain `.vcf` and `.bcf`. With an existing `.csi` or `.tbi` index the source is read directly. Otherwise the script makes a temporary indexed BCF in the output directory; ensure enough disk space. For very large unindexed input, prepare an indexed BCF once before parallel splitting. The source is not modified. If the source index has no record-count metadata or is stale, rebuild it with bcftools (in a writable copy if necessary). Contig files use portable names containing letters, digits, dots, underscores and hyphens; rename unusual contig IDs upstream consistently if needed.

Without a chromosome list the script splits all contigs with indexed records, which may include nonautosomes. For a single chromosome or an HPC array task:

```bash
chromosome_VCF.sh -i filtered.vcf.gz -o chromosomes --chromosome chr1
```

Output: `chromosomes/chr1.bcf` and `chromosomes/chr1.bcf.csi`, etc. Completely empty chromosomes after filtering are reported and not written. Existing outputs are not overwritten. Each completed chromosome is published after indexing; if a later chromosome fails, earlier completed outputs remain valid.

#### Optional repeat masking

```bash
chromosome_VCF.sh -i filtered.vcf.gz -o chromosomes_masked \
    --chromosomes autosomes.txt --repeat_mask repeats.bed.gz
```

`--repeat_mask` (also `--repeat-mask`) **excludes** positions in the supplied BED; the BED contains the regions to remove (e.g., RepeatMasker intervals, assembly gaps, or a combined exclusion mask). Use `.bed` or `.bed.gz`, sorted, with conventional zero-based, half-open coordinates. A compressed BED should be BGZF-compressed and indexed if required by the installed bcftools. The mask must use the same reference assembly and contig names as the VCF. A separate reference FASTA is not required for this coordinate operation.

If you instead have a BED of nonrepetitive or callable intervals (as in the original Bungarus workflow), use:

```bash
chromosome_VCF.sh -i filtered.vcf.gz -o chromosomes_callable \
    --chromosomes autosomes.txt --keep-bed nonrepetitive.bed.gz
```

`--keep-bed` is an **inclusion** mask. It is mutually exclusive with `--repeat-mask`; if necessary prepare a single combined mask upstream, or apply the two operations in separate steps. Masking is by the VCF POS coordinate, not by the span of indels or SVs. The converter does not retain indels or SVs.

**No mask is required.** If you only need chromosome splitting, omit both options.

#### Optional specimen subset and missingness

```bash
chromosome_VCF.sh -i filtered.vcf.gz -o chromosomes \
    --chromosomes autosomes.txt --samples retained_samples.txt --max-missing 0.2
```

`--samples`: one unique exact VCF sample ID per line, in desired output order; no renaming. Unused ALT alleles are trimmed on sample subsetting. The script recalculates AC, AN, AF, NS and F_MISSING using `bcftools +fill-tags` after subsetting, then applies the optional missing-genotype fraction threshold. Missingness uses bcftools' genotype-based `F_MISSING` expression. Other cohort-specific annotations (e.g., INFO/DP, MQ, ExcHet) are not recomputed and must not be treated as newly calculated for the subset. Original study-specific QC filters should be performed separately. `--threads` sets additional compression threads, not the number of chromosome jobs.

### Step 2. Generate regularly spaced physical windows

```bash
generate_vcf-windows.py -i chromosomes/chr1.bcf \
    --interval 100000 --window_length 10000 -o windows/chr1.bed
```

The interval is the distance between consecutive window starts, not the distance between their ends. For 10 kb windows at 100 kb intervals:

```text
chr1    0         10000
chr1    100000    110000
chr1    200000    210000
```

All BED coordinates are 0-based, half-open. Only full windows fitting within the declared reference length are emitted; the terminal partial window is omitted. The window length must be positive and no greater than the interval (nonoverlapping windows). Choosing equal values tiles the chromosome with full windows. The grid begins at position 0 and is not shifted to favour polymorphic or highly covered regions. No data-dependent replacement of sparse windows occurs.

By default the script expects one contig with indexed records. It identifies the contig from the index rather than assuming every header contig is present in a chromosome BCF. Length is taken from the reference length in the VCF header, never the last observed SNP. If length is missing, provide a reference FASTA `.fai` file:

```bash
generate_vcf-windows.py -i chromosomes/chr1.bcf --fai reference.fa.fai \
    --interval 50000 --window-length 5000 -o windows/chr1.bed
```

If both header and FAI lengths are present they must agree. To work directly with a multi-chromosome indexed VCF, supply `--chromosome chr1`. No splitting is strictly required if the original VCF is already indexed. Each BED file contains one contig only. A chromosome shorter than one full window produces an explicit error rather than an empty output. Check the reported window counts and sampled reference bases.

### Step 3. Generate IUPAC-coded FASTA

```bash
vcf_windows_to_fasta.py -i chromosomes/chr1.bcf \
    -w windows/chr1.bed -o alignments/chr1 --raw --positions
```

The converter obtains the sample order directly from the input VCF header. It queries all selected BED intervals in one `bcftools query` stream, validates position order, decodes GTs, and buffers each specimen's sequence on disk. Each retained VCF record contributes exactly one alignment column. Memory scales mainly with sample count and the fixed 100,000-column buffer, not total alignment length. Temporary sequence files require enough disk space; the final directory must not already exist. For very large cohorts the operating system must allow one open sequence file per sample. Standard FASTA output has one header and one unwrapped sequence line per sample.

#### Genotype encoding

For a site with REF=A and ALT=G:

| VCF GT | Output |
|---|---|
| 0/0 or 0\|0 | A |
| 1/1 or 1\|1 | G |
| 0/1, 1/0, 0\|1 or 1\|0 | R |
| ./., ., 0/. or ./1 | N |

Heterozygous IUPAC codes: AC=M, AG=R, AT=W, CG=S, CT=Y, GT=K. REF-only records give the reference nucleotide for a called `0/0`; missing GT gives N. Sites called as the same homozygous nucleotide in all observed samples are retained, even if the original record had ALT. No reference bases are manufactured.

#### Optional handling of non-diploid calls

Use the default strict policy for diploid autosomes. Investigate unexpected ploidy upstream. If you explicitly choose to mask valid non-diploid calls, add `--non-diploid missing` to the conversion command and choose a new output directory. This does not infer diploidy or repair input genotypes. Masked calls contribute to missingness and are reported in `non_diploid_masked` per sample and `non_diploid_policy`, `non_diploid_genotypes_masked` and `samples_with_non_diploid_genotypes_masked` in the summary.

#### Outputs

| File | Description |
|---|---|
| `alignment.fasta` | Multi-sample, concatenated IUPAC alignment in original VCF sample order |
| `selected_windows.bed` | Canonical BED3 used for extraction |
| `samples.txt` | Ordered VCF sample IDs |
| `windows.tsv` | BED coordinates, zero-based end-exclusive alignment offsets, retained/variable/all-missing columns and positional completeness per window (empty windows retained in this table) |
| `sample_qc.tsv` | Per-sample alignment length, missing/heterozygous counts, missing fraction and non-diploid calls masked |
| `summary.tsv` | Counts of represented, variable, observed-invariant, all-missing and skipped records, plus genotype QC and non-diploid policy/counts |
| `sequences/<sample>.seq` | Optional `--raw`: headerless, newline-free sequence files for downstream concatenation and extraction |
| `positions.tsv.gz` | Optional `--positions`: exact zero-based alignment offset and one-based reference position (`pos1`) for every retained column |

`--positions` is strongly recommended if you are planning things like locus extraction, or genomic landscape analyses. It avoids reconstructing coordinate mappings from the original VCF later. Each window's offsets index the concatenated per chromosome sequence, *not* the genomic coordinate. For an individual raw sequence, `sequence[window_offset_start:window_offset_end]` extracts that window's represented alignment columns. Use the exact position map to locate physically contiguous subintervals. Positional completeness counts eligible records / genomic window length and can include columns where all genotypes are missing. It is distinct from individual genotype completeness.

#### Important: missing coordinates versus missing genotypes

By design, sites absent from the VCF (or excluded as unsupported records) are **omitted** for every specimen, rather than padded with reference bases or Ns. Missing GTs in represented records are encoded as N. For a 10 kb reference window with only 5,000 eligible VCF records, the window contributes 5,000 alignment columns. For SNP-only input, this might be only a few SNP columns. Columns remain aligned and ordered across individuals, but their index does not measure genomic distance. In particular, do not infer physical adjacency or locus length from the number of consecutive FASTA characters; use `positions.tsv.gz`.

## 4. Apply the same workflow to multiple autosomes

Example with `autosomes.txt` containing exact VCF contig names, no header or blank lines:

```bash
chromosome_VCF.sh -i filtered.vcf.gz -o chromosomes \
    --chromosomes autosomes.txt --threads 4

while IFS= read -r chr; do
    generate_vcf-windows.py -i "chromosomes/$chr.bcf" \
        --interval 100000 --window_length 10000 -o "windows/$chr.bed"
    vcf_windows_to_fasta.py -i "chromosomes/$chr.bcf" \
        -w "windows/$chr.bed" -o "alignments/$chr" --raw --positions
done < autosomes.txt
```

Run in a batch job for large chromosomes. On an HPC system it is straightforward to use one chromosome per task, keeping independent output paths and an identical sample list. There are no cluster-specific paths or resource requests in the scripts. Confirm that all chromosomes succeeded before concatenation. For chromosomes with no eligible records, decide explicitly whether to omit them from the final chromosome list; never silently infer the intended ordering from filenames.


### Testing the installation

From the toolkit directory, run:

```bash
python3 tests/test_logic.py -v
bash tests/smoke_test.sh
```

The tests use small synthetic 'toy' datasets and do not require your own genomic data.



### Combine chromosome FASTAs for site-based analyses

This short Bash recipe uses the optional `.seq` files. It validates identical sample order across all chromosomes, follows the explicit chromosome list (not lexical filename order), then writes one FASTA record per individual:

```bash
set -euo pipefail
first=$(head -n 1 autosomes.txt)
while IFS= read -r chr; do
    diff "alignments/$first/samples.txt" "alignments/$chr/samples.txt"
done < autosomes.txt

(
    while IFS= read -r sample; do
        printf '>%s\n' "$sample"
        while IFS= read -r chr; do
            cat "alignments/$chr/sequences/$sample.seq"
        done < autosomes.txt
        printf '\n'
    done < "alignments/$first/samples.txt"
) > autosomes.fasta.tmp
mv autosomes.fasta.tmp autosomes.fasta
```

Use a new output filename to avoid overwriting an existing alignment. Preserve per-chromosome BEDs and offset maps; the offsets restart from zero in each chromosome. The FASTA itself has no locus/partition annotations.


