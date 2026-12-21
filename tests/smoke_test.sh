#!/usr/bin/env bash
# End-to-end test using an actual installed bcftools.
set -euo pipefail
root=$(cd -- "$(dirname -- "$0")/.." && pwd)
command -v bcftools >/dev/null || { echo 'Install bcftools first' >&2; exit 1; }
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
cd "$work"
cp "$root/tests/example.vcf" input.vcf
bash "$root/chromosome_VCF.sh" -i input.vcf -o chroms
python3 "$root/generate_vcf-windows.py" -i chroms/chr1.bcf -o chr1.bed --interval 6 --window_length 4
python3 "$root/vcf_windows_to_fasta.py" -i chroms/chr1.bcf -w chr1.bed -o allsites --raw --positions
printf '>A\nAYSANT\n>B\nNTGWRN\n' > expected.fasta
diff -u expected.fasta allsites/alignment.fasta
printf 'chr1\t0\t4\nchr1\t6\t10\nchr1\t12\t16\n' > expected.bed
diff -u expected.bed chr1.bed
printf 'chr1\t1\t2\n' > repeat.bed
bash "$root/chromosome_VCF.sh" -i chroms/chr1.bcf -o masked --chromosome chr1 --repeat_mask repeat.bed
python3 "$root/vcf_windows_to_fasta.py" -i masked/chr1.bcf -w chr1.bed -o masked_fasta
printf '>A\nASANT\n>B\nNGWRN\n' > expected_masked.fasta
diff -u expected_masked.fasta masked_fasta/alignment.fasta
# Inclusion BED has the opposite meaning from a repeat exclusion mask.
printf 'chr1\t0\t2\n' > keep.bed
bash "$root/chromosome_VCF.sh" -i chroms/chr1.bcf -o kept --chromosome chr1 --keep-bed keep.bed
python3 "$root/vcf_windows_to_fasta.py" -i kept/chr1.bcf -w chr1.bed -o kept_fasta
printf '>A\nAY\n>B\nNT\n' > expected_kept.fasta
diff -u expected_kept.fasta kept_fasta/alignment.fasta
# SNP-only input: no imputation of absent reference sites.
bcftools view -v snps -Ob -o snps.bcf chroms/chr1.bcf
bcftools index snps.bcf
python3 "$root/vcf_windows_to_fasta.py" -i snps.bcf -w chr1.bed -o snps_fasta
printf '>A\nYSAN\n>B\nTGWR\n' > expected_snps.fasta
diff -u expected_snps.fasta snps_fasta/alignment.fasta
# Subsetting should recalculate standard tags and honour sample list order.
printf 'B\nA\n' > samples.txt
bash "$root/chromosome_VCF.sh" -i chroms/chr1.bcf -o subset --samples samples.txt --max-missing 1
python3 "$root/vcf_windows_to_fasta.py" -i subset/chr1.bcf -w chr1.bed -o subset_fasta
printf '>B\nNTGWRN\n>A\nAYSANT\n' > expected_subset.fasta
diff -u expected_subset.fasta subset_fasta/alignment.fasta
printf 'All real-bcftools smoke tests passed.\n'
