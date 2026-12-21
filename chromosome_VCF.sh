#!/usr/bin/env bash
# Split a coordinate-sorted VCF/BCF into indexed chromosome BCFs.
set -euo pipefail

usage() {
    cat <<'HELP'
Usage: chromosome_VCF.sh -i INPUT [-o DIR] [options]
  -i, --input FILE       Coordinate-sorted VCF, VCF.gz or BCF
  -o, --output-dir DIR   Output directory (default: chromosomes)
  --chromosomes FILE     One exact contig ID per line, in desired order
                         (default: all contigs with indexed records)
  --chromosome ID        Process only this contig (useful for job arrays)
  --repeat-mask BED      EXCLUDE positions in repeat BED (.bed or .bed.gz)
  --repeat_mask BED      Alias for --repeat-mask
  --keep-bed BED         INCLUDE only positions in callable/nonrepeat BED
                         (mutually exclusive with --repeat-mask)
  --samples FILE         Keep samples listed one per line; trim unused ALT
  --max-missing FLOAT    Optional maximum fraction of missing GTs (0 to 1)
  --threads INT          Additional BCF compression threads (default: 0)
  -h, --help            Show help

Masks use BED coordinates (0-based, end-exclusive). Output: ID.bcf + CSI.
Use an explicit chromosome list for autosomes; names are not inferred.
Existing output files are never overwritten. Inputs are not modified.
HELP
}
die() { printf 'Error: %s\n' "$*" >&2; exit 1; }
input= outdir=chromosomes chromlist= chromosome= mask= keep= samples= missing= threads=0
while (($#)); do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        -i|--input|-o|--output-dir|--chromosomes|--chromosome|--repeat-mask|--repeat_mask|--keep-bed|--samples|--max-missing|--threads)
            (($# >= 2)) || die "Missing value for $1"
            case "$1" in
                -i|--input) input=$2 ;; -o|--output-dir) outdir=$2 ;;
                --chromosomes) chromlist=$2 ;; --chromosome) chromosome=$2 ;;
                --repeat-mask|--repeat_mask) mask=$2 ;; --keep-bed) keep=$2 ;;
                --samples) samples=$2 ;; --max-missing) missing=$2 ;; --threads) threads=$2 ;;
            esac
            shift 2 ;;
        *) die "Unknown option: $1" ;;
    esac
done
command -v bcftools >/dev/null || die 'bcftools is required'
[[ -n "$input" && -s "$input" ]] || die 'Provide an existing input with -i'
[[ -z "$chromlist" || -z "$chromosome" ]] || die 'Choose --chromosomes or --chromosome, not both'
[[ -z "$mask" || -z "$keep" ]] || die 'Choose --repeat-mask or --keep-bed, not both'
[[ "$threads" =~ ^[0-9]+$ ]] || die '--threads must be a nonnegative integer'
if [[ -n "$missing" ]]; then
    awk -v x="$missing" 'BEGIN{exit !(x ~ /^(0(\.[0-9]+)?|1(\.0+)?)$/ && x>=0 && x<=1)}' || die '--max-missing must be between 0 and 1'
fi
for f in "$chromlist" "$samples"; do
    [[ -z "$f" || -s "$f" ]] || die "Missing or empty list: $f"
done
for f in "$mask" "$keep"; do
    [[ -z "$f" ]] && continue
    [[ -f "$f" ]] || die "Missing BED: $f"
    [[ "$f" == *.bed || "$f" == *.bed.gz ]] || die "Use .bed or .bed.gz for BED coordinates: $f"
done
mkdir -p "$outdir"
work=$(mktemp -d "$outdir/.split.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT

# Reuse an existing index. Otherwise create a temporary, indexed BCF copy.
# This also handles ordinary uncompressed VCF and non-BGZF gzip inputs.
if [[ -f "$input.csi" || -f "$input.tbi" ]]; then
    src=$input
else
    printf 'No index found: preparing a temporary indexed BCF copy.\n' >&2
    src="$work/source.bcf"
    bcftools view --threads "$threads" -Ob -o "$src" "$input"
    bcftools index "$src"
fi
bcftools index -s "$src" > "$work/index.tsv"
# -s reports contigs with records; the input/header order is retained.
awk '$3+0>0 {print $1}' "$work/index.tsv" > "$work/available.txt"
[[ -s "$work/available.txt" ]] || die 'No nonempty indexed contigs found; check the input index'
if [[ -n "$chromlist" ]]; then
    awk 'NF && $1 !~ /^#/ {if(NF!=1) exit 1; print $1}' "$chromlist" > "$work/selected.txt" || die 'Expected one contig ID per line'
elif [[ -n "$chromosome" ]]; then
    printf '%s\n' "$chromosome" > "$work/selected.txt"
else
    cp "$work/available.txt" "$work/selected.txt"
fi
[[ -s "$work/selected.txt" ]] || die 'No contigs selected'
[[ -z "$(sort "$work/selected.txt" | uniq -d)" ]] || die 'Duplicate contig IDs'

# Validate all output names before writing any chromosome files.
while IFS= read -r chr; do
    [[ "$chr" =~ ^[A-Za-z0-9_.-]+$ && "$chr" != . && "$chr" != .. && "$chr" != -* ]] || die "Nonportable contig ID: $chr"
    grep -Fxq -- "$chr" "$work/available.txt" || die "No indexed records on contig: $chr"
    [[ ! -e "$outdir/$chr.bcf" && ! -e "$outdir/$chr.bcf.csi" ]] || die "Output already exists: $outdir/$chr.bcf"
done < "$work/selected.txt"

sample_args=()
if [[ -n "$samples" ]]; then
    # No renaming: require one unique sample ID per line.
    awk 'NF && $1 !~ /^#/ {if(NF!=1 || seen[$1]++) exit 1; print $1}' "$samples" > "$work/samples.txt" || die 'Expected unique sample IDs, one per line'
    [[ -s "$work/samples.txt" ]] || die 'Empty sample list'
    bcftools query -l "$src" > "$work/all_samples.txt"
    while IFS= read -r sample; do
        grep -Fxq -- "$sample" "$work/all_samples.txt" || die "Unknown sample: $sample"
    done < "$work/samples.txt"
    sample_args=(-S "$work/samples.txt" -a)
fi
filter_args=()
if [[ -n "$missing" ]]; then filter_args=(-i "F_MISSING<=$missing"); fi
mask_args=()
if [[ -n "$mask" ]]; then mask_args=(-T "^$mask" --targets-overlap 0); fi
if [[ -n "$keep" ]]; then mask_args=(-T "$keep" --targets-overlap 0); fi

while IFS= read -r chr; do
    tmp="$work/$chr.bcf"
    printf 'Processing %s\n' "$chr" >&2
    # Do not combine sample selection and missingness filtering in one view:
    # the latter must evaluate the retained samples, not the original cohort.
    if [[ -n "$samples" ]]; then
        # Recompute these genotype-derived INFO tags for the subset.
        # Other caller-specific INFO statistics are not recomputed.
        bcftools view -r "$chr" --regions-overlap 0 "${mask_args[@]}" "${sample_args[@]}" -Ou "$src" |
            bcftools +fill-tags -Ou -- -t AC,AN,AF,NS,F_MISSING |
            bcftools view "${filter_args[@]}" --threads "$threads" -Ob -o "$tmp"
    elif [[ -n "$missing" ]]; then
        bcftools view -r "$chr" --regions-overlap 0 "${mask_args[@]}" -Ou "$src" |
            bcftools view -i "F_MISSING<=$missing" --threads "$threads" -Ob -o "$tmp"
    else
        bcftools view -r "$chr" --regions-overlap 0 "${mask_args[@]}" --threads "$threads" -Ob -o "$tmp" "$src"
    fi
    bcftools index "$tmp"
    if [[ -n "$samples" ]]; then
        bcftools query -l "$tmp" > "$work/observed_samples.txt"
        diff -u "$work/samples.txt" "$work/observed_samples.txt"
    fi
    count=$(bcftools index -n "$tmp")
    if [[ "$count" == 0 ]]; then
        printf 'Warning: %s has no records after filtering; not writing it.\n' "$chr" >&2
        rm -f -- "$tmp" "$tmp.csi"
        continue
    fi
    mv -- "$tmp" "$outdir/$chr.bcf"
    mv -- "$tmp.csi" "$outdir/$chr.bcf.csi"
    printf '%s\t%s\n' "$chr" "$count"
done < "$work/selected.txt"
