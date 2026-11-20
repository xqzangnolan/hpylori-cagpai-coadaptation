#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 3 ]]; then
    echo "Usage: bash run_prokka_parallel.sh FASTA_DIR OUTPUT_DIR REFERENCE_PROTEINS.faa" >&2
    exit 2
fi

fasta_dir=$1
output_dir=$2
proteins=$3
export PATH="/home/public/PublicSoftware:$PATH"
export PROKKA_OUTPUT_DIR="$output_dir" PROKKA_PROTEINS="$proteins"
export SHELL="$(command -v bash)"

command -v parallel >/dev/null
[[ -x /home/public/PublicSoftware/prokka ]] || { echo "Prokka executable not found" >&2; exit 2; }
[[ -r "$proteins" ]] || { echo "Cannot read protein FASTA: $proteins" >&2; exit 2; }

shopt -s nullglob
assemblies=("$fasta_dir"/*.fasta)
if (( ${#assemblies[@]} == 0 )); then
    echo "No .fasta files found in $fasta_dir" >&2
    exit 2
fi
mkdir -p -- "$output_dir"

parallel -j 4 '
    name={/.}
    /home/public/PublicSoftware/prokka \
        --outdir "$PROKKA_OUTPUT_DIR/$name" \
        --force \
        --rawproduct \
        --prefix "$name" \
        --locustag "$name" \
        --genus Helicobacter \
        --species pylori \
        --strain "$name" \
        --kingdom Bacteria \
        --usegenus \
        --proteins "$PROKKA_PROTEINS" \
        --cpus 4 \
        --evalue 1e-12 \
        {}
' ::: "${assemblies[@]}"

gffs=()
for assembly in "${assemblies[@]}"; do
    name=${assembly##*/}
    name=${name%.fasta}
    gff="$output_dir/$name/$name.gff"
    if [[ ! -s "$gff" ]]; then
        echo "Missing or empty GFF: $gff" >&2
        exit 1
    fi
    gffs+=("$gff")
done

gff_dir="$output_dir/gff_11gff_folder"
mkdir -p -- "$gff_dir"
cp -- "${gffs[@]}" "$gff_dir/"
printf 'Copied %s GFF files to %s\n' "${#gffs[@]}" "$gff_dir"
