#!/usr/bin/env bash
# Relabel a flowmeta <= 0.3.x run directory to the 0.4.0 layout, in place.
#
# 0.4.0 renamed the output directories and keeps Bracken (Genus/Species) next to the
# Kraken2 report it was computed from:
#   06-ku (+ 07-bracken) -> 06-tax    full-spectrum Kraken2 reports + Bracken G/S
#   08-ku2              -> 07-taxnh   host-filtered reports + Bracken G/S
#   09-mpa              -> 08-merge   merged matrices
#
# With <output_dir> the script:
#   1. moves 07-bracken/, 08-ku2/, 09-mpa/ and the 06-ku leftovers (Bracken report
#      by-products *_bracken_*.txt, *.task.complete flags) into
#      90-archive-layout-v0.3-<date>/ and writes a sha256 manifest + README there;
#   2. renames 06-ku/ to 06-tax/.
# The Kraken2 reports stay, so the next step-7 run (flowmeta >= 0.4.0) reuses them and only
# recomputes the Bracken tables, 07-taxnh and 08-merge:
#   flowmeta base --step 7 --input_dir <output_dir>/03-hr --output_dir <output_dir> \
#       --db_bowtie2 <bt2 prefix> --db_kraken <kraken2 db> [--no_shm]
#
# Usage: tools/migrate_layout_v0.4.0.sh <output_dir> [--dry-run]
set -euo pipefail

run_dir=${1:?usage: $0 <output_dir> [--dry-run]}
dry_run=${2:-}
ku="$run_dir/06-ku"
tax="$run_dir/06-tax"
archive="$run_dir/90-archive-layout-v0.3-$(date +%Y%m%d)"

[ -d "$ku" ] || { echo "nothing to relabel: $ku does not exist (already migrated?)" >&2; exit 1; }
[ -e "$tax" ] && { echo "refusing: $tax already exists" >&2; exit 1; }
[ -e "$archive" ] && { echo "refusing: $archive already exists" >&2; exit 1; }

moves=()
for name in 07-bracken 08-ku2 09-mpa; do
    [ -d "$run_dir/$name" ] && moves+=("$run_dir/$name")
done
leftovers=(\( -name '*_bracken_*.txt' -o -name '*.task.complete' \))
n_left=$(find "$ku" -maxdepth 1 "${leftovers[@]}" | wc -l)

if [ "$dry_run" = "--dry-run" ]; then
    printf 'dry run\n  archive dir : %s\n  whole dirs  : %s\n  06-ku leftovers: %s files\n  rename      : %s -> %s\n' \
        "$archive" "${moves[*]:-none}" "$n_left" "$ku" "$tax"
    exit 0
fi

mkdir "$archive"
for src in ${moves[@]+"${moves[@]}"}; do
    mv "$src" "$archive/"
done
if [ "$n_left" -gt 0 ]; then
    mkdir "$archive/06-ku-leftovers"
    find "$ku" -maxdepth 1 "${leftovers[@]}" -exec mv -t "$archive/06-ku-leftovers" {} +
fi
mv "$ku" "$tax"

(cd "$archive" && find . -type f ! -name SHA256SUMS.txt -print0 | sort -z | xargs -0 -r sha256sum > SHA256SUMS.txt)
cat > "$archive/README.md" <<EOF
# flowmeta <= 0.3.x layout archive

Created $(date '+%Y-%m-%d %H:%M:%S %Z') by \`tools/migrate_layout_v0.4.0.sh\` for the 0.4.0 layout change.

Superseded content of \`$run_dir\`, kept for provenance only (\`SHA256SUMS.txt\` covers every file):

- \`07-bracken/\`, \`08-ku2/\`, \`09-mpa/\` - moved unchanged from \`$run_dir\`
- \`06-ku-leftovers/\` - Bracken report by-products (\`*_bracken_*.txt\`) and \`.task.complete\` flags formerly in \`06-ku/\`

\`06-ku/\` itself was renamed to \`06-tax/\`; its Kraken2 reports were kept and are the input of the
regenerated \`06-tax/*.bracken\`, \`07-taxnh/\` and \`08-merge/\`.

Do not read downstream results from this directory.
EOF
echo "relabelled $ku -> $tax; archive: $archive ($(wc -l < "$archive/SHA256SUMS.txt") files)"
echo "now regenerate with flowmeta >= 0.4.0:"
echo "  flowmeta base --step 7 --input_dir $run_dir/03-hr --output_dir $run_dir --db_bowtie2 <bt2 prefix> --db_kraken <kraken2 db> [--no_shm]"
