#!/bin/bash
# snp_cutter.sh - extract unique chromosome positions from a clinvar_snv.py table.
#
# Writes one file per genome build, with columns chr and pos:
#   <prefix>_GRCh37_pos.tsv and <prefix>_GRCh38_pos.tsv
# Columns are found by header name. Quoted CSV fields with commas are handled.
# Rows without a position are skipped. Duplicate positions are written once,
# sorted by chromosome and position.
#
# Usage:
#   ./snp_cutter.sh snp_list.csv [output_prefix]
#
set -euo pipefail

in="${1:-}"
if [[ -z "$in" || ! -f "$in" ]]; then
    echo "Użycie: $0 plik.csv [prefix_wyjscia]" >&2
    exit 1
fi
prefix="${2:-$(basename "${in%.*}")}"

for build in 37 38; do
    out="${prefix}_GRCh${build}_pos.tsv"
    awk -v b="grch${build}" '
    # Rozbija linię CSV na tablicę f[], obsługując "pola, z przecinkami" i "" w środku
    function parse_csv(line, f,    n, i, c, field, inq) {
        n = 0; field = ""; inq = 0
        for (i = 1; i <= length(line); i++) {
            c = substr(line, i, 1)
            if (inq) {
                if (c == "\"") {
                    if (substr(line, i + 1, 1) == "\"") { field = field "\""; i++ }
                    else inq = 0
                } else field = field c
            } else if (c == "\"") inq = 1
            else if (c == ",") { f[++n] = field; field = "" }
            else field = field c
        }
        f[++n] = field
        return n
    }
    {
        sub(/\r$/, "")                       # pliki z końcami linii Windows
        n = parse_csv($0, f)
        if (NR == 1) {
            for (i = 1; i <= n; i++) col[f[i]] = i
            need = b "_chr " b "_pos"
            split(need, req, " ")
            for (k in req) if (!(req[k] in col)) {
                print "Brak kolumny: " req[k] > "/dev/stderr"; exit 2
            }
            print "chr\tpos"
            next
        }
        chr = f[col[b "_chr"]]; pos = f[col[b "_pos"]]
        if (chr == "" || pos == "") { skipped++; next }
        print chr "\t" pos
        kept++
    }
    END {
        printf "GRCh%s: %d wariantów z pozycją, %d pominiętych (brak pozycji)\n",
               substr(b, 5), kept, skipped > "/dev/stderr"
    }' "$in" \
    | { IFS= read -r header; echo "$header"; sort -u -t$'\t' -k1,1V -k2,2n; } > "$out"
    echo "  -> $out ($(( $(wc -l < "$out") - 1 )) unikalnych pozycji)" >&2
done