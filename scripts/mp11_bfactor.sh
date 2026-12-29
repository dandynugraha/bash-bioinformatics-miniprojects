#!/usr/bin/env bash
# MP11 - Analisis B-factor atom CA: statistik per rantai, z-score, dan perkiraan RMSF
# Pemakaian: mp11_bfactor.sh [-c RANTAI] [-n TOP] [-o out.tsv] <file.pdb>
set -euo pipefail

usage() {
    echo "Pemakaian: $(basename "$0") [-c RANTAI] [-n TOP] [-o out.tsv] <file.pdb>"
    echo "  -c RANTAI  hanya rantai tertentu (mis. A atau AC)"
    echo "  -n TOP     jumlah residu paling fleksibel/kaku yang ditampilkan (default 5)"
    echo "  -o FILE    tulis profil per residu (rantai, nomor, residu, B, z, RMSF) ke TSV"
    exit "${1:-0}"
}

# Opsi
CH=""; TOP=5; OUT=""
while getopts ':c:n:o:h' opsi; do
    case "$opsi" in
        c) CH=$OPTARG ;;
        n) TOP=$OPTARG ;;
        o) OUT=$OPTARG ;;
        h) usage 0 ;;
        :) echo "Error: opsi -$OPTARG butuh nilai." >&2; usage 1 ;;
        *) echo "Error: opsi -$OPTARG tidak dikenal." >&2; usage 1 ;;
    esac
done
shift $((OPTIND - 1))
[[ $# -lt 1 ]] && usage 1
FILE=$1
[[ -f "$FILE" ]] || { echo "Error: file '$FILE' tidak ditemukan." >&2; exit 1; }
[[ "$TOP" =~ ^[1-9][0-9]*$ ]] || { echo "Error: TOP harus bilangan bulat positif." >&2; exit 1; }

# File sementara berisi profil per residu
TMP=$(mktemp)
trap 'rm -f "$TMP"' EXIT

echo "File: $FILE${CH:+  (rantai $CH)}"
LC_ALL=C awk -v ch="$CH" -v tmp="$TMP" '
BEGIN { modif["MSE"] = 1; modif["SEP"] = 1; modif["TPO"] = 1; modif["PTR"] = 1 }
/^ENDMDL/ { exit }
/^ATOM/ || /^HETATM/ {
    if (substr($0, 13, 4) != " CA ") next                 # hanya atom C-alfa
    r = substr($0, 18, 3)
    if (/^HETATM/ && !(r in modif)) next                  # ion kalsium juga bernama CA
    alt = substr($0, 17, 1); if (alt != " " && alt != "A") next
    c = substr($0, 22, 1)
    if (ch != "" && index(ch, c) == 0) next
    b = substr($0, 61, 6) + 0
    n++; rc[n] = c; rn[n] = substr($0, 23, 4) + 0; rr[n] = r; rb[n] = b
    if (!(c in jum)) urut[++nr] = c
    jum[c]++; sb[c] += b; sb2[c] += b * b
    if (!(c in mn) || b < mn[c]) mn[c] = b
    if (!(c in mx) || b > mx[c]) mx[c] = b
}
END {
    if (n == 0) { print "Error: tidak ada atom CA." > "/dev/stderr"; exit 1 }
    pi = atan2(0, -1)
    printf "%-6s %5s %8s %7s %7s %7s %10s\n", "Rantai", "N_CA", "Rerata", "SD", "Min", "Maks", "RMSF(A)"
    for (i = 1; i <= nr; i++) {
        c = urut[i]; rata[c] = sb[c] / jum[c]
        v = sb2[c] / jum[c] - rata[c]^2; sd[c] = (v > 0) ? sqrt(v) : 0
        printf "%-6s %5d %8.2f %7.2f %7.2f %7.2f %10.2f\n", c, jum[c], rata[c], sd[c], mn[c], mx[c], sqrt(3 * rata[c] / (8 * pi^2))
        if (sd[c] == 0) printf "PERINGATAN: rantai %s, semua B-factor sama (%.2f); khas struktur NMR atau model.\n", c, rata[c]
    }
    # Profil per residu: z-score dan RMSF, ke file sementara
    for (i = 1; i <= n; i++) {
        c = rc[i]; z = (sd[c] > 0) ? (rb[i] - rata[c]) / sd[c] : 0
        printf "%s\t%d\t%s\t%.2f\t%+.2f\t%.2f\n", c, rn[i], rr[i], rb[i], z, sqrt(3 * rb[i] / (8 * pi^2)) > tmp
    }
}
' "$FILE"

# TOP residu paling fleksibel dan paling kaku (awk NR<=n menggantikan head)
cetak() { awk -F'\t' -v n="$TOP" 'NR <= n { printf "  %s %-4s%-5s B=%6.2f  z=%s  RMSF=%.2f A\n", $1, $3, $2, $4, $5, $6 }'; }
echo
echo "Paling fleksibel (B tertinggi):"
sort -t$'\t' -k4,4nr "$TMP" | cetak
echo "Paling kaku (B terendah):"
sort -t$'\t' -k4,4n "$TMP" | cetak

if [[ -n "$OUT" ]]; then
    { printf "rantai\tnomor\tresidu\tB\tz_score\tRMSF\n"; cat "$TMP"; } > "$OUT"
    echo "Profil per residu ditulis ke $OUT"
fi
