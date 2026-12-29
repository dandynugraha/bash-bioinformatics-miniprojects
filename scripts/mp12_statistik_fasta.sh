#!/usr/bin/env bash
# MP12 - Statistik dan QC cepat file FASTA (satu atau banyak file)
# Pemakaian: mp12_statistik_fasta.sh <file.fasta> [file2 ...]
set -euo pipefail

usage() {
    echo "Pemakaian: $(basename "$0") <file.fasta> [file2 ...]"
    exit "${1:-0}"
}
[[ "${1:-}" == "-h" ]] && usage 0
[[ $# -lt 1 ]] && usage 1

# Linearisasi: FASTA multi-baris -> ID<TAB>SEKUEN (ID = kata pertama header)
linearisasi() {
    awk '/^>/ { if (ada) print id "\t" s; id = substr($1, 2); s = ""; ada = 1; next }
         { gsub(/[ \r]/, ""); s = s toupper($0) }
         END { if (ada) print id "\t" s }' "$1"
}

for FA in "$@"; do
    if [[ ! -f "$FA" ]]; then
        echo "Error: file '$FA' tidak ditemukan, dilewati." >&2
        continue
    fi
    echo "=================== $FA ==================="

    # Statistik panjang: urut menurun, lalu median, N50, L50
    linearisasi "$FA" | awk -F'\t' '{ print length($2) }' | sort -nr | awk '
    { L[NR] = $1; tot += $1 }
    END {
        if (NR == 0) { print "File tidak berisi sekuen."; exit }
        med = (NR % 2) ? L[(NR + 1) / 2] : (L[NR / 2] + L[NR / 2 + 1]) / 2
        for (i = 1; i <= NR; i++) { kum += L[i]; if (kum >= tot / 2) { n50 = L[i]; l50 = i; break } }
        printf "Jumlah sekuen        : %d\n", NR
        printf "Total panjang        : %d bp\n", tot
        printf "Terpanjang/terpendek : %d / %d bp\n", L[1], L[NR]
        printf "Rerata / median      : %.1f / %.1f bp\n", tot / NR, med
        printf "N50 / L50            : %d bp / %d\n", n50, l50
    }'

    # Komposisi dan QC: hapus berurutan A C G T N, lalu kode ambigu IUPAC
    linearisasi "$FA" | awk -F'\t' '
    {
        s = $2
        a = gsub(/A/, "", s); c = gsub(/C/, "", s); g = gsub(/G/, "", s); t = gsub(/T/, "", s)
        n = gsub(/N/, "", s); amb = gsub(/[RYSWKMBDHV]/, "", s)
        A += a; C += c; G += g; T += t; N += n; AMB += amb
        if (length($2) == 0) { kosong++; dkosong = dkosong " " $1 }
        if (length(s) > 0)   { aneh++; daneh = daneh " " $1 "(" s ")" }
        if ($1 in sudah)     { ganda++; dganda = dganda " " $1 } else sudah[$1] = 1
        if (NR <= 15) baris[NR] = sprintf("  %-36s %9d %7s", $1, length($2), (a+c+g+t) > 0 ? sprintf("%.2f%%", 100*(g+c)/(a+c+g+t)) : "NA")
        nb = NR
    }
    END {
        tot = A + C + G + T + N + AMB
        if (tot > 0) printf "Komposisi (%%)        : A %.2f  C %.2f  G %.2f  T %.2f  N %.2f\n", 100*A/tot, 100*C/tot, 100*G/tot, 100*T/tot, 100*N/tot
        gcn = (A + C + G + T > 0) ? sprintf("%.2f%%", 100 * (G + C) / (A + C + G + T)) : "NA"
        printf "GC tanpa N           : %s\n", gcn
        printf "Basa ambigu (IUPAC)  : %d\n", AMB
        printf "Sekuen kosong        : %d%s\n", kosong, dkosong
        printf "Sekuen non-IUPAC     : %d%s\n", aneh, daneh
        printf "ID ganda             : %d%s\n", ganda, dganda
        printf "\n  %-36s %9s %7s\n", "ID", "Panjang", "GC%"
        for (i = 1; i <= nb && i <= 15; i++) print baris[i]
        if (nb > 15) printf "  ... (%d sekuen lainnya)\n", nb - 15
    }'
    echo
done
