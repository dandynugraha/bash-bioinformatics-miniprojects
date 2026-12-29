#!/usr/bin/env bash
# MP06 - Komposisi asam amino lengkap, kelompok sifat, dan indeks GRAVY
# Pemakaian: mp06_komposisi_asam_amino.sh [-c RANTAI] <file.pdb>
set -euo pipefail

usage() {
    echo "Pemakaian: $(basename "$0") [-c RANTAI] <file.pdb>"
    echo "  -c RANTAI  hanya rantai tertentu, boleh lebih dari satu (mis. -c AC)"
    exit "${1:-0}"
}

# Opsi -c dengan getopts
RANTAI=""
while getopts ':c:h' opsi; do
    case "$opsi" in
        c) RANTAI=$OPTARG ;;
        h) usage 0 ;;
        :) echo "Error: opsi -$OPTARG butuh nilai." >&2; usage 1 ;;
        *) echo "Error: opsi -$OPTARG tidak dikenal." >&2; usage 1 ;;
    esac
done
shift $((OPTIND - 1))
[[ $# -lt 1 ]] && usage 1
FILE=$1
[[ -f "$FILE" ]] || { echo "Error: file '$FILE' tidak ditemukan." >&2; exit 1; }

# File sementara untuk ringkasan kelompok; dihapus otomatis
TMP=$(mktemp)
trap 'rm -f "$TMP"' EXIT

echo "File: $FILE${RANTAI:+  (rantai $RANTAI)}"
printf "%-4s %-2s %6s %7s  %-14s %s\n" "Kode" "1" "Jumlah" "Persen" "Nama" "Histogram"

LC_ALL=C awk -v pilih="$RANTAI" -v tmp="$TMP" '
BEGIN {
    # Tabel 20 asam amino: kode3 kode1 nama kelompok hidropati(Kyte-Doolittle)
    t = "ALA A Alanin alifatik 1.8 ARG R Arginin positif -4.5 ASN N Asparagin polar -3.5 " \
        "ASP D Aspartat negatif -3.5 CYS C Sistein polar 2.5 GLN Q Glutamin polar -3.5 " \
        "GLU E Glutamat negatif -3.5 GLY G Glisin alifatik -0.4 HIS H Histidin positif -3.2 " \
        "ILE I Isoleusin alifatik 4.5 LEU L Leusin alifatik 3.8 LYS K Lisin positif -3.9 " \
        "MET M Metionin alifatik 1.9 PHE F Fenilalanin aromatik 2.8 PRO P Prolin alifatik -1.6 " \
        "SER S Serin polar -0.8 THR T Treonin polar -0.7 TRP W Triptofan aromatik -0.9 " \
        "TYR Y Tirosin aromatik -1.3 VAL V Valin alifatik 4.2"
    n = split(t, f, " ")
    for (i = 1; i <= n; i += 5) {
        k = f[i]; kode[++naa] = k; satu[k] = f[i+1]; nama[k] = f[i+2]; kel[k] = f[i+3]; h[k] = f[i+4]
    }
    # Residu termodifikasi -> induknya
    induk["MSE"] = "MET"; induk["SEP"] = "SER"; induk["TPO"] = "THR"; induk["PTR"] = "TYR"
}
/^ENDMDL/ { exit }
/^ATOM/ || /^HETATM/ {
    r = substr($0, 18, 3); c = substr($0, 22, 1)
    if (/^HETATM/) { if (!(r in induk)) next; r = induk[r] }   # HETATM hanya residu termodifikasi
    if (pilih != "" && index(pilih, c) == 0) next              # filter rantai (-c AC juga bisa)
    kunci = c SUBSEP substr($0, 23, 5)
    if (kunci in seen) next
    seen[kunci] = 1
    if (r in satu) { jml[r]++; total++ }
}
END {
    if (total == 0) { print "Error: tidak ada residu standar yang terbaca." > "/dev/stderr"; exit 1 }
    for (i = 1; i <= naa; i++) {
        k = kode[i]; p = 100 * jml[k] / total
        bar = ""; for (j = 1; j <= int(p + 0.5); j++) bar = bar "#"
        printf "%-4s %-2s %6d %6.2f%%  %-14s %s\n", k, satu[k], jml[k], p, nama[k], bar
        nk[kel[k]] += jml[k]; gravy += jml[k] * h[k]
    }
    # Ringkasan kelompok dan GRAVY ke file sementara
    printf "\nTotal residu standar: %d\n", total > tmp
    split("alifatik aromatik polar positif negatif", ku, " ")
    split("Nonpolar alifatik|Aromatik|Polar tak bermuatan|Bermuatan positif|Bermuatan negatif", lab, "|")
    for (i = 1; i <= 5; i++) printf "%-20s : %4d (%.2f%%)\n", lab[i], nk[ku[i]], 100 * nk[ku[i]] / total > tmp
    printf "GRAVY               : %+.3f\n", gravy / total > tmp
}
' "$FILE" | sort -k3,3nr

cat "$TMP"
