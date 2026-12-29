#!/usr/bin/env bash
# MP04: Menghitung kandungan GC sekuen DNA (per sekuen dan jendela geser)
# Pemakaian: mp04_kandungan_gc.sh [-w JENDELA] [-s LANGKAH] [-o out.tsv] <file.fasta>
set -euo pipefail

usage() {
    echo "Pemakaian: $(basename "$0") [-w JENDELA] [-s LANGKAH] [-o out.tsv] <file.fasta>"
    echo "  -w JENDELA  lebar jendela geser (bp); tanpa -w tidak ada analisis jendela"
    echo "  -s LANGKAH  pergeseran jendela (default separuh JENDELA)"
    echo "  -o out.tsv  file keluaran jendela (default gc_jendela.tsv)"
    exit "${1:-0}"
}

# OPsi dengan getopts
W=0; S=0; OUT="gc_jendela.tsv"
while getopts ':w:s:o:h' opsi; do
    case "$opsi" in
        w) W=$OPTARG ;;
        s) S=$OPTARG ;;
        o) OUT=$OPTARG ;;
        h) usage 0 ;;
        :) echo "Error: opsi -$OPTARG butuh nilai." >&2; usage 1 ;;
        *) echo "Error: opsi -$OPTARG tidak dikenal." >&2; usage 1 ;;
    esac
done
shift $((OPTIND - 1))

# validasinya
[[ $# -lt 1 ]] && usage 1
FILE=$1
[[ -f "$FILE" ]] || { echo "Error: file '$FILE' tidak ditemukan." >&2; exit 1; }
[[ "$W" =~ ^[0-9]+$ && "$S" =~ ^[0-9]+$ ]] || { echo "Error: -w dan -s harus bilangan bulat." >&2; exit 1; }
[[ $W -gt 0 && $S -eq 0 ]] && S=$((W / 2))

LC_ALL=C awk -v w="$W" -v s="$S" -v out="$OUT" '
# Hitung basa dengan gsub pada salinan string (gsub mengembalikan jumlah penggantian)
function hitung(x,   t) {
    t = x; nA = gsub(/A/, "", t); t = x; nC = gsub(/C/, "", t)
    t = x; nG = gsub(/G/, "", t); t = x; nT = gsub(/T/, "", t)
}
function persen_gc() { return (nA + nC + nG + nT) > 0 ? 100 * (nG + nC) / (nA + nC + nG + nT) : 0 }

# Laporkan satu sekuen (dipanggil saat header baru dan di blok END)
function lapor(   p, e, gc, sk) {
    if (id == "") return
    hitung(seq)
    printf "%-38s %9d %8.2f%%\n", id, length(seq), persen_gc()
    TA += nA; TC += nC; TG += nG; TT += nT
    if (w > 0) {
        for (p = 1; p + w - 1 <= length(seq); p += s) {
            hitung(substr(seq, p, w)); gc = persen_gc()
            sk = (nG + nC) > 0 ? (nG - nC) / (nG + nC) : 0
            e = p + w - 1
            printf "%s\t%d\t%d\t%.2f\t%.4f\n", id, p, e, gc, sk > out
            nj++
            if (nj == 1 || gc < gmin) { gmin = gc; pmin = p "-" e }
            if (nj == 1 || gc > gmax) { gmax = gc; pmax = p "-" e }
        }
    }
}

BEGIN {
    printf "%-38s %9s %9s\n", "ID", "Panjang", "GC%"
    if (w > 0) print "id\tawal\takhir\tGC_persen\tGC_skew" > out
}
/^>/ { lapor(); id = substr($1, 2); seq = ""; next }
{ gsub(/[ \r]/, ""); seq = seq toupper($0) }
END {
    lapor()
    tot = TA + TC + TG + TT
    printf "\nKomposisi total: A=%d C=%d G=%d T=%d\n", TA, TC, TG, TT
    printf "GC total       : %.2f%%\n", 100 * (TG + TC) / tot
    if (w > 0) {
        printf "\nJendela %d bp, langkah %d bp: %d jendela -> %s\n", w, s, nj, out
        printf "GC terendah : %.2f%% (posisi %s)\n", gmin, pmin
        printf "GC tertinggi: %.2f%% (posisi %s)\n", gmax, pmax
    }
}
' "$FILE"
