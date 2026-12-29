#!/usr/bin/env bash
# MP08 - Pembersihan file PDB untuk docking dan simulasi MD
# Pemakaian: mp08_bersihkan_pdb.sh [-c RANTAI] [-w] [-l] [-H] [-L LIGAN] [-o PREFIX] <file.pdb>
set -euo pipefail

usage() {
    cat <<EOF
Pemakaian: $(basename "$0") [-c RANTAI] [-w] [-l] [-H] [-L LIGAN] [-o PREFIX] <file.pdb>
  -c RANTAI  simpan rantai tertentu saja (mis. A atau AC)
  -w         pertahankan molekul air (default dibuang)
  -l         pertahankan ligan/ion (default dibuang)
  -H         buang atom hidrogen
  -L LIGAN   simpan ligan tersebut ke file terpisah <PREFIX>_<LIGAN>.pdb
  -o PREFIX  awalan nama file keluaran (default nama file tanpa .pdb)
Keluaran: <PREFIX>_bersih.pdb
EOF
    exit "${1:-0}"
}

# Opsi berargumen (c:, L:, o:) dan opsi bendera (w, l, H)
RANTAI=""; AIR=0; LIG=0; BUANG_H=0; LIGAN=""; PREFIX=""
while getopts ':c:wlHL:o:h' opsi; do
    case "$opsi" in
        c) RANTAI=$OPTARG ;;
        w) AIR=1 ;;
        l) LIG=1 ;;
        H) BUANG_H=1 ;;
        L) LIGAN=$(echo "$OPTARG" | tr '[:lower:]' '[:upper:]') ;;
        o) PREFIX=$OPTARG ;;
        h) usage 0 ;;
        :) echo "Error: opsi -$OPTARG butuh nilai." >&2; usage 1 ;;
        *) echo "Error: opsi -$OPTARG tidak dikenal." >&2; usage 1 ;;
    esac
done
shift $((OPTIND - 1))
[[ $# -lt 1 ]] && usage 1
FILE=$1
[[ -f "$FILE" ]] || { echo "Error: file '$FILE' tidak ditemukan." >&2; exit 1; }
[[ -z "$PREFIX" ]] && PREFIX=$(basename "$FILE" .pdb)
OUT="${PREFIX}_bersih.pdb"
OUTLIG=""; [[ -n "$LIGAN" ]] && OUTLIG="${PREFIX}_${LIGAN}.pdb"

LC_ALL=C awk -v rantai="$RANTAI" -v air="$AIR" -v lig="$LIG" -v buangh="$BUANG_H" \
             -v ligan="$LIGAN" -v out="$OUT" -v outlig="$OUTLIG" '
BEGIN { modif["MSE"] = 1 }
function pad(s) { while (length(s) < 80) s = s " "; return s }
/^ENDMDL/ { exit }
/^ATOM/ || /^HETATM/ {
    baca++
    s = pad($0)
    c = substr(s, 22, 1); alt = substr(s, 17, 1); r = substr(s, 18, 3); gsub(/ /, "", r)
    el = substr(s, 77, 2); gsub(/ /, "", el)

    # 1) Filter rantai dan altLoc
    if (rantai != "" && index(rantai, c) == 0) { b_rantai++; next }
    if (alt != " " && alt != "A") { b_alt++; next }
    # 2) Kosongkan altLoc; okupansi altLoc A jadi 1.00
    if (alt == "A") s = substr(s, 1, 54) "  1.00" substr(s, 61)
    s = substr(s, 1, 16) " " substr(s, 18)
    # 3) Hidrogen
    if (buangh && el == "H") { b_h++; next }
    # 4) Ligan yang diminta disalin ke file terpisah
    if (ligan != "" && r == ligan) { print s > outlig; nlig_file++ }

    # 5) Klasifikasi: polimer, residu termodifikasi, air, ligan
    if (/^HETATM/ && (r in modif)) {
        # MSE -> MET: nama rekaman, residu, atom SE -> SD, elemen SE -> S
        s = "ATOM  " substr(s, 7, 11) "MET" substr(s, 21)
        if (substr(s, 13, 4) == "SE  ") s = substr(s, 1, 12) " SD " substr(s, 17)
        if (substr(s, 77, 2) == "SE")   s = substr(s, 1, 76) " S" substr(s, 79)
        n_mse++
    }
    if (substr(s, 1, 4) == "ATOM") {
        if (prev != "" && c != prev) print "TER" > out
        prev = c
        sub(/ +$/, "", s); print s > out; simpan++
    } else if (r == "HOH" || r == "WAT") {
        if (air) { sub(/ +$/, "", s); het[++nh] = s; s_air++ } else b_air++
    } else {
        if (lig) { sub(/ +$/, "", s); het[++nh] = s; s_lig++ } else b_lig++
    }
}
END {
    if (prev != "") print "TER" > out
    for (i = 1; i <= nh; i++) print het[i] > out
    print "END" > out
    if (outlig != "") { print "END" > outlig }

    printf "Atom dibaca (MODEL 1)        : %6d\n", baca
    printf "Atom protein disimpan        : %6d\n", simpan
    if (n_mse) printf "  termasuk MSE diubah ke MET  : %6d\n", n_mse
    if (s_air) printf "Air disimpan                 : %6d\n", s_air
    if (s_lig) printf "Ligan disimpan               : %6d\n", s_lig
    printf "Dibuang - rantai lain        : %6d\n", b_rantai
    printf "Dibuang - altLoc selain A    : %6d\n", b_alt
    printf "Dibuang - air                : %6d\n", b_air
    printf "Dibuang - ligan/ion          : %6d\n", b_lig
    printf "Dibuang - hidrogen           : %6d\n", b_h
    printf "File keluaran                : %s\n", out
    if (outlig != "") printf "File ligan %-4s              : %s (%d atom)\n", ligan, outlig, nlig_file
}
' "$FILE"
