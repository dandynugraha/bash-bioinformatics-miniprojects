#!/usr/bin/env bash
# MP01: Menghitung residu alanin (atau residu lain) per rantai
# Pemakaian: mp01_hitung_alanin.sh <file.pdb> [KODE_RESIDU]
set -euo pipefail

usage() {
    echo "Pemakaian: $(basename "$0") <file.pdb> [KODE_RESIDU]"
    echo "  KODE_RESIDU : kode 3 huruf residu yang dihitung (default ALA)"
    echo "Contoh     : $(basename "$0") data/pdb/7DDO.pdb HIS"
    exit "${1:-0}"
}
[[ "${1:-}" == "-h" ]] && usage 0
[[ $# -lt 1 ]] && usage 1
FILE=$1
[[ -f "$FILE" ]] || { echo "Error: file '$FILE' tidak ditemukan." >&2; exit 1; }

# Kode residu: argumen kedua (default ALA), diubah ke huruf besar
KODE=$(echo "${2:-ALA}" | tr '[:lower:]' '[:upper:]')
[[ ${#KODE} -eq 3 ]] || { echo "Error: kode residu harus 3 huruf (mis. ALA)." >&2; exit 1; }

echo "File  : $FILE"
echo "Residu: $KODE"
echo

LC_ALL=C awk -v kode="$KODE" '
BEGIN {
    # Residu termodifikasi yang ditulis sebagai HETATM -> residu induknya (bonus)
    induk["MSE"] = "MET"; induk["SEP"] = "SER"; induk["TPO"] = "THR"
    induk["PTR"] = "TYR"; induk["CSO"] = "CYS"; induk["MLY"] = "LYS"
    nrantai = 0
}

# Catat urutan kemunculan rantai agar tabel tercetak urut
function catat_rantai(c) {
    if (!(c in ada_rantai)) { ada_rantai[c] = 1; urutan[++nrantai] = c }
}

# SEQRES: rantai kolom 12, residu kolom 20, 24, ..., 68 (13 per baris)
/^SEQRES/ {
    c = substr($0, 12, 1)
    catat_rantai(c)
    for (i = 0; i < 13; i++) {
        r = substr($0, 20 + 4 * i, 3)
        gsub(/ /, "", r)
        if (r == kode || (r in induk && induk[r] == kode)) seq[c]++
    }
    next
}

# Hanya MODEL pertama
/^ENDMDL/ { exit }

# ATOM (dan HETATM residu termodifikasi)
/^ATOM/ || /^HETATM/ {
    r = substr($0, 18, 3); gsub(/ /, "", r)
    hetatm = ($0 ~ /^HETATM/)
    if (hetatm && !(r in induk)) next          # lewati ligan & air

    c = substr($0, 22, 1)
    kunci = c SUBSEP substr($0, 23, 5)        # rantai + nomor + kode insersi
    if (kunci in seen) next                    # atom berikutnya residu yang sama
    seen[kunci] = 1

    catat_rantai(c)
    total[c]++
    if (r == kode || (hetatm && induk[r] == kode)) {
        n[c]++
        no = substr($0, 23, 5); gsub(/ /, "", no)
        daftar[c] = daftar[c] (daftar[c] == "" ? "" : " ") no (hetatm ? "(" r ")" : "")
        if (hetatm) nmod[c]++
    }
}

END {
    printf "%-7s %8s %8s %8s %8s\n", "Rantai", kode, "Total", "Persen", "SEQRES"
    printf "%-7s %8s %8s %8s %8s\n", "------", "----", "-----", "------", "------"
    for (i = 1; i <= nrantai; i++) {
        c = urutan[i]
        p = (total[c] > 0) ? 100 * n[c] / total[c] : 0
        printf "%-7s %8d %8d %7.2f%% %8d\n", c, n[c], total[c], p, seq[c]
        tn += n[c]; tt += total[c]; ts += seq[c]; tm += nmod[c]
    }
    p = (tt > 0) ? 100 * tn / tt : 0
    printf "%-7s %8d %8d %7.2f%% %8d\n", "TOTAL", tn, tt, p, ts
    if (tm > 0) printf "\n(termasuk %d residu termodifikasi HETATM)\n", tm

    print "\nNomor residu " kode " per rantai:"
    for (i = 1; i <= nrantai; i++) {
        c = urutan[i]
        printf "  Rantai %s: %s\n", c, (daftar[c] == "" ? "-" : daftar[c])
    }
}
' "$FILE"
