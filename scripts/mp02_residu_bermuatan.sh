#!/usr/bin/env bash
# MP02: Menghitung residu bermuatan per rantai dan muatan bersih protein
# Pemakaian: mp02_residu_bermuatan.sh <file.pdb> [daftar.tsv]
set -euo pipefail

usage() {
    echo "Pemakaian: $(basename "$0") <file.pdb> [daftar.tsv]"
    echo "  daftar.tsv : (opsional) tulis daftar residu bermuatan ke file TSV"
    exit "${1:-0}"
}
[[ "${1:-}" == "-h" ]] && usage 0
[[ $# -lt 1 ]] && usage 1
FILE=$1
OUT=${2:-}
[[ -f "$FILE" ]] || { echo "Error: file '$FILE' tidak ditemukan." >&2; exit 1; }

echo "File: $FILE"
echo

LC_ALL=C awk -v out="$OUT" '
BEGIN {
    # Tabel muatan pada pH 7 (His dicatat terpisah, netral)
    q["ASP"] = -1; q["GLU"] = -1; q["LYS"] = +1; q["ARG"] = +1; q["HIS"] = 0
    # Residu termodifikasi (HETATM) yang tetap bagian rantai
    induk["MSE"] = "MET"; induk["SEP"] = "SER"; induk["TPO"] = "THR"; induk["PTR"] = "TYR"
    # Baris judul file TSV
    if (out != "") printf "rantai\tnomor\tresidu\tmuatan\n" > out
    nrantai = 0
}

# Hanya MODEL pertama
/^ENDMDL/ { exit }

/^ATOM/ || /^HETATM/ {
    r = substr($0, 18, 3); gsub(/ /, "", r)
    if ($0 ~ /^HETATM/ && !(r in induk)) next   # lewati ligan & air

    # Residu unik = rantai + nomor + kode insersi
    c = substr($0, 22, 1)
    kunci = c SUBSEP substr($0, 23, 5)
    if (kunci in seen) next
    seen[kunci] = 1

    if (!(c in ada)) { ada[c] = 1; urutan[++nrantai] = c }
    total[c]++

    # Residu bermuatan
    if (r in q) {
        n[c, r]++
        if (out != "") {
            no = substr($0, 23, 5); gsub(/ /, "", no)
            printf "%s\t%s\t%s\t%+d\n", c, no, r, q[r] > out
            nbaris++
        }
    }
}

END {
    printf "%-6s %5s %5s %5s %5s %5s %5s %5s %6s %9s %10s\n", \
        "Rantai", "ASP", "GLU", "LYS", "ARG", "HIS", "Neg", "Pos", "Total", "%Muatan", "Net(pH7)"
    for (i = 1; i <= nrantai; i++) {
        c = urutan[i]
        neg = n[c,"ASP"] + n[c,"GLU"]
        pos = n[c,"LYS"] + n[c,"ARG"]
        net = pos - neg
        pct = (total[c] > 0) ? 100 * (neg + pos) / total[c] : 0
        printf "%-6s %5d %5d %5d %5d %5d %5d %5d %6d %8.2f%% %+10d\n", c, \
            n[c,"ASP"], n[c,"GLU"], n[c,"LYS"], n[c,"ARG"], n[c,"HIS"], neg, pos, total[c], pct, net
        # Akumulasi untuk baris TOTAL
        tA += n[c,"ASP"]; tE += n[c,"GLU"]; tK += n[c,"LYS"]; tR += n[c,"ARG"]; tH += n[c,"HIS"]
        tT += total[c]
    }
    neg = tA + tE; pos = tK + tR; net = pos - neg
    pct = (tT > 0) ? 100 * (neg + pos) / tT : 0
    printf "%-6s %5d %5d %5d %5d %5d %5d %5d %6d %8.2f%% %+10d\n", "TOTAL", \
        tA, tE, tK, tR, tH, neg, pos, tT, pct, net

    print ""
    printf "Muatan bersih skenario 1 (pH 7, His netral) : %+d\n", net
    printf "Muatan bersih skenario 2 (pH < 6, His +1)  : %+d\n", net + tH

    if (out != "") {
        close(out)
        printf "\nDaftar %d residu bermuatan ditulis ke %s\n", nbaris, out
    }
}
' "$FILE"
