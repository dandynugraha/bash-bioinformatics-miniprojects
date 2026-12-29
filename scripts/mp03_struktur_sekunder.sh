#!/usr/bin/env bash
# MP03: Menghitung alpha-heliks dan beta-sheet dari rekaman HELIX/SHEET
# Pemakaian: mp03_struktur_sekunder.sh [-d] <file.pdb>
set -euo pipefail

usage() {
    echo "Pemakaian: $(basename "$0") [-d] <file.pdb>"
    echo "  -d   tampilkan juga daftar segmen heliks dan strand"
    echo "  -h   tampilkan bantuan ini"
    exit "${1:-0}"
}

# ini opsi -d dan -h dengan getopts
DETAIL=0
while getopts ':dh' opsi; do
    case "$opsi" in
        d) DETAIL=1 ;;
        h) usage 0 ;;
        *) echo "Error: opsi -$OPTARG tidak dikenal." >&2; usage 1 ;;
    esac
done
shift $((OPTIND - 1))

# bagian u/ validasi argumennya
[[ $# -lt 1 ]] && usage 1
FILE=$1
[[ -f "$FILE" ]] || { echo "Error: file '$FILE' tidak ditemukan." >&2; exit 1; }

echo "File: $FILE"
LC_ALL=C awk -v detail="$DETAIL" '
function trim(s) { gsub(/^ +| +$/, "", s); return s }

# HELIX: rantai 20, awal 22-25, akhir 34-37, kelas 39-40
/^HELIX / {
    c = substr($0, 20, 1); a = substr($0, 22, 4) + 0; b = substr($0, 34, 4) + 0
    kelas = substr($0, 39, 2) + 0
    nheliks++
    if (kelas == 1) nalpha++
    else if (kelas == 5) n310++
    for (i = a; i <= b; i++) H[c ":" i] = 1
    seg[++nseg] = sprintf("HELIX  rantai %s  %5d - %-5d kelas %d (%d residu)", c, a, b, kelas, b - a + 1)
    next
}

# SHEET: ID 12-14, rantai 22, awal 23-26, akhir 34-37; 1 baris = 1 strand
/^SHEET / {
    id = trim(substr($0, 12, 3)); c = substr($0, 22, 1)
    a = substr($0, 23, 4) + 0; b = substr($0, 34, 4) + 0
    nstrand++
    if (!(id in sheet)) { sheet[id] = 1; nsheet++ }
    for (i = a; i <= b; i++) E[c ":" i] = 1
    seg[++nseg] = sprintf("STRAND rantai %s  %5d - %-5d sheet %s (%d residu)", c, a, b, id, b - a + 1)
    next
}

# Hanya MODEL pertama
/^ENDMDL/ { selesai = 1 }

# Residu unik (rantai + nomor + insersi) dari ATOM dan HETATM residu termodifikasi
(/^ATOM/ || (/^HETATM/ && substr($0, 18, 3) ~ /^(MSE|SEP|TPO|PTR)$/)) && !selesai {
    c = substr($0, 22, 1); kunci = c SUBSEP substr($0, 23, 5)
    if (kunci in seen) next
    seen[kunci] = 1
    if (!(c in tot)) urutan[++nr] = c
    tot[c]++
    k = c ":" (substr($0, 23, 4) + 0)
    if (k in H) h[c]++
    else if (k in E) e[c]++
}

END {
    if (nheliks + nstrand == 0) {
        print "Tidak ada rekaman HELIX/SHEET di file ini."
        print "Saran: hitung struktur sekunder dengan DSSP (mkdssp) terlebih dahulu."
        exit
    }
    printf "Heliks total        : %d\n", nheliks
    printf "  alpha-heliks (1)  : %d\n", nalpha
    printf "  heliks 3-10 (5)   : %d\n", n310
    printf "Beta-strand         : %d\n", nstrand
    printf "Beta-sheet          : %d\n\n", nsheet

    printf "%-7s %7s %9s %9s %9s\n", "Rantai", "Residu", "%Heliks", "%Strand", "%Lainnya"
    for (i = 1; i <= nr; i++) {
        c = urutan[i]
        ph = 100 * h[c] / tot[c]; pe = 100 * e[c] / tot[c]
        printf "%-7s %7d %8.1f%% %8.1f%% %8.1f%%\n", c, tot[c], ph, pe, 100 - ph - pe
        T += tot[c]; TH += h[c]; TE += e[c]
    }
    printf "%-7s %7d %8.1f%% %8.1f%% %8.1f%%\n", "TOTAL", T, 100*TH/T, 100*TE/T, 100 - 100*TH/T - 100*TE/T

    if (detail) {
        print "\nDaftar segmen:"
        for (i = 1; i <= nseg; i++) print "  " seg[i]
    }
}
' "$FILE"
