#!/usr/bin/env bash
# MP07 - Ekstraksi sekuen protein dari file PDB ke format FASTA
# Pemakaian: mp07_pdb_ke_fasta.sh [-s atom|seqres] [-c RANTAI] [-o out.fasta] <file.pdb>
set -euo pipefail

usage() {
    echo "Pemakaian: $(basename "$0") [-s atom|seqres] [-c RANTAI] [-o out.fasta] <file.pdb>"
    echo "  -s SUMBER  atom (residu termodelkan, default) atau seqres (sekuen deposit)"
    echo "  -c RANTAI  hanya rantai tertentu (mis. -c A atau -c AC)"
    echo "  -o FILE    tulis FASTA ke file (default stdout)"
    echo "Laporan panjang dan celah residu dikirim ke stderr."
    exit "${1:-0}"
}

# Opsi dengan getopts
SUMBER=atom; RANTAI=""; OUT=""
while getopts ':s:c:o:h' opsi; do
    case "$opsi" in
        s) SUMBER=$OPTARG ;;
        c) RANTAI=$OPTARG ;;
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
[[ "$SUMBER" == atom || "$SUMBER" == seqres ]] || { echo "Error: -s harus atom atau seqres." >&2; exit 1; }

# Nama cadangan bila HEADER tidak memuat ID: nama file tanpa .pdb
CADANGAN=$(basename "$FILE" .pdb)

ekstrak() {
LC_ALL=C awk -v sumber="$SUMBER" -v pilih="$RANTAI" -v cadangan="$CADANGAN" '
BEGIN {
    # Kamus kode 3 -> 1 huruf dari dua string paralel
    n = split("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL MSE SEP TPO", t3, " ")
    split("A R N D C Q E G H I L K M F P S T W Y V M S T", t1, " ")
    for (i = 1; i <= n; i++) aa[t3[i]] = t1[i]
}
function huruf(r) { return (r in aa) ? aa[r] : "X" }
function catat(c) { if (!(c in sek)) { urut[++nr] = c; sek[c] = "" } }

/^HEADER/ { id = substr($0, 63, 4); gsub(/ /, "", id) }

# Mode seqres: residu di kolom 20, 24, ..., 68
/^SEQRES/ && sumber == "seqres" {
    c = substr($0, 12, 1)
    if (pilih != "" && index(pilih, c) == 0) next
    catat(c)
    for (i = 0; i < 13; i++) {
        r = substr($0, 20 + 4 * i, 3); gsub(/ /, "", r)
        if (r != "") sek[c] = sek[c] huruf(r)
    }
}

/^ENDMDL/ { selesai = 1 }

# Mode atom: residu unik MODEL pertama, HETATM hanya bila ada di kamus
(/^ATOM/ || /^HETATM/) && sumber == "atom" && !selesai {
    r = substr($0, 18, 3); gsub(/ /, "", r); c = substr($0, 22, 1)
    if (/^HETATM/ && !(r in aa)) next
    if (pilih != "" && index(pilih, c) == 0) next
    kunci = c SUBSEP substr($0, 23, 5)
    if (kunci in seen) next
    seen[kunci] = 1
    catat(c)
    no = substr($0, 23, 4) + 0
    # Deteksi celah: nomor melompat lebih dari 1
    if ((c in akhir) && no > akhir[c] + 1) celah[c] = celah[c] sprintf(" %d-%d", akhir[c] + 1, no - 1)
    if (!(c in awal)) awal[c] = no
    akhir[c] = no
    sek[c] = sek[c] huruf(r)
}

END {
    if (id == "") id = cadangan
    label = (sumber == "atom") ? "ATOM" : "SEQRES"
    for (i = 1; i <= nr; i++) {
        c = urut[i]; L = length(sek[c])
        printf ">%s_%s sumber=%s panjang=%d\n", id, c, label, L
        for (p = 1; p <= L; p += 60) print substr(sek[c], p, 60)
        # Laporan ke stderr agar tidak tercampur dengan FASTA
        if (sumber == "atom")
            printf "%s_%s: %d residu (nomor %d-%d), celah:%s\n", id, c, L, awal[c], akhir[c], (celah[c] == "" ? " tidak ada" : celah[c]) > "/dev/stderr"
        else
            printf "%s_%s: %d residu (SEQRES)\n", id, c, L > "/dev/stderr"
    }
}
' "$FILE"
}

# Tulis ke file atau stdout
if [[ -n "$OUT" ]]; then
    ekstrak > "$OUT"
    echo "FASTA ditulis ke $OUT" >&2
else
    ekstrak
fi
