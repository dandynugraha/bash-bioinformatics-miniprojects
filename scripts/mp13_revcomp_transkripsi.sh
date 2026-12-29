#!/usr/bin/env bash
# MP13 - Reverse complement dan transkripsi DNA pada file multi-FASTA
# Pemakaian: mp13_revcomp_transkripsi.sh [-m MODE] [-w LEBAR] <file.fasta>
set -euo pipefail

usage() {
    cat <<EOF
Pemakaian: $(basename "$0") [-m MODE] [-w LEBAR] <file.fasta>
  -m MODE   rc    reverse complement (default)
            c     complement saja
            r     reverse saja
            rna   transkripsi untai koding (T -> U)
            rna-t transkripsi dari untai cetakan (reverse complement, lalu T -> U)
  -w LEBAR  jumlah huruf per baris sekuen keluaran (default 60)
  -h        tampilkan bantuan ini
Hasil ditulis ke stdout dalam format FASTA.
EOF
    exit "${1:-0}"
}

# Opsi -m, -w, -h dengan getopts
MODE=rc
LEBAR=60
while getopts ':m:w:h' opsi; do
    case "$opsi" in
        m) MODE=$OPTARG ;;
        w) LEBAR=$OPTARG ;;
        h) usage 0 ;;
        :) echo "Error: opsi -$OPTARG butuh nilai." >&2; usage 1 ;;
        *) echo "Error: opsi -$OPTARG tidak dikenal." >&2; usage 1 ;;
    esac
done
shift $((OPTIND - 1))

# Validasi argumen dan nilai opsi
[[ $# -lt 1 ]] && usage 1
FILE=$1
[[ -f "$FILE" ]] || { echo "Error: file '$FILE' tidak ditemukan." >&2; exit 1; }
[[ "$LEBAR" =~ ^[1-9][0-9]*$ ]] || { echo "Error: LEBAR harus bilangan bulat positif." >&2; exit 1; }

# Pasangan komplemen IUPAC (huruf besar dan kecil)
# A<->T, C<->G, R<->Y, K<->M, B<->V, D<->H; S, W, N komplemen dirinya sendiri
ASAL='ACGTRYKMBVDHSWNacgtrykmbvdhswn'
KOMP='TGCAYRMKVBHDSWNtgcayrmkvbhdswn'

# Pilih pipeline sesuai mode; tiap cabang mendefinisikan proses()
case "$MODE" in
    rc)    LABEL="reverse_complement"
           proses() { rev | tr "$ASAL" "$KOMP"; } ;;
    c)     LABEL="complement"
           proses() { tr "$ASAL" "$KOMP"; } ;;
    r)     LABEL="reverse"
           proses() { rev; } ;;
    rna)   LABEL="rna_untai_koding"
           proses() { tr 'Tt' 'Uu'; } ;;
    rna-t) LABEL="rna_dari_untai_cetakan"
           proses() { rev | tr "$ASAL" "$KOMP" | tr 'Tt' 'Uu'; } ;;
    *)     echo "Error: mode '$MODE' tidak dikenal (rc, c, r, rna, rna-t)." >&2; exit 1 ;;
esac

# Linearisasi FASTA: satu baris "header<TAB>sekuen" per rekaman
linearisasi() {
    awk '
        /^>/ { if (h != "") print h "\t" s; h = $0; s = ""; next }
        { gsub(/[ \r]/, ""); s = s $0 }
        END { if (h != "") print h "\t" s }
    ' "$1"
}

# Proses setiap rekaman: header + label mode, lalu sekuen dibungkus LEBAR
linearisasi "$FILE" | while IFS=$'\t' read -r header seq; do
    printf '%s mode=%s\n' "$header" "$LABEL"
    [[ -n "$seq" ]] && printf '%s\n' "$seq" | proses | fold -w "$LEBAR"
done
