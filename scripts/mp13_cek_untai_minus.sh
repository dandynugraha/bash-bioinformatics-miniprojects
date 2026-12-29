#!/usr/bin/env bash
# MP13 (analisis tambahan) - Memeriksa gen untai minus dengan reverse complement
# Pemakaian: mp13_cek_untai_minus.sh <genom.fna> <cds.ffn>
# Untuk tiap CDS berlokasi complement(a..b): potong genom a..b (untai plus),
# reverse complement dengan mp13_revcomp_transkripsi.sh, lalu bandingkan
# dengan sekuen CDS dari NCBI (yang sudah ditulis 5'->3' untai koding).
set -euo pipefail

usage() {
    echo "Pemakaian: $(basename "$0") <genom.fna> <cds.ffn>"
    exit "${1:-0}"
}
[[ "${1:-}" == "-h" ]] && usage 0
[[ $# -lt 2 ]] && usage 1
GENOM=$1
CDS=$2
for f in "$GENOM" "$CDS"; do
    [[ -f "$f" ]] || { echo "Error: file '$f' tidak ditemukan." >&2; exit 1; }
done
RC="$(dirname "$0")/mp13_revcomp_transkripsi.sh"
TMP=$(mktemp -d)
trap 'rm -rf -- "$TMP"' EXIT

# Genom sebagai satu string (untai plus)
genom=$(grep -v '^>' "$GENOM" | tr -d '\n\r ')

printf '%-8s %-24s %8s %5s %6s %6s\n' "Gen" "Lokasi" "Panjang" "Awal" "Akhir" "Cocok"
# Ambil CDS untai minus: header berisi [location=complement(a..b)]
awk '
    /^>/ { if (h != "") print h "\t" s; h = $0; s = ""; next }
    { s = s $0 }
    END { if (h != "") print h "\t" s }
' "$CDS" | grep 'location=complement(' | while IFS=$'\t' read -r header seq_ncbi; do
    lokasi=$(sed -E 's/.*location=complement\(([0-9]+)\.\.([0-9]+)\).*/\1 \2/' <<< "$header")
    read -r a b <<< "$lokasi"
    gen=$(sed -nE 's/.*\[gene=([^]]+)\].*/\1/p' <<< "$header")
    [[ -z "$gen" ]] && gen=$(sed -nE 's/.*\[locus_tag=([^]]+)\].*/\1/p' <<< "$header" | sed 's/YP_//')

    # Potong untai plus a..b, lalu reverse complement
    printf '>potong_%s_%s\n%s\n' "$a" "$b" "${genom:a-1:b-a+1}" > "$TMP/plus.fa"
    seq_rc=$(bash "$RC" -m rc "$TMP/plus.fa" | grep -v '^>' | tr -d '\n')

    cocok=TIDAK
    [[ "$seq_rc" == "$seq_ncbi" ]] && cocok=YA
    printf '%-8s %-24s %8d %5s %6s %6s\n' "$gen" "complement($a..$b)" "${#seq_rc}" \
        "${seq_rc:0:3}" "${seq_rc: -3}" "$cocok"
done
