#!/usr/bin/env bash
# MP10 - Residu situs pengikatan di sekitar ligan (berdasarkan jarak atom)
# Pemakaian: mp10_situs_pengikatan.sh -r LIGAN [-c RANTAI] [-n NOMOR] [-d CUTOFF] [-o out.tsv] <file.pdb>
set -euo pipefail

usage() {
    cat <<EOF
Pemakaian: $(basename "$0") -r LIGAN [-c RANTAI] [-n NOMOR] [-d CUTOFF] [-o out.tsv] <file.pdb>
  -r LIGAN   nama residu ligan (wajib), mis. ZN atau NAG
  -c RANTAI  rantai ligan (opsional)
  -n NOMOR   nomor residu ligan (opsional)
  -d CUTOFF  radius dalam Angstrom (default 4.0)
  -o FILE    simpan tabel residu ke file TSV
EOF
    exit "${1:-0}"
}

# Opsi
LIG=""; CH=""; NUM=""; CUT=4.0; OUT=""
while getopts ':r:c:n:d:o:h' opsi; do
    case "$opsi" in
        r) LIG=$(echo "$OPTARG" | tr '[:lower:]' '[:upper:]') ;;
        c) CH=$OPTARG ;;
        n) NUM=$OPTARG ;;
        d) CUT=$OPTARG ;;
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
[[ -z "$LIG" ]] && { echo "Error: opsi -r LIGAN wajib diisi." >&2; exit 1; }

TMP=$(mktemp)
trap 'rm -f "$TMP" "$TMP.n"' EXIT

# awk membaca file yang sama dua kali: lintasan 1 = ligan, lintasan 2 = protein
LC_ALL=C awk -v nfile="$TMP.n" -v lig="$LIG" -v ch="$CH" -v num="$NUM" -v cut="$CUT" '
FNR == 1 { lintasan++; selesai = 0 }
/^ENDMDL/ { selesai = 1 }
selesai { next }
lintasan == 1 && /^HETATM/ {
    r = substr($0, 18, 3); gsub(/ /, "", r)
    if (r != lig) next
    if (ch != "" && substr($0, 22, 1) != ch) next
    if (num != "" && substr($0, 23, 4) + 0 != num + 0) next
    alt = substr($0, 17, 1); if (alt != " " && alt != "A") next
    nl++
    lx[nl] = substr($0, 31, 8) + 0; ly[nl] = substr($0, 39, 8) + 0; lz[nl] = substr($0, 47, 8) + 0
    la = substr($0, 13, 4); gsub(/ /, "", la)
    lnama[nl] = la "/" r substr($0, 23, 4) + 0
}
lintasan == 2 && /^ATOM/ {
    if (nl == 0) exit
    alt = substr($0, 17, 1); if (alt != " " && alt != "A") next
    x = substr($0, 31, 8) + 0; y = substr($0, 39, 8) + 0; z = substr($0, 47, 8) + 0
    c = substr($0, 22, 1); no = substr($0, 23, 4) + 0; r = substr($0, 18, 3)
    pa = substr($0, 13, 4); gsub(/ /, "", pa)
    for (i = 1; i <= nl; i++) {
        # Bandingkan kuadrat jarak agar sqrt hanya dipakai saat mencetak
        d2 = (x - lx[i])^2 + (y - ly[i])^2 + (z - lz[i])^2
        if (d2 <= cut * cut) {
            k = c SUBSEP no SUBSEP r
            if (!(k in dmin) || d2 < dmin[k]) { dmin[k] = d2; ap[k] = pa; al[k] = lnama[i] }
        }
    }
}
END {
    print nl + 0 > nfile
    for (k in dmin) {
        split(k, p, SUBSEP)
        printf "%s\t%d\t%s\t%.2f\t%s\t%s\n", p[1], p[2], p[3], sqrt(dmin[k]), ap[k], al[k]
    }
}
' "$FILE" "$FILE" | sort -t$'\t' -k4,4n > "$TMP"

NL=$(cat "$TMP.n")
if [[ "$NL" -eq 0 ]]; then
    echo "Error: ligan $LIG${CH:+ rantai $CH}${NUM:+ nomor $NUM} tidak ditemukan." >&2
    exit 1
fi

echo "Ligan: $LIG${CH:+ rantai $CH}${NUM:+ nomor $NUM} ($NL atom), cutoff $CUT A"
printf "%-6s %-6s %-6s %8s  %-10s %s\n" "Rantai" "Nomor" "Residu" "Jarak" "AtomProt" "AtomLigan"
awk -F'\t' '{ printf "%-6s %-6s %-6s %7.2f   %-10s %s\n", $1, $2, $3, $4, $5, $6 }' "$TMP"
echo "Jumlah residu: $(wc -l < "$TMP")"

# Perintah seleksi PyMOL: nomor residu per rantai digabung dengan +
awk -F'\t' '
{ if (!($1 in s)) { urut[++n] = $1; s[$1] = $2 } else s[$1] = s[$1] "+" $2 }
END {
    if (n == 0) exit
    cmd = "select situs, "
    for (i = 1; i <= n; i++) cmd = cmd (i > 1 ? " or " : "") "(chain " urut[i] " and resi " s[urut[i]] ")"
    print "PyMOL: " cmd
}' "$TMP"

if [[ -n "$OUT" ]]; then
    { printf "rantai\tnomor\tresidu\tjarak_min\tatom_protein\tatom_ligan\n"; cat "$TMP"; } > "$OUT"
    echo "Tabel ditulis ke $OUT"
fi
