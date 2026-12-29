#!/usr/bin/env bash
# MP09 - Pusat geometri, pusat massa, dan grid box docking AutoDock Vina
# Pemakaian: mp09_grid_box.sh [-r RESIDU] [-c RANTAI] [-n NOMOR] [-p PADDING] [-m UKURAN_MIN] [-o vina_config.txt] <file.pdb>
set -euo pipefail

usage() {
    cat <<EOF
Pemakaian: $(basename "$0") [-r RESIDU] [-c RANTAI] [-n NOMOR] [-p PADDING] [-m UKURAN_MIN] [-o FILE] <file.pdb>
  -r RESIDU   nama residu, boleh daftar dipisah koma (mis. ZN atau ZN,NAG)
  -c RANTAI   ID rantai (mis. A atau AC)
  -n NOMOR    nomor residu, boleh daftar dipisah koma (mis. 374,378,402)
  -p PADDING  jarak tambahan tiap sisi kotak, A (default 5)
  -m MIN      ukuran kotak minimum tiap sumbu, A (default 20)
  -o FILE     file konfigurasi Vina (default vina_config.txt)
Minimal satu seleksi (-r, -c, atau -n) harus diberikan.
EOF
    exit "${1:-0}"
}

# Opsi seleksi dan parameter kotak
RES=""; CH=""; NUM=""; PAD=5; MIN=20; OUT="vina_config.txt"
while getopts ':r:c:n:p:m:o:h' opsi; do
    case "$opsi" in
        r) RES=$(echo "$OPTARG" | tr '[:lower:]' '[:upper:]') ;;
        c) CH=$OPTARG ;;
        n) NUM=$OPTARG ;;
        p) PAD=$OPTARG ;;
        m) MIN=$OPTARG ;;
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
[[ -z "$RES$CH$NUM" ]] && { echo "Error: berikan minimal satu seleksi (-r, -c, atau -n)." >&2; exit 1; }

LC_ALL=C awk -v res="$RES" -v ch="$CH" -v num="$NUM" -v pad="$PAD" -v lmin="$MIN" -v out="$OUT" '
BEGIN {
    # Daftar dipisah koma -> himpunan agar bisa diperiksa dengan "in"
    n = split(res, a, ","); for (i = 1; i <= n; i++) R[a[i]] = 1
    n = split(num, a, ","); for (i = 1; i <= n; i++) N[a[i] + 0] = 1
    # Massa atom (g/mol)
    massa["H"] = 1.008; massa["C"] = 12.011; massa["N"] = 14.007; massa["O"] = 15.999
    massa["S"] = 32.06; massa["SE"] = 78.971; massa["ZN"] = 65.38
}
/^ENDMDL/ { exit }
/^ATOM/ || /^HETATM/ {
    alt = substr($0, 17, 1); if (alt != " " && alt != "A") next
    r = substr($0, 18, 3); gsub(/ /, "", r); c = substr($0, 22, 1); no = substr($0, 23, 4) + 0
    # Lewati atom yang tidak cocok dengan seleksi (semua kriteria digabung dengan AND)
    if (res != "" && !(r in R)) next
    if (ch  != "" && index(ch, c) == 0) next
    if (num != "" && !(no in N)) next

    x = substr($0, 31, 8) + 0; y = substr($0, 39, 8) + 0; z = substr($0, 47, 8) + 0
    n_at++
    sx += x; sy += y; sz += z
    if (n_at == 1) { minx = maxx = x; miny = maxy = y; minz = maxz = z }
    if (x < minx) minx = x; if (x > maxx) maxx = x
    if (y < miny) miny = y; if (y > maxy) maxy = y
    if (z < minz) minz = z; if (z > maxz) maxz = z

    # Pusat massa: elemen dari kolom 77-78
    el = substr($0, 77, 2); gsub(/ /, "", el); el = toupper(el)
    if (!(el in massa)) { tak_dikenal[el]++; m = 12.011 } else m = massa[el]
    mx += m * x; my += m * y; mz += m * z; mt += m
}
function ukuran(lo, hi,   L) { L = hi - lo + 2 * pad; return (L < lmin) ? lmin : L }
END {
    if (n_at == 0) { print "Error: tidak ada atom yang cocok dengan seleksi." > "/dev/stderr"; exit 1 }
    gx = sx / n_at; gy = sy / n_at; gz = sz / n_at
    Lx = ukuran(minx, maxx); Ly = ukuran(miny, maxy); Lz = ukuran(minz, maxz)
    printf "Atom terpilih : %d\n", n_at
    printf "Pusat geometri: %8.3f %8.3f %8.3f\n", gx, gy, gz
    printf "Pusat massa   : %8.3f %8.3f %8.3f\n", mx / mt, my / mt, mz / mt
    printf "Minimum       : %8.3f %8.3f %8.3f\n", minx, miny, minz
    printf "Maksimum      : %8.3f %8.3f %8.3f\n", maxx, maxy, maxz
    printf "Ukuran kotak  : %.3f x %.3f x %.3f A (padding %s, minimum %s)\n", Lx, Ly, Lz, pad, lmin
    printf "Volume kotak  : %.1f A^3\n", Lx * Ly * Lz
    if (Lx * Ly * Lz > 27000) print "PERINGATAN: volume > 27000 A^3; pencarian Vina bisa lambat dan kurang akurat."
    for (e in tak_dikenal) printf "Catatan: elemen %s tidak ada di tabel massa (dianggap 12.011)\n", e
    # Enam baris konfigurasi Vina
    printf "center_x = %.3f\ncenter_y = %.3f\ncenter_z = %.3f\n", gx, gy, gz > out
    printf "size_x = %.3f\nsize_y = %.3f\nsize_z = %.3f\n", Lx, Ly, Lz > out
    printf "Konfigurasi Vina ditulis ke %s\n", out
}
' "$FILE"
