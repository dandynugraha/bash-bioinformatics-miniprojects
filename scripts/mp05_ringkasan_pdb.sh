#!/usr/bin/env bash
# MP05: Ringkasan isi file PDB ("kartu identitas" struktur)
# Pemakaian: mp05_ringkasan_pdb.sh <file.pdb>
set -euo pipefail

usage() {
    echo "Pemakaian: $(basename "$0") <file.pdb>"
    exit "${1:-0}"
}
[[ "${1:-}" == "-h" ]] && usage 0
[[ $# -lt 1 ]] && usage 1
FILE=$1
[[ -f "$FILE" ]] || { echo "Error: file '$FILE' tidak ditemukan." >&2; exit 1; }

LC_ALL=C awk '
function trim(s) { gsub(/^ +| +$/, "", s); gsub(/  +/, " ", s); return s }
BEGIN {
    # Residu termodifikasi yang tetap dihitung sebagai bagian rantai polimer
    split("MSE SEP TPO PTR CSO MLY HYP", m, " "); for (i in m) modif[m[i]] = 1
}

# Informasi umum dari HEADER, EXPDTA, REMARK 2
/^HEADER/ { klas = trim(substr($0, 11, 40)); tgl = trim(substr($0, 51, 9)); id = trim(substr($0, 63, 4)) }
/^EXPDTA/ { metode = metode trim(substr($0, 11, 70)) }
/^REMARK   2 RESOLUTION/ { res = trim(substr($0, 24, 20)) }

# Rekaman multi-baris: gabungkan kolom 11-80
/^TITLE / { judul = judul " " trim(substr($0, 11, 70)) }
/^COMPND/ { compnd = compnd " " trim(substr($0, 11, 70)) }
/^SOURCE/ { source = source " " trim(substr($0, 11, 70)) }

# Penghitung MODEL dan SSBOND
/^MODEL /  { nmodel++ }
/^SSBOND/  { nss++ }
/^ENDMDL/  { selesai = 1 }

# Atom MODEL pertama: polimer, air, atau ligan/ion
(/^ATOM/ || /^HETATM/) && !selesai {
    r = trim(substr($0, 18, 3)); c = substr($0, 22, 1); no = substr($0, 23, 4) + 0
    kunci = c SUBSEP substr($0, 23, 5)
    if (/^HETATM/) nhet++
    if (/^ATOM/ || (r in modif)) {
        # rantai polimer
        if (!(c in natom)) { urut[++nr] = c; awal[c] = no }
        natom[c]++; akhir[c] = no
        if (!(kunci in seen)) { seen[kunci] = 1; nres[c]++ }
        if (r in modif && !((r, kunci) in sudah_mod)) { sudah_mod[r, kunci] = 1; nmod[r]++ }
    } else if (r == "HOH" || r == "WAT") {
        if (!(kunci in air)) { air[kunci] = 1; nair++ }
    } else {
        k = r "|" c "|" no
        if (!(k in lig)) ligurut[++nl] = k
        lig[k]++
    }
}

END {
    printf "ID PDB        : %s\n", id
    printf "Klasifikasi   : %s\n", klas
    printf "Tanggal       : %s\n", tgl
    printf "Judul         : %s\n", trim(judul)
    printf "Metode        : %s\n", metode
    printf "Resolusi      : %s\n", (res == "" ? "-" : res)
    printf "Jumlah MODEL  : %d\n", (nmodel == 0 ? 1 : nmodel)

    # Pasangan MOLECULE - CHAIN dari COMPND
    print "\nMolekul:"
    n = split(compnd, tok, ";")
    for (i = 1; i <= n; i++) {
        t = trim(tok[i])
        if (t ~ /^MOLECULE:/) mol = trim(substr(t, 10))
        if (t ~ /^CHAIN:/)    printf "  - %s (rantai %s)\n", mol, trim(substr(t, 7))
    }
    print "Organisme:"
    n = split(source, tok, ";")
    for (i = 1; i <= n; i++) {
        t = trim(tok[i])
        if (t ~ /^ORGANISM_SCIENTIFIC:/) printf "  - %s\n", trim(substr(t, 21))
    }

    print "\nRantai  Residu   Atom  Nomor"
    for (i = 1; i <= nr; i++) {
        c = urut[i]
        printf "%-6s %7d %6d  %d-%d\n", c, nres[c], natom[c], awal[c], akhir[c]
    }
    for (r in nmod) printf "Residu termodifikasi: %s x %d (dihitung sebagai bagian rantai)\n", r, nmod[r]

    printf "\nAtom HETATM   : %d\n", nhet
    printf "Molekul air   : %d\n", nair
    printf "Ligan/ion     : %d\n", nl
    for (i = 1; i <= nl; i++) {
        split(ligurut[i], p, "|")
        printf "  %-4s rantai %s nomor %-5s %3d atom\n", p[1], p[2], p[3], lig[ligurut[i]]
    }
    printf "SSBOND        : %d\n", nss
}
' "$FILE"
