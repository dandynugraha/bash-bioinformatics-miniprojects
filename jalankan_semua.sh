#!/usr/bin/env bash
# Menjalankan seluruh mini-project MP01-MP13 dengan data uji dari modul.
# Keluaran ditulis ke folder hasil/ (satu subfolder per MP).
# Pemakaian: bash jalankan_semua.sh      (dari folder mana pun)
set -uo pipefail
cd "$(dirname "$0")"
chmod +x scripts/*.sh
mkdir -p hasil/mp{01..13}
S=scripts; P=data/pdb; D=data/dna

judul() { printf '\n==================== %s ====================\n' "$1"; }

judul "MP01 Residu alanin"
$S/mp01_hitung_alanin.sh $P/7DDO.pdb          > hasil/mp01/7DDO_ALA.txt
$S/mp01_hitung_alanin.sh $P/7DDO.pdb his      > hasil/mp01/7DDO_HIS.txt
$S/mp01_hitung_alanin.sh $P/2BEG.pdb          > hasil/mp01/2BEG_ALA.txt
$S/mp01_hitung_alanin.sh $P/1A8O.pdb met      > hasil/mp01/1A8O_MET.txt
grep TOTAL hasil/mp01/7DDO_ALA.txt

judul "MP02 Residu bermuatan"
$S/mp02_residu_bermuatan.sh $P/7DDO.pdb hasil/mp02/7DDO_bermuatan.tsv > hasil/mp02/7DDO_ringkasan.txt
$S/mp02_residu_bermuatan.sh $P/1A8O.pdb > hasil/mp02/1A8O_ringkasan.txt
grep TOTAL hasil/mp02/7DDO_ringkasan.txt

judul "MP03 Struktur sekunder"
for id in 7DDO 1A8O 2BEG; do $S/mp03_struktur_sekunder.sh $P/$id.pdb > hasil/mp03/$id.txt; done
head -n 8 hasil/mp03/1A8O.txt

judul "MP04 Kandungan GC"
$S/mp04_kandungan_gc.sh $D/NC_005816.fna > hasil/mp04/plasmid_gc.txt
$S/mp04_kandungan_gc.sh $D/NC_005816.ffn > hasil/mp04/cds_gc.txt
$S/mp04_kandungan_gc.sh -w 5000 -s 2500 -o hasil/mp04/kloroplas_gc.tsv $D/NC_000932.fna > hasil/mp04/kloroplas_gc.txt
tail -n 4 hasil/mp04/kloroplas_gc.txt

judul "MP05 Ringkasan PDB"
$S/mp05_ringkasan_pdb.sh $P/7DDO.pdb > hasil/mp05/7DDO_ringkasan.txt
$S/mp05_ringkasan_pdb.sh $P/1A8O.pdb > hasil/mp05/1A8O_ringkasan.txt
head -n 6 hasil/mp05/7DDO_ringkasan.txt

judul "MP06 Komposisi asam amino"
$S/mp06_komposisi_asam_amino.sh $P/7DDO.pdb      > hasil/mp06/7DDO_komposisi.txt
$S/mp06_komposisi_asam_amino.sh -c C $P/7DDO.pdb > hasil/mp06/7DDO_C_komposisi.txt
$S/mp06_komposisi_asam_amino.sh $P/2BEG.pdb      > hasil/mp06/2BEG_komposisi.txt
$S/mp06_komposisi_asam_amino.sh $P/1A8O.pdb      > hasil/mp06/1A8O_komposisi.txt
grep -h GRAVY hasil/mp06/*_komposisi.txt

judul "MP07 PDB ke FASTA"
for id in 7DDO 1A8O 2BEG; do
  $S/mp07_pdb_ke_fasta.sh -o hasil/mp07/${id}_atom.fasta $P/$id.pdb
  $S/mp07_pdb_ke_fasta.sh -s seqres -o hasil/mp07/${id}_seqres.fasta $P/$id.pdb
done

judul "MP08 Pembersihan PDB"
$S/mp08_bersihkan_pdb.sh -c A -L ZN -o hasil/mp08/7DDO_A $P/7DDO.pdb > hasil/mp08/7DDO_A_laporan.txt
$S/mp08_bersihkan_pdb.sh -o hasil/mp08/1A8O $P/1A8O.pdb > hasil/mp08/1A8O_laporan.txt
cat hasil/mp08/7DDO_A_laporan.txt

judul "MP09 Grid box docking"
$S/mp09_grid_box.sh -c A -n 374,378,402 -o hasil/mp09/vina_situs_zn.txt $P/7DDO.pdb > hasil/mp09/situs_zn.txt
$S/mp09_grid_box.sh -r ZN -o hasil/mp09/vina_zn.txt $P/7DDO.pdb > hasil/mp09/zn.txt
$S/mp09_grid_box.sh -r NAG -c A -n 902 -o hasil/mp09/vina_nag902.txt $P/7DDO.pdb > hasil/mp09/nag902.txt
cat hasil/mp09/vina_situs_zn.txt

judul "MP10 Situs pengikatan"
$S/mp10_situs_pengikatan.sh -r ZN -o hasil/mp10/zn_4A.tsv $P/7DDO.pdb > hasil/mp10/zn_4A.txt
$S/mp10_situs_pengikatan.sh -r ZN -d 6 $P/7DDO.pdb > hasil/mp10/zn_6A.txt
$S/mp10_situs_pengikatan.sh -r NAG -c C -n 601 -d 4.5 $P/7DDO.pdb > hasil/mp10/nag601_4.5A.txt
$S/mp10_situs_pengikatan.sh -r NAG -d 5 -o hasil/mp10/nag_semua_5A.tsv $P/7DDO.pdb > hasil/mp10/nag_semua_5A.txt
head -n 10 hasil/mp10/zn_4A.txt

judul "MP11 B-factor"
$S/mp11_bfactor.sh -o hasil/mp11/1A8O_bfactor.tsv $P/1A8O.pdb > hasil/mp11/1A8O_bfactor.txt
$S/mp11_bfactor.sh $P/2BEG.pdb > hasil/mp11/2BEG_bfactor.txt 2>&1
$S/mp11_bfactor.sh -n 3 -o hasil/mp11/7DDO_bfactor.tsv $P/7DDO.pdb > hasil/mp11/7DDO_bfactor.txt
head -n 5 hasil/mp11/1A8O_bfactor.txt

judul "MP12 Statistik FASTA"
$S/mp12_statistik_fasta.sh $D/NC_005816.ffn > hasil/mp12/cds_pPCP1.txt
$S/mp12_statistik_fasta.sh $D/NC_000932.fna > hasil/mp12/kloroplas.txt
$S/mp12_statistik_fasta.sh $D/uji_rusak.fa  > hasil/mp12/uji_rusak.txt
head -n 12 hasil/mp12/cds_pPCP1.txt

judul "MP13 Reverse complement dan transkripsi"
$S/mp13_revcomp_transkripsi.sh $D/NC_005816.ffn > hasil/mp13/NC_005816_cds_rc.fa
$S/mp13_revcomp_transkripsi.sh -m rna $D/NC_005816.ffn > hasil/mp13/NC_005816_cds_rna.fa
for m in rc c r rna rna-t; do $S/mp13_revcomp_transkripsi.sh -m $m $D/uji.fa; done
$S/mp13_cek_untai_minus.sh $D/NC_005816.fna $D/NC_005816_ncbi2026.ffn > hasil/mp13/cek_untai_minus.txt
cat hasil/mp13/cek_untai_minus.txt

printf '\nSelesai. Semua keluaran ada di folder hasil/.\n'
