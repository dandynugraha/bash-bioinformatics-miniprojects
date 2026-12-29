# Bash for Bioinformatics

Thirteen small command-line tools for PDB and FASTA files. They are written in plain **Bash + awk** and need no Python or other dependencies. I built them during the *Praktikum Pemrograman Bioinformatika* course at IPB University (2026).

Every script prints a usage summary with `-h` and exits non-zero on bad input. It also writes plain text or TSV, so the output can be piped into other tools. The comments and output inside the scripts are in Indonesian.

## Tools

| # | Script | What it does |
|---|---|---|
| 01 | `mp01_hitung_alanin.sh` | Count a residue type (alanine by default) per chain |
| 02 | `mp02_residu_bermuatan.sh` | Charged residues per chain and net protein charge |
| 03 | `mp03_struktur_sekunder.sh` | α-helix / β-sheet counts from HELIX and SHEET records |
| 04 | `mp04_kandungan_gc.sh` | GC content per sequence and over a sliding window |
| 05 | `mp05_ringkasan_pdb.sh` | One-page summary of a PDB entry |
| 06 | `mp06_komposisi_asam_amino.sh` | Amino-acid composition, property classes, GRAVY index |
| 07 | `mp07_pdb_ke_fasta.sh` | Extract sequences (ATOM or SEQRES) to FASTA |
| 08 | `mp08_bersihkan_pdb.sh` | Clean a PDB for docking/MD: pick chain, drop water, ligands or H |
| 09 | `mp09_grid_box.sh` | Geometric centre, centre of mass, and an AutoDock Vina grid box |
| 10 | `mp10_situs_pengikatan.sh` | Binding-site residues within a distance cutoff of a ligand |
| 11 | `mp11_bfactor.sh` | CA B-factor statistics, z-scores, estimated RMSF |
| 12 | `mp12_statistik_fasta.sh` | FASTA statistics and QC (length, N50, GC, invalid characters) |
| 13 | `mp13_revcomp_transkripsi.sh` | Reverse complement and transcription of multi-FASTA |
| 13+ | `mp13_cek_untai_minus.sh` | Check minus-strand genes against NCBI CDS using the reverse complement |

## Run

```bash
bash jalankan_semua.sh            # runs every tool on the test data, writes to hasil/
scripts/mp09_grid_box.sh -h       # usage of a single tool
scripts/mp10_situs_pengikatan.sh -r ZN -d 4 data/pdb/7DDO.pdb
```

Tested with GNU Bash 5 and gawk on Ubuntu 24.04 (WSL2).

## Layout

```
scripts/   the 14 tools
data/pdb/  1A8O, 2BEG, 7DDO (RCSB PDB)
data/dna/  chloroplast genome NC_000932, Yersinia plasmid pPCP1 NC_005816 (NCBI), small test files
hasil/     reference output of jalankan_semua.sh
```
