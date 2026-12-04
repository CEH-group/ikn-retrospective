# Pipeline INLA terstruktur: Studi retrospective kasus malaria & dengue di Kalimantan Timur

> 🇬🇧 [English version](README.md)

Quarto **book** berisi 11 bab (satu per langkah), satu set fungsi R bersama, dan
output RDS antar-langkah. Satu sumber menghasilkan dua buku — malaria dan dengue —
lewat profil Quarto.

```
inla_pipeline/
├── _quarto.yml                   ← konfigurasi buku (urutan bab, format, bagian)
├── _quarto-malaria.yml           ← profil: judul + folder output buku malaria
├── _quarto-dengue.yml            ← profil: judul + folder output buku dengue
├── _environment-malaria          ← PIPELINE_DISEASE=malaria
├── _environment-dengue           ← PIPELINE_DISEASE=dengue
├── index.qmd                     Pendahuluan (alur, cara render, prinsip)
├── 01_eksplorasi_outcome.qmd     Langkah 1   ┐ Bagian I — Data & hipotesis
├── 01b_visualisasi_kovariat.qmd  Langkah 1b  ┘
├── 02_likelihood.qmd             Langkah 2   ┐
├── 03_temporal_re.qmd            Langkah 3   │ Bagian II — Likelihood & efek acak
├── 04_spatial_re.qmd             Langkah 4   │
├── 05_spatiotemporal_re.qmd      Langkah 5   ┘
├── 06_kovariat_univariat.qmd     Langkah 6   ┐
├── 07_kovariat_lag.qmd           Langkah 7   │ Bagian III — Seleksi kovariat
├── 08_multivariat.qmd            Langkah 8   ┘
├── 09_kovariat_plus_re.qmd       Langkah 9   ┐ Bagian IV — Model final & IKN
├── 10_efek_ikn.qmd               Langkah 10  ┘
├── A1_rekomendasi.qmd            Lampiran A — rekomendasi & daftar verifikasi
├── A2_referensi_fungsi.qmd       Lampiran B — daftar fungsi (dibaca otomatis dari R/)
├── styles.css
├── R/
│   ├── 00_config.R               ← SATU-SATUNYA tempat mengatur kolom, path, kandidat, ambang
│   ├── fn_data.R                 ← validasi, lag/MA, frame master, graf, get_disease()
│   ├── fn_explore.R              ← dekomposisi asosiasi, profil lag, DiD deskriptif (Langkah 1b)
│   ├── fn_inla.R                 ← pustaka efek acak, fit + cache, metrik, seleksi, eliminasi mundur
│   ├── fn_plots.R                ← plot ΔIC, deret waktu, efek acak, forest, PIT, obs-vs-fit
│   └── load_all.R
├── run_all.R                     ← bangun kedua buku
├── data/                         ← CSV, GeoPackage/shapefile, hipotesis_<penyakit>.csv
├── outputs/<penyakit>/           ← stepXX_*.rds, tables/*.csv, cache/
└── _book/<penyakit>/index.html   ← hasil buku
```

## Cara menjalankan

1. Salin data ke `data/` dan **cek `R/00_config.R`**: `cfg$paths`, `cfg$cols`,
   `cfg$disease`, `cfg$covariates`, `cfg$lag_vars`, `cfg$boundary_key`.
2. Bangun buku dari folder proyek:
   ```bash
   quarto render                    # malaria → _book/malaria/index.html
   quarto render --profile dengue   # dengue  → _book/dengue/index.html
   # atau keduanya:
   Rscript run_all.R
   ```
   Bab dirender berurutan sesuai `project: render` di `_quarto.yml`.
3. Satu bab saja (setelah bab sebelumnya pernah dijalankan):
   ```bash
   quarto render 06_kovariat_univariat.qmd -P disease:dengue
   ```
   Parameter `-P disease:` mengalahkan profil; tanpa parameter, bab memakai
   profil aktif (default malaria). Logikanya ada di `get_disease()`.
4. **Hipotesis a priori (Langkah 1b):** salin
   `outputs/<penyakit>/tables/step01b_hypothesis_template.csv` ke
   `data/hipotesis_<penyakit>.csv`, isi `expected_direction` (+ / − / 0),
   `expected_lag`, `rationale`, `reference`, lalu render ulang. Sebaiknya diisi
   dari literatur **sebelum** membaca hasil Langkah 1b.
5. Ubah pilihan otomatis kapan saja lewat `cfg$override` lalu render ulang —
   model yang sudah pernah di-fit diambil dari cache.

> Jangan aktifkan `freeze` di `_quarto.yml`: freeze tidak membedakan profil,
> sehingga buku dengue akan memakai hasil yang dibekukan dari malaria.

## Alur ketergantungan

```
L1 ── L1b ─┬─ L2 ─┬─ L3 ─┐
           │      ├─ L4 ─┴─ L5 ──────────────┐
           │      ├─ L6 ─┐                   ├─ L9 ── L10
           │      └─ L7 ─┴─ L8 ──────────────┘
           └········ hipotesis → L6, L7, L10
```

| Langkah | Dibaca | Disimpan (utama) |
|---|---|---|
| 1 | CSV, shapefile | `step01_data.rds`: frame master, kandidat, graf |
| 1b | L1 (+ `data/hipotesis_<penyakit>.csv` bila ada) | `step01b_hypotheses.rds`: asosiasi, profil lag, DiD deskriptif, tabel hipotesis |
| 2 | L1 | `best_family` |
| 3 | L1, L2 | `best_random` temporal |
| 4 | L1, L2 | `best_random` spasial |
| 5 | L1–L4 | `final_random` |
| 6 | L1, L2 (+ L1b untuk perbandingan arah) | `selected` kovariat non-lag |
| 7 | L1, L2 | `lag_terms`, `term_of` |
| 8 | L1, L2, L6, L7 | `selected_terms` |
| 9 | L1, L2, L5, L7, L8 | model final + `step09_final_inla_fit.rds` |
| 10 | L1, L7, L9 | tabel efek IKN, *event study* |

## Langkah 1b — visualisasi kovariat sebagai dasar hipotesis

Deskriptif, tanpa model. Untuk setiap kovariat:

- **Tren tahunan** per kabupaten, kabupaten IKN disorot, periode 2022– diarsir.
- **Sebaran vs log insidensi** dengan LOESS (petunjuk bentuk non-linear).
- **Dekomposisi korelasi**: mentah, antar-kabupaten, dalam-kabupaten, dan anomali
  (tanpa musiman). Ini memperkirakan kovariat mana yang akan terserap efek acak.
- **Profil lag 0–6** dan fase musiman untuk variabel iklim.
- **DiD deskriptif** pra/pasca 2022, IKN vs non-IKN → kandidat mediator.
- **Tabel hipotesis**: arah teramati, lag puncak, DiD, dan (bila diisi) arah
  yang diharapkan dari literatur beserta kesesuaiannya.

## Keputusan desain yang perlu Anda ketahui

1. **Frame master tunggal (Langkah 1).** Semua langkah memakai baris yang sama
   (outcome + semua kovariat kandidat + semua lag lengkap) agar DIC/WAIC dapat
   dibandingkan lintas langkah. Konsekuensi: tanpa data iklim sebelum 2015,
   Jan–Jun 2015 terbuang karena lag 6.
2. **Aturan seleksi otomatis** = model dengan p_WAIC terkecil di antara model
   dalam ΔWAIC ≤ 2 dari minimum. Ambang 2 adalah konvensi, bukan uji statistik.
   Semua tabel tetap disimpan sehingga Anda dapat memilih manual (`cfg$override`).
3. **Penyaringan vs final.** Langkah 2–8 memakai `int.strategy = "eb"` (cepat);
   Langkah 9–10 memakai default INLA. WAIC antar-keduanya tidak dibandingkan.
4. **Prior.** PC prior P(σ > 1) = 0,01 untuk semua presisi; BYM2 φ: P(φ < 0,5) = 2/3.
   Ini pilihan yang lazim, bukan satu-satunya yang benar.
5. **Kovariat distandarisasi** (`z_<var>`) → RR dilaporkan per kenaikan 1 SD.
   Mean/SD disimpan di `step01_data.rds$scaling` untuk *back-transform*.

## Yang belum terverifikasi (mohon cek di lingkungan Anda)

Saya tidak dapat menjalankan R-INLA di lingkungan kerja saya (server INLA tidak
terjangkau). Pipeline diuji ujung-ke-ujung untuk kedua penyakit dengan **data
sintetis dan pengganti INLA tiruan (*mock*)** yang memvalidasi alur data, formula,
cache, tabel, dan seleksi — **bukan** perilaku INLA sesungguhnya. Hal yang perlu
dicek saat pertama kali dijalankan:

- Nama kolom di dataset versi terbaru (validasi otomatis akan menghentikan proses
  atau memberi peringatan).
- Ketersediaan likelihood `gpoisson` dan definisi tipe 0/1/2 *zero-inflated*:
  `INLA::inla.doc("zeroinflated")`, `INLA::inla.models()$likelihood`.
- Model `besagproper2` (saya memperlakukannya sebagai tipe Leroux): `INLA::inla.doc("besagproper2")`.
- Nama hiperparameter `prec.unstruct`/`prec.spatial` untuk `bym` dan `prec`/`phi`
  untuk `bym2`.
- `control.group = list(model = "besag", graph = ...)` untuk interaksi tipe III.
- Elemen objek hasil `inla()` yang diekstrak (`$dic$dic`, `$waic$waic`, `$cpo$cpo`,
  `$cpo$pit`, `$cpo$failure`, `$mode$mode.status`, `$cpu.used`).
- `dlnm::crossbasis()` dengan input matriks lag (hanya bila `cfg$lag_dlnm$run = TRUE`).

---

## Langkah 12 — Rekomendasi: hal yang mungkin terlewat

### Prioritas tinggi (berpengaruh pada validitas kesimpulan)

1. **Kovariat IKN terpaut dengan efek acak.** `is_ikn` hanya bervariasi menurut
   ruang dan `period` hanya menurut waktu, sehingga keduanya terserap efek acak
   spasial/temporal (*spatial confounding*). Interpretasi utama sebaiknya
   bertumpu pada `ikn_post_interact` dan *event study* (sudah ada di Langkah 10).
   Pertimbangkan *restricted spatial regression* bila Anda ingin menafsirkan
   `is_ikn` itu sendiri.
2. **Kovariat lingkungan sebagai mediator.** Deforestasi, urbanisasi, NTL
   kemungkinan berada di jalur IKN → penyakit. Laporkan efek IKN total (tanpa
   kovariat lingkungan) dan langsung (dengan kovariat) — Langkah 10 menyediakan keduanya.
3. **Inferensi pasca-seleksi.** Memilih model dengan WAIC lalu melaporkan CrI dari
   data yang sama membuat ketidakpastian tampak lebih kecil. Opsi: validasi
   silang *leave-one-year-out* atau *rolling origin* (prediksi 12 bulan ke depan),
   dan/atau LGOCV (`INLA::inla.group.cv`, tersedia di versi INLA yang lebih baru —
   cek di versi Anda).
4. **Periode COVID-19 (2020–2021).** Surveilans malaria/dengue kemungkinan
   terganggu (pelaporan, akses layanan). `cfg$covid_indicator <- TRUE` menambah
   dummy 2020–2021 di Langkah 9–10; alternatif lain: sensitivitas tanpa 2020–2021.
5. **Data sebelum 2015 untuk lag.** Ekstrak CHIRPS, suhu, ONI, DMI untuk
   Juli–Desember 2014 agar 6 bulan pertama tidak terbuang.
6. **Populasi dinamis per tahun.** Langkah 1 mengecek apakah populasi konstan;
   supervisor meminta data tahunan dari dinas kesehatan.

### Prioritas sedang

7. **Likelihood dicek ulang setelah efek acak masuk** — sudah ada di Langkah 9,
   karena overdispersi di model intersep-saja sebagian besar adalah heterogenitas
   ruang-waktu yang belum dimodelkan.
8. **Sensitivitas prior.** Ulangi model final dengan PC prior lain (mis. U = 0,5
   dan U = 2) dan prior φ BYM2 yang berbeda; dengan 10 kabupaten, φ sangat
   dipengaruhi prior.
9. **Kendala identifiabilitas interaksi ruang-waktu.** Bila interaksi tipe II–IV
   terpilih di Langkah 5, implementasikan kendala Goicoa dkk. (2018) sebelum
   menafsirkan efek utama.
10. **Efek non-linear.** Langkah 6 menguji `rw2(inla.group(x))`; bila ada kovariat
    dengan ΔWAIC(non-linear − linear) jauh negatif, bawa bentuk non-linear itu ke
    Langkah 8–9 (atau gunakan DLNM untuk variabel ber-lag).
11. **Metrik agregasi kovariat** (mean/median/min/max ke tingkat kabupaten) yang
    diminta supervisor: tambahkan sebagai baris kovariat terpisah di
    `cfg$covariates` dengan `group` yang sama; Langkah 6 dan pemangkasan
    kolinearitas akan memilih salah satunya.
12. **Kualitas data**: verifikasi Paser 2023 (jumlah bulanan ≠ total tahunan);
    lakukan sensitivitas tanpa observasi tersebut.
13. **Evaluasi prediktif per kabupaten**: tabel residual di Langkah 9 hanya
    indikatif; untuk naskah, tambahkan PIT/CRPS per kabupaten atau per tahun.

### Opsional

14. Pemodelan bersama malaria–dengue (model *shared component* atau likelihood
    ganda dengan efek acak bersama) untuk menguji hipotesis transisi secara
    langsung, bukan dari dua model terpisah.
15. Laporan reproduktibilitas: `sessionInfo()`, versi INLA, dan seed (INLA bersifat
    deterministik untuk fit, tetapi `inla.posterior.sample` memerlukan seed).
