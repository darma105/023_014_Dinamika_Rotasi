# Simulasi Dinamika Rotasi Bilah Kipas Berbasis Python (Model Motor DC Ideal)

Proyek ini memodelkan dan mensimulasikan dinamika rotasi bilah kipas komposit (hub + 3 bilah) yang digerakkan **motor DC ideal terkopel (`Kt = Ke`)** pada kondisi **ideal murni** — tanpa derau listrik, tanpa getaran *unbalance*, dan tanpa gesekan bantalan (`τ_gesek = 0`).

## 1. Pertanyaan Penelitian Terukur (RQ1–RQ4)
1. **RQ1 (Pengaruh Panjang Bilah):** Bagaimana variasi panjang bilah `L_b ∈ {6,0; 8,0; 10,0; 12,0} cm` pada `V = 12,0 V` memengaruhi momen inersia total (`I_total`), kecepatan sudut tunak (`ω_ss`), arus tunak (`I_a,ss`), torsi tunak (`τ_ss`), waktu tunak (`t_95%`), energi kinetik rotasi (`K_rot,ss`), dan efisiensi (`η`)?
2. **RQ2 (Eksperimen Parameter Kedua Terkontrol):** Bagaimana variasi tegangan suplai motor `V ∈ {6,0; 9,0; 12,0; 15,0} V` pada `L_b = 10,0 cm` (`I_total` tetap) mengubah `ω_ss`, `I_a,ss`, `t_95%`, dan daya?
3. **RQ3 (Verifikasi Numerik):** Seberapa konsisten integrator RK4 5-keadaan terhadap solusi analitik eksak Riccati, hitung manual, integrasi Simpson 1/3, neraca energi elektromekanik, dan orde konvergensi `O(Δt^4)`?
4. **RQ4 (Kaitan Instrumentasi):** Rantai sensor fisik apa yang sesuai untuk mengukur `ω`, `I_a`, dan `V` saat validasi laboratorium?

## 2. Struktur Berkas
```text
D:\TUGAS\FISTER\
├── dinamika_rotasi.py              # Simulator ideal (mesin fisika, GUI 4 tab, CLI, Gnuplot)
├── README.md                       # Panduan reproduksi & demo cepat
├── grafik\
│   ├── simulasi_transien.dat
│   ├── perbandingan_bilah.dat
│   ├── variasi_tegangan.dat
│   ├── konvergensi_rk4.dat
│   ├── ringkasan_data_simulasi.txt
│   ├── plot_dinamika_kipas.gp
│   └── grafik_1..5_*.pdf           # 5 grafik vektor PDF hasil render Gnuplot 6.0
└── paper\
    ├── main.tex                    # Naskah IEEE 1 kolom (sinkron Overleaf)
    └── grafik_1..5_*.pdf           # Salinan 5 grafik PDF untuk kompilasi LaTeX
```

## 3. Prasyarat & Cara Menjalankan (Reproduksi 1 Perintah)
- **Python 3.10+** dengan `numpy`, `matplotlib`, dan `tkinter`.
- **Gnuplot 6.0+** (`pdfcairo`) untuk merender otomatis 5 grafik vektor PDF.

### A. Mode CLI (Menghasilkan ulang seluruh data `.dat`, ringkasan `.txt`, & 5 PDF Gnuplot)
```powershell
python dinamika_rotasi.py --export-dir grafik --copy-pdfs-to paper
```
*(Opsi kustomisasi CLI: `--voltage 12.0 --rpm-nl 3000 --i-stall 1.2 --pitch 30`)*

### B. Mode GUI Interaktif (4 Tab Grafik)
```powershell
python dinamika_rotasi.py
```
Di panel kiri GUI, Anda dapat langsung menyetel **Tegangan Suplai `V`**, **Kecepatan Tanpa Beban (RPM)**, **Arus *Stall* `I_stall`**, dan **Torsi *Stall* `τ_stall`** (tersinkron otomatis agar `Kt = Ke` selalu terpenuhi), lalu menekan **Simulasikan**.

## 4. Panduan Demo Cepat Ubah Parameter (Tanya Jawab Dosen)
| Perubahan di GUI | Efek Fisis yang Langsung Terlihat |
| :--- | :--- |
| Naikkan **Tegangan `V`** (`12 -> 15 V`) | `I_stall` dan `τ_stall` naik, `ω_ss` naik (`149,17 -> 172,37 rad/s`), dan waktu tunak `t_95%` lebih cepat (`1,351 -> 1,228 s`). |
| Ubah **Arus *Stall* `I_stall`** atau **Torsi *Stall* `τ_stall`** | Keduanya tersinkron otomatis (`Kt = Ke`), mengubah `Ra` dan daya akselerasi motor. |
| Naikkan **Sudut *Pitch*** (`30° -> 45°`) | `c_d` membesar sehingga `ω_ss` turun, arus tunak `I_a,ss` naik, dan efisiensi turun. |

## 5. Kontribusi Individu Anggota Kelompok
| Anggota | NRP | Kontribusi Utama |
| :--- | :---: | :--- |
| **Adit Darma Rezky Yulianto** | `2042261023` | Model fisika terkopel (Steiner, batas integral drag `[r_hub, R_tip]`, motor DC ideal `Kt = Ke`), kode & GUI Tkinter `dinamika_rotasi.py`, diagram TikZ, naskah LaTeX `main.tex`, dan `README.md`. |
| **Ridho Achmad Rasyid Lutvianto** | `2042261014` | Desain eksperimen 2-parameter (`L_b` & `V`), verifikasi hitung manual & 5 uji konsistensi internal + konvergensi RK4 (`O(Δt^4)`), skrip Gnuplot `plot_dinamika_kipas.gp`, serta analisis rantai sensor fisik. |

## 6. Referensi Modul (Nomor Halaman Tercetak)
Mengacu pada **nomor halaman tercetak** *Ahmad Radhy, Modul Fisika Terapan — Part 1: Dinamika Rotasi, Edisi 1.0, Departemen Teknik Instrumentasi, Fakultas Vokasi ITS, Surabaya, 2026* (`hlm. i–xvii, 1–80`):
- **Konvensi satuan (radian; torsi N·m bukan joule):** hlm. xvii; §1.1.3 hlm. 3; §1.3.2 hlm. 9.
- **Benda tegar, torsi, momen inersia, Tabel 1.2 (`β`), Teorema Steiner, jari-jari girasi `k`, & `τ_net = I·α`:** §1.1 hlm. 1–2; §1.3 hlm. 9–10; §1.5 hlm. 16–21.
- **Energi kinetik rotasi & daya poros:** §1.6 hlm. 22–23.
- **Komputasi Python (Simpson 1/3 Kode K-2 hlm. 34) & Rubrik Mutu:** §1.9 hlm. 32–40; Lampiran D.4 hlm. 80.
- **Rantai Pengukuran Instrumentasi (Gambar 1.8, Gerbang Optik) & Studi Kasus:** §1.10 hlm. 41–49; §1.11 hlm. 49–51.
