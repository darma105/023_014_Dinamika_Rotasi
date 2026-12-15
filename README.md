# Simulasi Dinamika Rotasi Bilah Kipas Berbasis Python

## Identitas Kelompok
| Keterangan | Detail |
| :--- | :--- |
| **Judul Paper** | Simulasi Dinamika Rotasi Bilah Kipas Berbasis Python |
| **Anggota 1** | Adit Darma Rezky Yulianto (NRP `2042261023`) |
| **Anggota 2** | Ridho Achmad Rasyid Lutvianto (NRP `2042261014`) |
| **Kelas** | Kelas C |
| **Mata Kuliah** | Fisika Terapan |
| **Departemen / Jurusan** | Departemen Teknik Instrumentasi |
| **Fakultas** | Fakultas Vokasi — Institut Teknologi Sepuluh Nopember (ITS) |

---

## Ringkasan Singkat
Repository ini berisi kode simulasi Python, data keluaran, grafik vektor Gnuplot, dan naskah paper IEEE untuk memodelkan dinamika rotasi bilah kipas komposit (hub + 3 bilah) yang digerakkan **motor DC ideal terkopel (`Kt = Ke`)** tanpa derau listrik, tanpa getaran rotor, dan tanpa gesekan bantalan.

---

## Struktur Berkas
```text
.
├── dinamika_rotasi.py                   # Program simulasi Python (GUI 4 tab + CLI)
├── FISTER_Paper_Dinamika_rotasi .pdf    # Laporan / Paper IEEE (PDF)
├── README.md                            # Dokumentasi proyek
├── Grafik/                              # Data .dat, ringkasan .txt, skrip .gp, & 5 grafik PDF Gnuplot
└── paper/                               # Sumber LaTeX (main.tex) & 5 grafik PDF
```

---

## Cara Menjalankan Program

**Prasyarat:** Python 3.10+ (`numpy`, `matplotlib`, `tkinter`) dan Gnuplot 6.0+ (opsional untuk render ulang PDF).

1. **Membuka antarmuka GUI (4 tab grafik & pengaturan tegangan, arus, torsi, kecepatan motor):**
   ```powershell
   python dinamika_rotasi.py
   ```
2. **Menjalankan mode CLI dan mengekspor ulang seluruh data `.dat` serta 5 grafik PDF Gnuplot:**
   ```powershell
   python dinamika_rotasi.py --export-dir Grafik --copy-pdfs-to paper
   ```
