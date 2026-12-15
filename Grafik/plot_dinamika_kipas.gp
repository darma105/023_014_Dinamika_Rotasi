# Skrip Gnuplot Otomatis - Simulasi Dinamika Rotasi Bilah Kipas (Motor DC Ideal)
set encoding utf8
set grid lc rgb '#d0d0d0' lt 1 lw 0.8
set border lw 1.2

# --- Grafik 1: Respons Transien Kecepatan Sudut omega(t) ---
set terminal pdfcairo enhanced font 'Arial,10' size 6.2,3.9
set output 'grafik_1_transien_omega.pdf'
set title 'Respons Transien Kecepatan Sudut Bilah Kipas (V = 12.0 V, Motor DC Ideal)'
set xlabel 'Waktu t (s)'
set ylabel 'Kecepatan Sudut {/Symbol w} (rad/s)'
set key bottom right box opaque
plot 'simulasi_transien.dat' u 1:2 w l lw 2.2 lc rgb '#1f77b4' t 'L_b = 6,0 cm', \
     '' u 1:3 w l lw 2.2 lc rgb '#ff7f0e' t 'L_b = 8,0 cm', \
     '' u 1:4 w l lw 2.2 lc rgb '#2ca02c' t 'L_b = 10,0 cm', \
     '' u 1:5 w l lw 2.2 lc rgb '#d62728' t 'L_b = 12,0 cm'
unset output

# --- Grafik 2: Respons Transien Arus Motor Ia(t) dan Torsi Motor tau(t) ---
set terminal pdfcairo enhanced font 'Arial,10' size 6.4,5.6
set output 'grafik_2_arus_torsi_motor.pdf'
set multiplot layout 2,1 title 'Respons Transien Arus dan Torsi Motor DC Ideal (V = 12.0 V)'
set key top right box opaque
set title '(a) Arus Jangkar Motor I_a(t)'
set xlabel ''
set ylabel 'Arus Motor I_a (A)'
plot 'simulasi_transien.dat' u 1:6 w l lw 2.0 lc rgb '#1f77b4' t 'L_b = 6,0 cm', \
     '' u 1:7 w l lw 2.0 lc rgb '#ff7f0e' t 'L_b = 8,0 cm', \
     '' u 1:8 w l lw 2.0 lc rgb '#2ca02c' t 'L_b = 10,0 cm', \
     '' u 1:9 w l lw 2.0 lc rgb '#d62728' t 'L_b = 12,0 cm'
set title '(b) Torsi Motor {/Symbol t}_{motor}(t)'
set xlabel 'Waktu t (s)'
set ylabel 'Torsi Motor {/Symbol t}_{motor} (mN.m)'
plot 'simulasi_transien.dat' u 1:10 w l lw 2.0 lc rgb '#1f77b4' t 'L_b = 6,0 cm', \
     '' u 1:11 w l lw 2.0 lc rgb '#ff7f0e' t 'L_b = 8,0 cm', \
     '' u 1:12 w l lw 2.0 lc rgb '#2ca02c' t 'L_b = 10,0 cm', \
     '' u 1:13 w l lw 2.0 lc rgb '#d62728' t 'L_b = 12,0 cm'
unset multiplot
unset output

# --- Grafik 3: Evolusi Energi Kinetik Rotasi K_rot(t) ---
set terminal pdfcairo enhanced font 'Arial,10' size 6.2,3.9
set output 'grafik_3_energi_rotasi.pdf'
set title 'Evolusi Energi Kinetik Rotasi K_{rot}(t) = 0,5 I_{total} {/Symbol w}^2(t)'
set xlabel 'Waktu t (s)'
set ylabel 'Energi Kinetik Rotasi K_{rot} (J)'
set key bottom right box opaque
plot 'simulasi_transien.dat' u 1:14 w l lw 2.2 lc rgb '#1f77b4' t 'L_b = 6,0 cm', \
     '' u 1:15 w l lw 2.2 lc rgb '#ff7f0e' t 'L_b = 8,0 cm', \
     '' u 1:16 w l lw 2.2 lc rgb '#2ca02c' t 'L_b = 10,0 cm', \
     '' u 1:17 w l lw 2.2 lc rgb '#d62728' t 'L_b = 12,0 cm'
unset output

# --- Grafik 4: Eksperimen Terkontrol Variasi Tegangan Suplai Motor V ---
set terminal pdfcairo enhanced font 'Arial,10' size 6.4,5.6
set output 'grafik_4_variasi_tegangan.pdf'
set multiplot layout 2,1 title 'Eksperimen Terkontrol: Pengaruh Tegangan Suplai Motor V dan Panjang Bilah L_b'
set key top right box opaque
set title '(a) Kecepatan Sudut Tunak {/Symbol w}_{ss} terhadap L_b'
set xlabel ''
set ylabel 'Kecepatan Tunak {/Symbol w}_{ss} (rad/s)'
plot 'variasi_tegangan.dat' u 1:2 w l lw 2.0 lc rgb '#1f77b4' t 'V = 6 V', \
     '' u 1:3 w l lw 2.0 lc rgb '#ff7f0e' t 'V = 9 V', \
     '' u 1:4 w l lw 2.0 lc rgb '#2ca02c' t 'V = 12 V', \
     '' u 1:5 w l lw 2.0 lc rgb '#d62728' t 'V = 15 V'
set key bottom right box opaque
set title '(b) Arus Jangkar Tunak I_{a,ss} terhadap L_b'
set xlabel 'Panjang Bilah L_b (cm)'
set ylabel 'Arus Tunak I_{a,ss} (A)'
plot 'variasi_tegangan.dat' u 1:6 w l lw 2.0 lc rgb '#1f77b4' t 'V = 6 V', \
     '' u 1:7 w l lw 2.0 lc rgb '#ff7f0e' t 'V = 9 V', \
     '' u 1:8 w l lw 2.0 lc rgb '#2ca02c' t 'V = 12 V', \
     '' u 1:9 w l lw 2.0 lc rgb '#d62728' t 'V = 15 V'
unset multiplot
unset output

# --- Grafik 5: Studi Konvergensi Langkah Waktu RK4 (Skala Log-Log) ---
set terminal pdfcairo enhanced font 'Arial,10' size 6.2,3.9
set output 'grafik_5_konvergensi_rk4.pdf'
set title 'Konvergensi Galat Maksimum Integrator RK4 (Orde Empiris p = 4.004)'
set xlabel 'Langkah Waktu {/Symbol D}t (s)'
set ylabel 'Galat Maksimum E_{/Symbol \245} (rad/s)'
set logscale xy
set format x '10^{%T}'
set format y '10^{%T}'
set key bottom right box opaque
ref_c = 8.786024e+00
plot 'konvergensi_rk4.dat' u 2:3 w lp pt 7 ps 1.2 lw 2.2 lc rgb '#1f77b4' t 'Galat RK4 Empiris', \
     ref_c * (x**4) w l dt 2 lw 1.8 lc rgb '#d62728' t 'Kemiringan Teoretis O({/Symbol D}t^4)'
unset logscale xy
unset output
