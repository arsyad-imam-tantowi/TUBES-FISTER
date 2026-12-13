# Analisis Dinamika Rotasi dan Aktuator Palang Pintu Parkir Otomatis

Repositori tugas jurnal ilmiah Mata Kuliah **Fisika Terapan (VW231902)**, Program Studi **D4 Teknologi Rekayasa Instrumentasi**, Departemen Teknik Instrumentasi, Fakultas Vokasi, Institut Teknologi Sepuluh Nopember (ITS).

## Penulis
- **Arsyad Imam Tantowi** (NRP: `2042261001`, `2042261001@student.its.ac.id`)
- **Kahfi Ardiansyah** (NRP: `2042261075`, `2042261075@student.its.ac.id`)

**Dosen Pengampu:**
- Sefi Novendra Patrialova, S.Si., M.T.
- Ahmad Radhy, S.Si., M.Si.

---

## Struktur Repositori

```text
dinamika-rotasi-palang-parkir/
├── jurnal/
│   ├── Jurnal_Dinamika_Rotasi_Palang_Parkir_ITS.docx   # Naskah jurnal Microsoft Word (.docx)
│   └── Jurnal_Dinamika_Rotasi_Palang_Parkir_ITS.pdf    # Versi PDF hasil ekspor langsung Word
├── matlab/
│   └── simulasi_palang_parkir.m                        # Skrip padanan MATLAB (ode45, rambatan ralat, grafik)
├── python/
│   └── simulasi_palang_parkir.py                       # Skrip simulasi utama Python (SciPy RK45, grafik)
├── figures/
│   ├── fig1_skema.png                                  # Skema geometri palang pintu parkir (monokrom, 300 dpi)
│   ├── fig2_massa_respons.png                          # Pengaruh massa beban penyeimbang
│   ├── fig3_waktu_kritis.png                           # Reduksi torsi puncak vs waktu gerak T
│   └── fig4_torsi_profil.png                           # Kurva torsi satu siklus & perbandingan profil/gearbox
└── README.md
```

---

## Cara Menjalankan Simulasi

### 1. Python
Pastikan Python 3 dengan pustaka `numpy`, `scipy`, dan `matplotlib` sudah terpasang:

```bash
pip install numpy scipy matplotlib
python python/simulasi_palang_parkir.py
```

Script akan membuat hasil perhitungan (properti massa dasar, Tabel II-VI, cek ODE RK45 dan neraca energi, batas waktu kritis $T_{\mathrm{kritis}}$, sensitivitas gesekan Coulomb, serta rambatan ralat pengukuran dasar) dan menyimpan 4 grafik monokrom di folder `figures/`.

### 2. MATLAB
Buka folder `matlab/` di MATLAB (R2016b atau lebih baru), lalu jalankan di Command Window:

```matlab
simulasi_palang_parkir
```

Script akan menjalankan formulasi dan parameter yang sama menggunakan `ode45`, lalu mencetak Tabel II-VI, dan menyimpan grafik monokrom di direktori kerja.

---

## Ringkasan Hasil Utama (Palang 4,00 m, $r_b = 0{,}40\text{ m}$, $T = 3{,}0\text{ s}$, *Quintic*, *Planetary* $\eta = 0{,}85$)

| Metrik | Tanpa Penyeimbang ($\kappa = 0$) | Setimbang Statis ($\kappa = 1$, $m_b = 24{,}50\text{ kg}$) | Perubahan |
| :--- | :---: | :---: | :---: |
| Momen inersia total ($I_{\mathrm{tot}}$) | $29{,}04 \pm 0{,}64\text{ kg}\cdot\text{m}^2$ | $33{,}04 \pm 0{,}65\text{ kg}\cdot\text{m}^2$ | $+13{,}77\%$ |
| Torsi puncak siklus ($\tau_{\mathrm{pk,siklus}}$) | $127{,}76\text{ N}\cdot\text{m}$ | $36{,}14\text{ N}\cdot\text{m}$ | $-71{,}71\%$ |
| Torsi RMS siklus ($\tau_{\mathrm{RMS}}$) | $80{,}65\text{ N}\cdot\text{m}$ | $24{,}05\text{ N}\cdot\text{m}$ | $-70{,}18\%$ |
| Daya puncak motor ($P_{m,\mathrm{pk}}$) | $110{,}42\text{ W}$ | $26{,}98\text{ W}$ | $-75{,}57\%$ |
| Energi motor per siklus ($E_{m,\mathrm{siklus}}$) | $128{,}39 \pm 5{,}39\text{ J}$ | $44{,}27 \pm 2{,}92\text{ J}$ | $-65{,}52\%$ |
| Arus puncak motor ($I_{a,\mathrm{pk}}$) | $37{,}06\text{ A}$ | $10{,}64\text{ A}$ | $-71{,}29\%$ |
| Beban radial bantalan ($F_{\mathrm{bantalan}}$) | $68{,}7\text{ N}$ | $309{,}0\text{ N}$ | $+350{,}0\%$ |
| Batas waktu kritis ($T_{\mathrm{kritis}}$) | - | $0{,}616\text{ s}$ | - |
