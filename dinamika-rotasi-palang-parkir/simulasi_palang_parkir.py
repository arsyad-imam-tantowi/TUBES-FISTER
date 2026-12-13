"""Simulasi Dinamika Rotasi dan Aktuator Palang Pintu Parkir Otomatis.

Penulis 1 : Arsyad Imam Tantowi (NRP: 2042261001) - 2042261001@student.its.ac.id
Penulis 2 : Kahfi Ardiansyah (NRP: 2042261075)    - 2042261075@student.its.ac.id
Prodi     : D4 Teknologi Rekayasa Instrumentasi, Fakultas Vokasi, ITS
Matkul    : Fisika Terapan (VW231902)
Dosen     : Sefi Novendra Patrialova, S.Si., M.T. & Ahmad Radhy, S.Si., M.Si.

Deskripsi:
Skrip ini menghitung pusat massa, momen inersia, torsi dinamis, daya motor,
energi per siklus, gaya radial bantalan, batas waktu kritis T_kritis, serta
rambatan ralat pengukuran dasar pada palang pintu parkir otomatis 4 m.
Skrip juga mengecek hasil gerak dengan solver ODE RK45 (SciPy) dan menyimpan
4 grafik monokrom (hitam, abu, putih) beresolusi 300 dpi.

Kebutuhan pustaka : numpy, scipy, matplotlib
Cara menjalankan  : python simulasi_palang_parkir.py
"""

import os
import json
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.patches import Arc

# Kompatibilitas integrasi trapesium untuk NumPy versi lama dan baru
TRAPZ = np.trapezoid if hasattr(np, "trapezoid") else getattr(np, "trapz")

# ==============================================================================
# 1. PARAMETER NOMINAL SISTEM (TABEL I)
# ==============================================================================
PARAMS_NOMINAL = {
    "L": 4.00,          # panjang lengan palang utama (m)
    "m_p": 4.80,        # massa batang aluminium 6063-T6 + karet & LED (kg)
    "m_u": 0.20,        # massa tutup ujung dan reflektor (kg)
    "L_e": 0.60,        # panjang lengan ekor (m)
    "m_e": 2.00,        # massa lengan ekor dan hub penjepit (kg)
    "R_b": 0.080,       # jari-jari silinder baja penyeimbang (m)
    "m_b": 24.50,       # massa beban penyeimbang saat setimbang statis (kg)
    "r_b": 0.400,       # jarak pusat beban penyeimbang dari poros (m)
    "T": 3.00,          # waktu gerak satu fase buka atau tutup (s)
    "tau_f0": 2.50,     # torsi gesek Coulomb bantalan dan perapat (N.m)
    "b_visc": 0.80,     # koefisien redaman viskos poros (N.m.s/rad)
    "eta": 0.85,        # efisiensi mekanis planetary gearbox 2-tingkat (-)
    "i_gear": 60.0,     # rasio reduksi gearbox (-)
    "J_m": 2.5e-4,      # momen inersia rotor motor BLDC (kg.m^2)
    "K_t": 0.068,       # konstanta torsi motor BLDC (N.m/A)
    "tau_m_maks": 1.20, # torsi batas intermiten acuan motor BLDC 24 VDC (N.m)
    "g": 9.81,          # percepatan gravitasi (m/s^2)
    "theta_f": np.pi / 2.0,  # sudut bukaan penuh 90 derajat (rad)
}

# Toleransi pengukuran / perakitan (+/- delta x_i) untuk rambatan ralat dasar
RALAT_PARAM = {
    "L": 0.010,
    "m_p": 0.100,
    "m_u": 0.020,
    "L_e": 0.005,
    "m_e": 0.050,
    "R_b": 0.002,
    "m_b": 0.250,
    "r_b": 0.005,
    "T": 0.050,
    "tau_f0": 0.500,
    "b_visc": 0.160,
    "eta": 0.030,
}


def fmt_id(val, ndigits=2):
    """Memformat angka desimal memakai koma."""
    return f"{val:.{ndigits}f}".replace(".", ",")


# ==============================================================================
# 2. GEOMETRI MASSA, KINEMATIKA, DAN DINAMIKA ROTASI
# ==============================================================================
def hitung_properti_massa(p):
    """Menghitung momen massa pertama, pusat massa, inersia total, dan beban bantalan."""
    M1_0 = p["m_p"] * (p["L"] / 2.0) + p["m_u"] * p["L"] - p["m_e"] * (p["L_e"] / 2.0)
    M1_net = M1_0 - p["m_b"] * p["r_b"]
    kappa = (p["m_b"] * p["r_b"]) / M1_0
    M_tot = p["m_p"] + p["m_u"] + p["m_e"] + p["m_b"]
    x_cm = M1_net / M_tot

    I_0 = (
        (1.0 / 3.0) * p["m_p"] * p["L"] ** 2
        + p["m_u"] * p["L"] ** 2
        + (1.0 / 3.0) * p["m_e"] * p["L_e"] ** 2
    )
    I_b = p["m_b"] * (0.5 * p["R_b"] ** 2 + p["r_b"] ** 2)
    I_tot = I_0 + I_b
    F_bantalan = M_tot * p["g"]

    return {
        "M1_0": M1_0,
        "M1_net": M1_net,
        "kappa": kappa,
        "M_tot": M_tot,
        "x_cm": x_cm,
        "I_0": I_0,
        "I_b": I_b,
        "I_tot": I_tot,
        "F_bantalan": F_bantalan,
    }


def profil_kinematika(t, T, theta_f, profil="quintic", menutup=False):
    """Membangkitkan sudut theta(t), kecepatan omega(t), dan percepatan alpha(t)."""
    s = t / T
    if profil == "quintic":
        q = 10.0 * s**3 - 15.0 * s**4 + 6.0 * s**5
        dq = (30.0 * s**2 - 60.0 * s**3 + 30.0 * s**4) / T
        ddq = (60.0 * s - 180.0 * s**2 + 120.0 * s**3) / (T**2)
        if menutup:
            return theta_f * (1.0 - q), -theta_f * dq, -theta_f * ddq
        return theta_f * q, theta_f * dq, theta_f * ddq

    if profil == "trapesium":
        ta = 0.25 * T
        v_puncak = theta_f / (T - ta)
        a_konst = v_puncak / ta
        q = np.zeros_like(t)
        dq = np.zeros_like(t)
        ddq = np.zeros_like(t)

        m1 = t <= ta
        m2 = (t > ta) & (t < T - ta)
        m3 = t >= T - ta

        q[m1] = 0.5 * a_konst * t[m1] ** 2
        dq[m1] = a_konst * t[m1]
        ddq[m1] = a_konst

        q[m2] = 0.5 * a_konst * ta**2 + v_puncak * (t[m2] - ta)
        dq[m2] = v_puncak
        ddq[m2] = 0.0

        dt3 = T - t[m3]
        q[m3] = theta_f - 0.5 * a_konst * dt3**2
        dq[m3] = a_konst * dt3
        ddq[m3] = -a_konst

        if menutup:
            return theta_f - q, -dq, -ddq
        return q, dq, ddq

    if profil == "segitiga":
        ta = 0.50 * T
        a_konst = theta_f / (ta**2)
        q = np.zeros_like(t)
        dq = np.zeros_like(t)
        ddq = np.zeros_like(t)

        m1 = t <= ta
        m2 = t > ta

        q[m1] = 0.5 * a_konst * t[m1] ** 2
        dq[m1] = a_konst * t[m1]
        ddq[m1] = a_konst

        dt2 = T - t[m2]
        q[m2] = theta_f - 0.5 * a_konst * dt2**2
        dq[m2] = a_konst * dt2
        ddq[m2] = -a_konst

        if menutup:
            return theta_f - q, -dq, -ddq
        return q, dq, ddq

    raise ValueError(f"Profil tidak dikenal: {profil}")


def simulasi_siklus(p, profil="quintic", N=4001):
    """Menjalankan simulasi dinamika balik satu siklus penuh (buka dan tutup)."""
    prop = hitung_properti_massa(p)
    T = p["T"]
    t = np.linspace(0.0, T, N)

    hasil_fase = {}
    for nama_fase, is_tutup in [("buka", False), ("tutup", True)]:
        th, om, al = profil_kinematika(t, T, p["theta_f"], profil=profil, menutup=is_tutup)
        tau_f = p["tau_f0"] * np.sign(om) + p["b_visc"] * om
        tau_akt = prop["I_tot"] * al + prop["M1_net"] * p["g"] * np.cos(th) + tau_f
        P_poros = tau_akt * om

        i_g = p["i_gear"]
        eta = p["eta"]
        tau_m = p["J_m"] * i_g * al + np.where(
            P_poros >= 0.0,
            tau_akt / (i_g * eta),
            eta * tau_akt / i_g,
        )
        om_m = i_g * om
        P_m = tau_m * om_m

        W_poros = TRAPZ(P_poros, t)
        W_gesek = TRAPZ(tau_f * om, t)
        dU_g = prop["M1_net"] * p["g"] * (np.sin(th[-1]) - np.sin(th[0]))
        dK_rot = 0.5 * prop["I_tot"] * (om[-1] ** 2 - om[0] ** 2)
        residu_E = abs(W_poros - (dK_rot + dU_g + W_gesek))

        hasil_fase[nama_fase] = {
            "t": t,
            "theta": th,
            "omega": om,
            "alpha": al,
            "tau_akt": tau_akt,
            "tau_pk": float(np.max(np.abs(tau_akt))),
            "tau_rms": float(np.sqrt(TRAPZ(tau_akt**2, t) / T)),
            "tau_m_pk": float(np.max(np.abs(tau_m))),
            "I_a_pk": float(np.max(np.abs(tau_m)) / p["K_t"]),
            "P_m_pk": float(np.max(np.maximum(P_m, 0.0))),
            "E_m_pos": float(TRAPZ(np.maximum(P_m, 0.0), t)),
            "E_poros_pos": float(TRAPZ(np.maximum(P_poros, 0.0), t)),
            "W_gesek": float(W_gesek),
            "residu_E": float(residu_E),
        }

    buka = hasil_fase["buka"]
    tutup = hasil_fase["tutup"]
    tau_rms_siklus = np.sqrt(0.5 * (buka["tau_rms"] ** 2 + tutup["tau_rms"] ** 2))
    tau_m_pk_siklus = max(buka["tau_m_pk"], tutup["tau_m_pk"])

    return {
        "prop": prop,
        "buka": buka,
        "tutup": tutup,
        "tau_pk_buka": buka["tau_pk"],
        "tau_pk_tutup": tutup["tau_pk"],
        "tau_pk_siklus": max(buka["tau_pk"], tutup["tau_pk"]),
        "tau_rms_siklus": float(tau_rms_siklus),
        "tau_m_pk": tau_m_pk_siklus,
        "I_a_pk": tau_m_pk_siklus / p["K_t"],
        "SF_motor": p["tau_m_maks"] / tau_m_pk_siklus,
        "P_m_pk_buka": buka["P_m_pk"],
        "P_m_pk_siklus": max(buka["P_m_pk"], tutup["P_m_pk"]),
        "E_m_siklus": buka["E_m_pos"] + tutup["E_m_pos"],
        "W_gesek_siklus": buka["W_gesek"] + tutup["W_gesek"],
        "E_poros_pos_siklus": buka["E_poros_pos"] + tutup["E_poros_pos"],
        "residu_E_max": max(buka["residu_E"], tutup["residu_E"]),
    }


# ==============================================================================
# 3. CEK PERSAMAAN GERAK DENGAN SOLVER ODE RK45
# ==============================================================================
def verifikasi_ode_rk45(p):
    """Mengecek kesesuaian gerak maju RK45 terhadap lintasan acuan quintic."""
    prop = hitung_properti_massa(p)
    T = p["T"]
    th_f = p["theta_f"]
    I_tot = prop["I_tot"]
    M1_net = prop["M1_net"]

    def tau_analitik(t_scalar):
        s = t_scalar / T
        th = th_f * (10.0 * s**3 - 15.0 * s**4 + 6.0 * s**5)
        om = th_f * (30.0 * s**2 - 60.0 * s**3 + 30.0 * s**4) / T
        al = th_f * (60.0 * s - 180.0 * s**2 + 120.0 * s**3) / (T**2)
        sgn = 1.0 if (0.0 < t_scalar < T) else 0.0
        return I_tot * al + M1_net * p["g"] * np.cos(th) + p["tau_f0"] * sgn + p["b_visc"] * om

    def rhs(t_scalar, y):
        th, om = y
        tau_in = tau_analitik(t_scalar)
        sgn = 1.0 if (om > 0.0 or (0.0 < t_scalar < T)) else 0.0
        al = (tau_in - M1_net * p["g"] * np.cos(th) - p["tau_f0"] * sgn - p["b_visc"] * om) / I_tot
        return [om, al]

    t_eval = np.linspace(0.0, T, 4001)
    sol = solve_ivp(rhs, (0.0, T), [0.0, 0.0], method="RK45", t_eval=t_eval, rtol=1e-9, atol=1e-11)
    th_ref, om_ref, _ = profil_kinematika(t_eval, T, th_f, profil="quintic", menutup=False)

    return float(np.max(np.abs(sol.y[0] - th_ref))), float(np.max(np.abs(sol.y[1] - om_ref)))


# ==============================================================================
# 4. PENCARIAN BATAS WAKTU KRITIS (T_KRITIS)
# ==============================================================================
def cari_T_kritis(r_b_val, n_iter=35):
    """Mencari T_kritis saat torsi puncak (kappa=1) sama dengan (kappa=0)."""
    p_base = dict(PARAMS_NOMINAL, r_b=r_b_val)
    M1_0 = hitung_properti_massa(p_base)["M1_0"]
    m_b_opt = M1_0 / r_b_val

    lo, hi = 0.20, 2.00
    for _ in range(n_iter):
        mid = 0.5 * (lo + hi)
        r0 = simulasi_siklus(dict(p_base, m_b=0.0, T=mid), N=2001)["tau_pk_siklus"]
        r1 = simulasi_siklus(dict(p_base, m_b=m_b_opt, T=mid), N=2001)["tau_pk_siklus"]
        if (r1 - r0) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# ==============================================================================
# 5. ANALISIS RAMBATAN RALAT & SENSITIVITAS PENGUKURAN DASAR (TAYLOR, 1997)
# ==============================================================================
def hitung_rambatan_ralat(p_nominal, keys_aktif):
    """Menghitung rambatan ralat parsial kuadratik untuk toleransi +/- delta x_i.

    Sesuai kaidah rambatan ralat fisika eksperimen dasar (Taylor, 1997):
        delta_y = sqrt( sum_i (dy_i)^2 ),  dengan dy_i = (df/dx_i) * delta_x_i
    Kontribusi kuadrat ralat tiap parameter:
        p_i = (dy_i / delta_y)^2 * 100%
    """
    def eval_metrik(p_cur):
        res = simulasi_siklus(p_cur, profil="quintic", N=2001)
        return {
            "I_tot": res["prop"]["I_tot"],
            "tau_pk_buka": res["tau_pk_buka"],
            "P_m_pk_buka": res["P_m_pk_buka"],
            "E_m_siklus": res["E_m_siklus"],
        }

    nom = eval_metrik(p_nominal)
    ralat_tot = {}
    kontrib_pct = {}
    sens_per_unit = {}

    for m_name in nom:
        sum_sq = 0.0
        sq_map = {}
        sens_per_unit[m_name] = {}
        for k in keys_aktif:
            dx = RALAT_PARAM[k]
            p_plus = dict(p_nominal)
            p_minus = dict(p_nominal)
            p_plus[k] += dx
            p_minus[k] -= dx
            f_plus = eval_metrik(p_plus)[m_name]
            f_minus = eval_metrik(p_minus)[m_name]
            dy_k = 0.5 * (f_plus - f_minus)
            sens_per_unit[m_name][k] = dy_k / dx
            sq_map[k] = dy_k ** 2
            sum_sq += dy_k ** 2

        ralat_tot[m_name] = float(np.sqrt(sum_sq))
        kontrib_pct[m_name] = {
            k: float(v / sum_sq * 100.0 if sum_sq > 0 else 0.0) for k, v in sq_map.items()
        }

    return nom, ralat_tot, kontrib_pct, sens_per_unit


# ==============================================================================
# 6. PEMBUATAN 4 GRAFIK MONOKROM (HITAM, ABU, PUTIH; MINIM TEKS)
# ==============================================================================
def buat_semua_grafik(data_profil_daya, tk_040, out_dir="."):
    """Menyimpan 4 gambar monokrom (hitam, abu, putih) 300 dpi bergaya laporan teknis."""
    os.makedirs(out_dir, exist_ok=True)

    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Times New Roman", "DejaVu Serif", "Times"],
        "mathtext.fontset": "stix",
        "axes.edgecolor": "#000000",
        "axes.linewidth": 0.8,
        "xtick.color": "#000000",
        "ytick.color": "#000000",
        "text.color": "#000000",
        "axes.labelcolor": "#000000",
        "axes.labelsize": 8.2,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "legend.fontsize": 7.2,
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "savefig.facecolor": "#FFFFFF",
    })

    # --- GAMBAR 1: SKEMA GEOMETRI PALANG PINTU PARKIR ---
    fig, ax = plt.subplots(figsize=(3.35, 2.15))
    ax.set_xlim(-1.55, 4.75)
    ax.set_ylim(-1.35, 2.45)
    ax.set_aspect("equal")
    ax.axis("off")

    ax.plot([-1.45, 4.55], [-1.05, -1.05], color="#000000", lw=1.0)
    for gx in np.linspace(-1.35, 4.45, 27):
        ax.plot([gx, gx - 0.14], [-1.05, -1.22], color="#666666", lw=0.6)

    ax.add_patch(
        patches.Rectangle((-1.25, -1.05), 1.72, 1.65, facecolor="#F2F2F2", edgecolor="#666666", lw=0.85, zorder=1)
    )

    th_show = np.deg2rad(35)
    ax.plot([0, 3.8 * np.cos(th_show)], [0, 3.8 * np.sin(th_show)], color="#666666", lw=1.0, ls="--", zorder=2)
    ax.add_patch(Arc((0, 0), 2.25, 2.25, angle=0, theta1=0, theta2=35, color="#000000", lw=0.8, zorder=3))
    ax.annotate(
        "",
        xy=(1.125 * np.cos(th_show), 1.125 * np.sin(th_show)),
        xytext=(1.125 * np.cos(th_show - 0.08), 1.125 * np.sin(th_show - 0.08)),
        arrowprops=dict(arrowstyle="->", color="#000000", lw=0.8, mutation_scale=7),
    )
    ax.text(1.30, 0.36, r"$\theta(t)$", fontsize=8.2, ha="left", va="center")

    ax.add_patch(patches.Rectangle((0.0, -0.09), 3.80, 0.18, facecolor="#FFFFFF", edgecolor="#000000", lw=1.1, zorder=4))
    ax.add_patch(patches.Rectangle((3.80, -0.11), 0.18, 0.22, facecolor="#333333", edgecolor="#000000", lw=0.9, zorder=5))
    ax.add_patch(patches.Rectangle((-1.05, -0.08), 1.05, 0.16, facecolor="#D6D6D6", edgecolor="#000000", lw=1.0, zorder=4))
    ax.add_patch(patches.Circle((-0.72, 0.0), 0.25, facecolor="#777777", edgecolor="#000000", lw=1.1, zorder=6))
    ax.plot(-0.72, 0.0, marker="+", color="#FFFFFF", ms=4, mew=0.8, zorder=7)
    ax.add_patch(patches.Circle((0.0, 0.0), 0.15, facecolor="#FFFFFF", edgecolor="#000000", lw=1.1, zorder=7))
    ax.add_patch(patches.Circle((0.0, 0.0), 0.05, facecolor="#000000", edgecolor="#000000", lw=0.5, zorder=8))
    ax.plot([-1.35, 4.35], [0, 0], color="#999999", lw=0.5, ls="-.", zorder=2)

    def garis_dim(x1, x2, y, label, dy):
        ax.plot([x1, x1], [0.0, y + (0.08 if y > 0 else -0.08)], color="#666666", lw=0.5, ls=":")
        ax.plot([x2, x2], [0.0, y + (0.08 if y > 0 else -0.08)], color="#666666", lw=0.5, ls=":")
        ax.annotate(
            "",
            xy=(x2, y),
            xytext=(x1, y),
            arrowprops=dict(arrowstyle="<->", color="#000000", lw=0.75, mutation_scale=7),
        )
        ax.text((x1 + x2) / 2.0, y + dy, label, fontsize=8.0, ha="center", va="center")

    garis_dim(0.0, 3.80, -0.60, r"$L$", -0.20)
    garis_dim(-0.72, 0.0, 0.78, r"$r_b$", 0.20)
    garis_dim(-1.05, 0.0, 1.35, r"$L_e$", 0.20)

    ax.text(0.14, -0.24, r"$O$", fontsize=8.5, fontweight="bold", ha="left", va="top")
    ax.text(-0.72, -0.42, r"$m_b, R_b$", fontsize=7.6, ha="center", va="top")
    ax.text(2.25, 0.22, r"$m_p$", fontsize=8.0, ha="center", va="bottom")
    ax.text(3.96, 0.22, r"$m_u$", fontsize=8.0, ha="center", va="bottom")
    ax.annotate(
        "",
        xy=(4.38, 1.40),
        xytext=(4.38, 2.08),
        arrowprops=dict(arrowstyle="->", color="#000000", lw=0.9, mutation_scale=8),
    )
    ax.text(4.48, 1.74, r"$g$", fontsize=8.5, ha="left", va="center")

    ax.add_patch(Arc((0, 0), 0.56, 0.56, angle=0, theta1=120, theta2=240, color="#000000", lw=0.85, zorder=8))
    ax.annotate(
        "",
        xy=(-0.12, 0.25),
        xytext=(-0.18, 0.22),
        arrowprops=dict(arrowstyle="->", color="#000000", lw=0.85, mutation_scale=6),
    )
    ax.text(-0.22, 0.31, r"$\tau_{\mathrm{akt}}$", fontsize=7.5, ha="center", va="bottom")

    plt.savefig(os.path.join(out_dir, "fig1_skema.png"), bbox_inches="tight", pad_inches=0.04)
    plt.close()

    # --- GAMBAR 2: RESPONS MASSA PENYEIMBANG ---
    mb_grid = np.unique(
        np.sort(np.concatenate([np.linspace(0.0, 32.0, 65), [0.0, 6.125, 12.25, 18.375, 24.5, 30.625]]))
    )
    tau_o_list, tau_c_list, Pm_list, Fb_list = [], [], [], []
    for mb in mb_grid:
        r = simulasi_siklus(dict(PARAMS_NOMINAL, m_b=mb), N=1001)
        tau_o_list.append(r["tau_pk_buka"])
        tau_c_list.append(r["tau_pk_tutup"])
        Pm_list.append(r["P_m_pk_siklus"])
        Fb_list.append(r["prop"]["F_bantalan"])

    r_k1 = simulasi_siklus(PARAMS_NOMINAL, N=4001)
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(3.35, 3.45), sharex=True, gridspec_kw={"hspace": 0.14})
    ax1.plot(mb_grid, tau_o_list, color="#000000", lw=1.25, ls="-", label="Buka")
    ax1.plot(mb_grid, tau_c_list, color="#555555", lw=1.2, ls="--", label="Tutup")
    ax1.axvline(24.5, color="#888888", lw=0.75, ls=":", zorder=1)
    ax1.plot(24.5, r_k1["tau_pk_buka"], "o", color="#000000", ms=4.0, zorder=5)
    ax1.annotate(
        r"$\kappa = 1$",
        xy=(24.5, r_k1["tau_pk_buka"]),
        xytext=(25.5, 62),
        fontsize=7.5,
        ha="left",
        va="center",
        arrowprops=dict(arrowstyle="->", color="#000000", lw=0.7, mutation_scale=6),
    )
    ax1.set_ylabel(r"$\tau_{\mathrm{pk}}$ (N$\cdot$m)")
    ax1.set_ylim(0, 145)
    ax1.grid(True, linestyle=":", linewidth=0.5, color="#CCCCCC")
    ax1.legend(loc="upper right", frameon=True, facecolor="#FFFFFF", edgecolor="#CCCCCC", framealpha=1.0)
    ax1.text(0.03, 0.08, "(a)", transform=ax1.transAxes, fontsize=8, fontweight="bold")

    ax2_r = ax2.twinx()
    l1 = ax2.plot(mb_grid, Pm_list, color="#000000", lw=1.25, ls="-", label=r"$P_{m,\mathrm{pk}}$")
    l2 = ax2_r.plot(mb_grid, Fb_list, color="#555555", lw=1.2, ls="-.", label=r"$F_{\mathrm{bantalan}}$")
    ax2.axvline(24.5, color="#888888", lw=0.75, ls=":", zorder=1)
    ax2.plot(24.5, r_k1["P_m_pk_siklus"], "o", color="#000000", ms=3.8, zorder=5)
    ax2.set_xlabel(r"$m_b$ (kg)")
    ax2.set_ylabel(r"$P_{m,\mathrm{pk}}$ (W)")
    ax2_r.set_ylabel(r"$F_{\mathrm{bantalan}}$ (N)", color="#444444")
    ax2_r.tick_params(axis="y", colors="#444444")
    ax2.set_xlim(0, 32)
    ax2.set_ylim(0, 130)
    ax2_r.set_ylim(0, 420)
    ax2.grid(True, linestyle=":", linewidth=0.5, color="#CCCCCC")
    lines = l1 + l2
    ax2.legend(
        lines,
        [l.get_label() for l in lines],
        loc="upper center",
        frameon=True,
        facecolor="#FFFFFF",
        edgecolor="#CCCCCC",
        framealpha=1.0,
        ncol=2,
    )
    ax2.text(0.03, 0.08, "(b)", transform=ax2.transAxes, fontsize=8, fontweight="bold")
    for a in [ax1, ax2]:
        a.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax2_r.spines["top"].set_visible(False)
    fig.subplots_adjust(left=0.17, right=0.83, top=0.97, bottom=0.12)
    plt.savefig(os.path.join(out_dir, "fig2_massa_respons.png"), bbox_inches="tight", pad_inches=0.04)
    plt.close()

    # --- GAMBAR 3: REDUKSI TORSI VS WAKTU GERAK T ---
    T_grid = np.linspace(0.50, 6.0, 90)
    M1_0 = hitung_properti_massa(PARAMS_NOMINAL)["M1_0"]
    fig, ax = plt.subplots(figsize=(3.35, 2.20))
    for rb_val, ls_style, col_val, lbl in [
        (0.20, "-", "#000000", r"$r_b = 0{,}20$ m"),
        (0.40, "--", "#444444", r"$r_b = 0{,}40$ m"),
        (0.55, ":", "#000000", r"$r_b = 0{,}55$ m"),
    ]:
        mb_opt = M1_0 / rb_val
        red_list = []
        for Tv in T_grid:
            r0 = simulasi_siklus(dict(PARAMS_NOMINAL, m_b=0.0, r_b=rb_val, T=Tv), N=801)["tau_pk_siklus"]
            r1 = simulasi_siklus(dict(PARAMS_NOMINAL, m_b=mb_opt, r_b=rb_val, T=Tv), N=801)["tau_pk_siklus"]
            red_list.append((r0 - r1) / r0 * 100.0)
        ax.plot(T_grid, red_list, color=col_val, lw=1.25, ls=ls_style, label=lbl)

    ax.axhline(0.0, color="#000000", lw=0.8)
    ax.fill_between(T_grid, -18, 0, color="#EAEAEA", alpha=0.90, zorder=0)
    ax.plot(tk_040, 0.0, "o", color="#000000", ms=4.0, zorder=5)
    tk_tex = fmt_id(tk_040, 3).replace(",", "{,}")
    ax.annotate(
        rf"$T_{{\mathrm{{kritis}}}} = {tk_tex}$ s",
        xy=(tk_040, 0.0),
        xytext=(1.35, -11.5),
        fontsize=7.3,
        ha="left",
        va="center",
        arrowprops=dict(arrowstyle="->", color="#000000", lw=0.75, mutation_scale=7),
    )
    ax.set_xlabel(r"$T$ (s)")
    ax.set_ylabel("Reduksi torsi puncak (%)")
    ax.set_xlim(0.5, 6.0)
    ax.set_ylim(-18, 98)
    ax.grid(True, linestyle=":", linewidth=0.5, color="#CCCCCC")
    ax.legend(loc="lower right", frameon=True, facecolor="#FFFFFF", edgecolor="#CCCCCC", framealpha=1.0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.subplots_adjust(left=0.17, right=0.97, top=0.96, bottom=0.18)
    plt.savefig(os.path.join(out_dir, "fig3_waktu_kritis.png"), bbox_inches="tight", pad_inches=0.04)
    plt.close()

    # --- GAMBAR 4: (a) PROFIL TORSI POROS 1 SIKLUS & (b) DAYA PUNCAK PROFIL/GEARBOX ---
    r_k0 = simulasi_siklus(dict(PARAMS_NOMINAL, m_b=0.0), profil="quintic", N=1001)
    r_k1_s = simulasi_siklus(PARAMS_NOMINAL, profil="quintic", N=1001)
    t_sik = np.concatenate([r_k0["buka"]["t"], r_k0["tutup"]["t"] + PARAMS_NOMINAL["T"]])
    tau_k0 = np.concatenate([r_k0["buka"]["tau_akt"], r_k0["tutup"]["tau_akt"]])
    tau_k1 = np.concatenate([r_k1_s["buka"]["tau_akt"], r_k1_s["tutup"]["tau_akt"]])

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(3.35, 3.45), gridspec_kw={"hspace": 0.45})
    ax1.plot(t_sik, tau_k0, color="#666666", lw=1.15, ls="--", label=r"$\kappa = 0$")
    ax1.plot(t_sik, tau_k1, color="#000000", lw=1.25, ls="-", label=r"$\kappa = 1$")
    ax1.axvline(3.0, color="#999999", lw=0.7, ls=":")
    ax1.axhline(0.0, color="#888888", lw=0.6)
    ax1.set_xlabel(r"$t$ (s)")
    ax1.set_ylabel(r"$\tau_{\mathrm{akt}}$ (N$\cdot$m)")
    ax1.set_xlim(0, 6.0)
    ax1.set_ylim(-50, 145)
    ax1.grid(True, linestyle=":", linewidth=0.5, color="#CCCCCC")
    ax1.legend(loc="upper center", ncol=2, frameon=True, facecolor="#FFFFFF", edgecolor="#CCCCCC", framealpha=1.0)
    ax1.text(0.03, 0.08, "(a)", transform=ax1.transAxes, fontsize=8, fontweight="bold")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    cats = ["Quintic\n(Planetary)", "Trapesium\n(Planetary)", "Segitiga\n(Planetary)", "Quintic\n(Worm)"]
    x_pos = np.arange(len(cats))
    bars2 = ax2.bar(
        x_pos,
        data_profil_daya,
        width=0.52,
        color=["#222222", "#666666", "#999999", "#D0D0D0"],
        edgecolor="#000000",
        lw=0.7,
    )
    ax2.set_xticks(x_pos)
    ax2.set_xticklabels(cats, fontsize=6.8)
    ax2.set_ylabel(r"$P_{m,\mathrm{pk}}$ (W)")
    ax2.set_ylim(0, 46)
    ax2.grid(True, axis="y", linestyle=":", linewidth=0.5, color="#CCCCCC")
    for b_rect, val in zip(bars2, data_profil_daya):
        ax2.text(
            b_rect.get_x() + b_rect.get_width() / 2.0,
            val + 1.0,
            fmt_id(val, 2),
            va="bottom",
            ha="center",
            fontsize=7.0,
        )
    ax2.text(0.03, 0.85, "(b)", transform=ax2.transAxes, fontsize=8, fontweight="bold", ha="left")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    fig.subplots_adjust(left=0.18, right=0.97, top=0.97, bottom=0.12)
    plt.savefig(os.path.join(out_dir, "fig4_torsi_profil.png"), bbox_inches="tight", pad_inches=0.04)
    plt.close()


# ==============================================================================
# 7. PROGRAM UTAMA: CETAK SELURUH TABEL, CEK ODE, & SIMPAN GRAFIK
# ==============================================================================
def main(out_dir=".", save_json_path=None):
    print("=" * 78)
    print("SIMULASI DINAMIKA ROTASI PALANG PINTU PARKIR OTOMATIS (PYTHON)")
    print("Penulis 1: Arsyad Imam Tantowi (NRP 2042261001)")
    print("Penulis 2: Kahfi Ardiansyah    (NRP 2042261075)")
    print("Departemen Teknik Instrumentasi, Fakultas Vokasi, ITS")
    print("=" * 78)

    results = {}

    # A. Properti Dasar (kappa = 0)
    p0 = dict(PARAMS_NOMINAL, m_b=0.0)
    prop0 = hitung_properti_massa(p0)
    results["prop0"] = {**prop0, "tau_g0": prop0["M1_0"] * p0["g"], "I_m_ref": p0["i_gear"] ** 2 * p0["J_m"]}
    print("\n[1] Properti Dasar Tanpa Penyeimbang (kappa = 0):")
    print(f"    M1,0    = {prop0['M1_0']:.4f} kg.m")
    print(f"    x_cm,0  = {prop0['x_cm']:.4f} m")
    print(f"    tau_g0  = {prop0['M1_0'] * p0['g']:.3f} N.m")
    print(f"    I_0     = {prop0['I_0']:.4f} kg.m^2")
    print(f"    I_m,ref = {p0['i_gear']**2 * p0['J_m']:.4f} kg.m^2")

    # B. Tabel II & Cek ODE RK45 + Neraca Energi
    print("\n[2] TABEL II: Pengaruh Massa Penyeimbang (r_b = 0.40 m, T = 3.0 s, Quintic)")
    print(
        f"{'m_b':>7} {'kap':>5} {'x_cm':>8} {'I_tot':>6} {'t_buka':>7} {'t_tutup':>8} "
        f"{'t_RMS':>6} {'Pm_pk':>7} {'Em_sik':>7} {'tm_pk':>6} {'Ia_pk':>6} {'F_ban':>6} {'SF':>5}"
    )
    tabel2 = []
    max_err_th = 0.0
    max_err_om = 0.0
    max_res_E = 0.0
    w_gesek_fase = 0.0

    for kap in [0.00, 0.25, 0.50, 0.75, 1.00, 1.25]:
        mb = kap * prop0["M1_0"] / PARAMS_NOMINAL["r_b"]
        p_cur = dict(PARAMS_NOMINAL, m_b=mb)
        r = simulasi_siklus(p_cur, profil="quintic", N=4001)
        e_th, e_om = verifikasi_ode_rk45(p_cur)
        max_err_th = max(max_err_th, e_th)
        max_err_om = max(max_err_om, e_om)
        max_res_E = max(max_res_E, r["residu_E_max"])
        w_gesek_fase = r["buka"]["W_gesek"]
        row = {
            "m_b": mb,
            "kappa": kap,
            "x_cm": r["prop"]["x_cm"],
            "I_tot": r["prop"]["I_tot"],
            "tau_pk_buka": r["tau_pk_buka"],
            "tau_pk_tutup": r["tau_pk_tutup"],
            "tau_rms": r["tau_rms_siklus"],
            "P_m_pk": r["P_m_pk_siklus"],
            "E_m_siklus": r["E_m_siklus"],
            "tau_m_pk": r["tau_m_pk"],
            "I_a_pk": r["I_a_pk"],
            "F_bantalan": r["prop"]["F_bantalan"],
            "SF_motor": r["SF_motor"],
        }
        tabel2.append(row)
        print(
            f"{mb:7.3f} {kap:5.2f} {row['x_cm']:8.4f} {row['I_tot']:6.2f} "
            f"{row['tau_pk_buka']:7.2f} {row['tau_pk_tutup']:8.2f} {row['tau_rms']:6.2f} "
            f"{row['P_m_pk']:7.2f} {row['E_m_siklus']:7.2f} {row['tau_m_pk']:6.3f} "
            f"{row['I_a_pk']:6.2f} {row['F_bantalan']:6.1f} {row['SF_motor']:5.2f}"
        )

    results["tabel2"] = tabel2
    results["ode"] = {
        "max_err_theta": max_err_th,
        "max_err_omega": max_err_om,
        "max_residu_E": max_res_E,
        "W_gesek_fase": w_gesek_fase,
    }
    print(f"\n    Cek ODE RK45: galat sudut maks = {max_err_th:.2e} rad, residu energi maks = {max_res_E:.2e} J")

    # C. Tabel III: Pengaruh Posisi r_b pada kappa = 1
    print("\n[3] TABEL III: Pengaruh Posisi r_b pada Setimbang Statis (kappa = 1.00)")
    print(f"{'r_b':>5} {'m_b*':>6} {'I_b':>5} {'I_tot':>6} {'F_ban':>6} {'t(3s)':>7} {'P(3s)':>7} {'E(3s)':>7} {'t(1.5s)':>8} {'P(1.5s)':>8}")
    tabel3 = []
    for rb in [0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55]:
        mb_opt = prop0["M1_0"] / rb
        r3 = simulasi_siklus(dict(PARAMS_NOMINAL, r_b=rb, m_b=mb_opt, T=3.0), N=4001)
        r15 = simulasi_siklus(dict(PARAMS_NOMINAL, r_b=rb, m_b=mb_opt, T=1.5), N=4001)
        row = {
            "r_b": rb,
            "m_b_opt": mb_opt,
            "I_b": r3["prop"]["I_b"],
            "I_tot": r3["prop"]["I_tot"],
            "F_bantalan": r3["prop"]["F_bantalan"],
            "tau_3s": r3["tau_pk_siklus"],
            "P_3s": r3["P_m_pk_siklus"],
            "E_3s": r3["E_m_siklus"],
            "tau_15s": r15["tau_pk_siklus"],
            "P_15s": r15["P_m_pk_siklus"],
        }
        tabel3.append(row)
        print(
            f"{rb:5.2f} {mb_opt:6.2f} {row['I_b']:5.2f} {row['I_tot']:6.2f} {row['F_bantalan']:6.1f} "
            f"{row['tau_3s']:7.2f} {row['P_3s']:7.2f} {row['E_3s']:7.2f} {row['tau_15s']:8.2f} {row['P_15s']:8.2f}"
        )
    results["tabel3"] = tabel3

    # D. Tabel IV: Matriks 2D (m_b x r_b)
    print("\n[4] TABEL IV: Matriks Torsi Puncak Siklus (N.m) pada T = 3.0 s")
    rb_cols = [0.20, 0.30, 0.40, 0.50]
    mb_rows = [0.0, 10.0, 15.0, 20.0, 24.5, 30.0, 40.0, 49.0]
    tabel4 = []
    print(f"{'m_b':>6}" + "".join([f" {rb:8.2f}m" for rb in rb_cols]))
    for mb in mb_rows:
        vals = [simulasi_siklus(dict(PARAMS_NOMINAL, m_b=mb, r_b=rb, T=3.0), N=4001)["tau_pk_siklus"] for rb in rb_cols]
        tabel4.append({"m_b": mb, "vals": vals})
        print(f"{mb:6.1f}" + "".join([f" {v:9.2f}" for v in vals]))
    results["tabel4"] = {"rb_cols": rb_cols, "rows": tabel4}

    # E. Tabel V: Lintas Waktu T, Profil, Gearbox, dan T_kritis
    print("\n[5] TABEL V: Efektivitas Lintas Waktu T, Profil, dan Gearbox (r_b = 0.40 m)")
    print(f"{'Skenario':<36} {'t(k=0)':>7} {'t(k=1)':>7} {'RedT%':>7} {'P(k=0)':>7} {'P(k=1)':>7} {'RedP%':>7}")
    skenario_list = [
        ("Quintic, T = 6,0 s (Planetary)", "quintic", 6.0, 0.85),
        ("Quintic, T = 4,5 s (Planetary)", "quintic", 4.5, 0.85),
        ("Quintic, T = 3,0 s (Planetary)", "quintic", 3.0, 0.85),
        ("Quintic, T = 2,0 s (Planetary)", "quintic", 2.0, 0.85),
        ("Quintic, T = 1,5 s (Planetary)", "quintic", 1.5, 0.85),
        ("Quintic, T = 1,2 s (Planetary)", "quintic", 1.2, 0.85),
        ("Quintic, T = 1,0 s (Planetary)", "quintic", 1.0, 0.85),
        ("Quintic, T = 0,8 s (Planetary)", "quintic", 0.8, 0.85),
        ("Quintic, T = 0,6 s (Planetary)", "quintic", 0.6, 0.85),
        ("Trapesium (t_a = T/4), T = 3,0 s (Planetary)", "trapesium", 3.0, 0.85),
        ("Segitiga (t_a = T/2), T = 3,0 s (Planetary)", "segitiga", 3.0, 0.85),
        ("Quintic, T = 3,0 s (Worm, eta = 0,60)", "quintic", 3.0, 0.60),
    ]
    tabel5 = []
    daya_grafik4 = {}
    for label, prof, Tv, eta_v in skenario_list:
        r0 = simulasi_siklus(dict(PARAMS_NOMINAL, m_b=0.0, T=Tv, eta=eta_v), profil=prof, N=4001)
        r1 = simulasi_siklus(dict(PARAMS_NOMINAL, m_b=24.5, T=Tv, eta=eta_v), profil=prof, N=4001)
        red_t = (r0["tau_pk_siklus"] - r1["tau_pk_siklus"]) / r0["tau_pk_siklus"] * 100.0
        red_p = (r0["P_m_pk_siklus"] - r1["P_m_pk_siklus"]) / r0["P_m_pk_siklus"] * 100.0
        tabel5.append({
            "label": label,
            "tau_0": r0["tau_pk_siklus"],
            "tau_1": r1["tau_pk_siklus"],
            "red_t": red_t,
            "P_0": r0["P_m_pk_siklus"],
            "P_1": r1["P_m_pk_siklus"],
            "red_p": red_p,
        })
        print(
            f"{label:<36} {r0['tau_pk_siklus']:7.2f} {r1['tau_pk_siklus']:7.2f} {red_t:7.2f} "
            f"{r0['P_m_pk_siklus']:7.2f} {r1['P_m_pk_siklus']:7.2f} {red_p:7.2f}"
        )
        daya_grafik4[label] = r1["P_m_pk_siklus"]
    results["tabel5"] = tabel5

    print("\n    Batas Waktu Kritis T_kritis:")
    tk_map = {}
    for rb in [0.20, 0.30, 0.40, 0.55]:
        tk = cari_T_kritis(rb)
        tk_map[f"{rb:.2f}"] = tk
        print(f"    r_b = {rb:.2f} m -> T_kritis = {tk:.3f} s")
    results["T_kritis"] = tk_map

    print("\n    Sensitivitas Gesekan Coulomb (T = 3.0 s):")
    gesek_res = {}
    for kap_lbl, mb_v in [("k0", 0.0), ("k1", 24.5)]:
        gesek_res[kap_lbl] = {}
        for tf0 in [1.0, 2.5, 5.0]:
            rf = simulasi_siklus(dict(PARAMS_NOMINAL, m_b=mb_v, tau_f0=tf0), N=4001)
            pangsa_f = rf["W_gesek_siklus"] / rf["E_poros_pos_siklus"] * 100.0
            gesek_res[kap_lbl][f"{tf0:.1f}"] = {
                "tau_pk": rf["tau_pk_siklus"],
                "E_m": rf["E_m_siklus"],
                "pangsa_gesek_poros": pangsa_f,
            }
            print(
                f"    [{kap_lbl}] tau_f0 = {tf0:.1f} N.m -> tau_pk = {rf['tau_pk_siklus']:.2f} N.m, "
                f"E_m = {rf['E_m_siklus']:.2f} J, pangsa gesek = {pangsa_f:.2f}%"
            )
    results["gesekan"] = gesek_res

    # F. Tabel VI: Rambatan Ralat Pengukuran Dasar (Taylor, 1997)
    print("\n[6] TABEL VI: Rambatan Ralat Pengukuran Dasar (T = 3.0 s, r_b = 0.40 m)")
    keys_k0 = ["L", "m_p", "m_u", "L_e", "m_e", "T", "tau_f0", "b_visc", "eta"]
    keys_k1 = ["L", "m_p", "m_u", "L_e", "m_e", "R_b", "m_b", "r_b", "T", "tau_f0", "b_visc", "eta"]

    nom0, err0, pct0, sens0 = hitung_rambatan_ralat(p0, keys_k0)
    nom1, err1, pct1, sens1 = hitung_rambatan_ralat(PARAMS_NOMINAL, keys_k1)
    results["tabel6"] = {
        "k0": {"nom": nom0, "err": err0, "pct": pct0},
        "k1": {"nom": nom1, "err": err1, "pct": pct1, "sens_tau_buka": sens1["tau_pk_buka"]},
    }

    for judul, nom, err, pct in [
        ("kappa = 0 (Tanpa Penyeimbang)", nom0, err0, pct0),
        ("kappa = 1 (Setimbang Statis)", nom1, err1, pct1),
    ]:
        print(f"    --- {judul} ---")
        for m_name in ["I_tot", "tau_pk_buka", "P_m_pk_buka", "E_m_siklus"]:
            rel = err[m_name] / nom[m_name] * 100.0
            top = sorted(pct[m_name].items(), key=lambda x: -x[1])[:3]
            top_s = ", ".join(f"{k}={v:.1f}%" for k, v in top)
            print(f"    {m_name:<14} = {nom[m_name]:7.2f} +/- {err[m_name]:5.2f} ({rel:5.2f}%) | dominan: {top_s}")

    # G. Simpan 4 Grafik Monokrom
    data_g4 = [
        daya_grafik4["Quintic, T = 3,0 s (Planetary)"],
        daya_grafik4["Trapesium (t_a = T/4), T = 3,0 s (Planetary)"],
        daya_grafik4["Segitiga (t_a = T/2), T = 3,0 s (Planetary)"],
        daya_grafik4["Quintic, T = 3,0 s (Worm, eta = 0,60)"],
    ]
    buat_semua_grafik(data_g4, tk_map["0.40"], out_dir=out_dir)
    print("\n[7] Seluruh grafik monokrom berhasil disimpan di:", out_dir)

    if save_json_path:
        with open(save_json_path, "w", encoding="utf-8") as f:
            json.dump(results, f, indent=2)


if __name__ == "__main__":
    script_dir = os.path.dirname(os.path.abspath(__file__))
    fig_dir = os.path.normpath(os.path.join(script_dir, "..", "figures"))
    json_out = os.path.normpath(os.path.join(script_dir, "hasil_simulasi_terverifikasi.json"))
    main(out_dir=fig_dir, save_json_path=json_out)
