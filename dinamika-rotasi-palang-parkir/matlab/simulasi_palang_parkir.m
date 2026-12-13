%% Simulasi Dinamika Rotasi dan Aktuator Palang Pintu Parkir Otomatis (MATLAB)
% Penulis 1 : Arsyad Imam Tantowi (NRP: 2042261001) - 2042261001@student.its.ac.id
% Penulis 2 : Kahfi Ardiansyah (NRP: 2042261075)    - 2042261075@student.its.ac.id
% Prodi     : D4 Teknologi Rekayasa Instrumentasi, Fakultas Vokasi, ITS
% Matkul    : Fisika Terapan (VW231902)
% Dosen     : Sefi Novendra Patrialova, S.Si., M.T. & Ahmad Radhy, S.Si., M.Si.
%
% Deskripsi:
% Skrip MATLAB ini merupakan padanan dari skrip Python untuk memodelkan
% pengaruh massa dan posisi beban penyeimbang palang pintu parkir otomatis 4 m.
% Mencakup perhitungan Tabel II sampai Tabel VI, cek gerak dengan ode45,
% pencarian T_kritis, rambatan ralat pengukuran dasar, dan grafik monokrom.
%
% Kompatibilitas  : MATLAB R2016b atau lebih baru.
% Cara menjalankan: ketik 'simulasi_palang_parkir' di Command Window MATLAB.

clear; clc; close all;

%% 1. PARAMETER NOMINAL SISTEM (TABEL I)
p_nom = struct( ...
    'L', 4.00, ...          % panjang lengan palang utama (m)
    'm_p', 4.80, ...        % massa batang aluminium 6063-T6 + karet & LED (kg)
    'm_u', 0.20, ...        % massa tutup ujung dan reflektor (kg)
    'L_e', 0.60, ...        % panjang lengan ekor (m)
    'm_e', 2.00, ...        % massa lengan ekor dan hub penjepit (kg)
    'R_b', 0.080, ...       % jari-jari silinder baja penyeimbang (m)
    'm_b', 24.50, ...       % massa beban penyeimbang nominal saat kappa = 1 (kg)
    'r_b', 0.400, ...       % jarak beban penyeimbang nominal dari poros (m)
    'T', 3.00, ...          % waktu gerak satu fase buka/tutup (s)
    'tau_f0', 2.50, ...     % torsi gesek Coulomb poros (N.m)
    'b_visc', 0.80, ...     % koefisien redaman viskos poros (N.m.s/rad)
    'eta', 0.85, ...        % efisiensi mekanis planetary gearbox 2-tingkat (-)
    'i_gear', 60.0, ...     % rasio reduksi gearbox (-)
    'J_m', 2.5e-4, ...      % momen inersia rotor motor BLDC (kg.m^2)
    'K_t', 0.068, ...       % konstanta torsi motor BLDC (N.m/A)
    'tau_m_maks', 1.20, ... % torsi batas intermiten acuan motor BLDC 24 VDC (N.m)
    'g', 9.81, ...          % percepatan gravitasi (m/s^2)
    'theta_f', pi / 2.0 ... % sudut bukaan penuh 90 derajat (rad)
);

% Toleransi pengukuran / perakitan (+/- delta x_i) untuk rambatan ralat dasar
ralat_p = struct( ...
    'L', 0.010, ...
    'm_p', 0.100, ...
    'm_u', 0.020, ...
    'L_e', 0.005, ...
    'm_e', 0.050, ...
    'R_b', 0.002, ...
    'm_b', 0.250, ...
    'r_b', 0.005, ...
    'T', 0.050, ...
    'tau_f0', 0.500, ...
    'b_visc', 0.160, ...
    'eta', 0.030 ...
);

fprintf('==============================================================================\n');
fprintf('SIMULASI DINAMIKA ROTASI PALANG PINTU PARKIR OTOMATIS (MATLAB)\n');
fprintf('Penulis 1: Arsyad Imam Tantowi (NRP 2042261001)\n');
fprintf('Penulis 2: Kahfi Ardiansyah    (NRP 2042261075)\n');
fprintf('Departemen Teknik Instrumentasi, Fakultas Vokasi, ITS\n');
fprintf('==============================================================================\n');

%% 2. PROPERTI DASAR TANPA PENYEIMBANG (kappa = 0)
p0 = p_nom;
p0.m_b = 0.0;
prop0 = hitung_properti_massa(p0);

fprintf('\n[1] Properti Dasar Tanpa Penyeimbang (kappa = 0):\n');
fprintf('    M1,0    = %.4f kg.m\n', prop0.M1_0);
fprintf('    x_cm,0  = %.4f m\n', prop0.x_cm);
fprintf('    tau_g0  = %.3f N.m\n', prop0.M1_0 * p0.g);
fprintf('    I_0     = %.4f kg.m^2\n', prop0.I_0);
fprintf('    I_m,ref = %.4f kg.m^2\n', (p0.i_gear^2) * p0.J_m);

%% 3. TABEL II DAN CEK GERAK DENGAN ODE45
fprintf('\n[2] TABEL II: Pengaruh Massa Penyeimbang (r_b = 0.40 m, T = 3.0 s, Quintic)\n');
fprintf('%7s %5s %8s %6s %7s %8s %6s %7s %7s %6s %6s %6s %5s\n', ...
    'm_b', 'kap', 'x_cm', 'I_tot', 't_buka', 't_tutup', 't_RMS', ...
    'Pm_pk', 'Em_sik', 'tm_pk', 'Ia_pk', 'F_ban', 'SF');

kappa_list = [0.00, 0.25, 0.50, 0.75, 1.00, 1.25];
max_err_th = 0.0;
max_res_E = 0.0;

for idx = 1:length(kappa_list)
    kap = kappa_list(idx);
    p_cur = p_nom;
    p_cur.m_b = kap * prop0.M1_0 / p_nom.r_b;
    r = simulasi_siklus(p_cur, 'quintic', 4001);
    [e_th, ~] = verifikasi_ode45(p_cur);
    max_err_th = max(max_err_th, e_th);
    max_res_E = max(max_res_E, r.residu_E_max);

    fprintf('%7.3f %5.2f %8.4f %6.2f %7.2f %8.2f %6.2f %7.2f %7.2f %6.3f %6.2f %6.1f %5.2f\n', ...
        p_cur.m_b, kap, r.prop.x_cm, r.prop.I_tot, r.tau_pk_buka, r.tau_pk_tutup, ...
        r.tau_rms_siklus, r.P_m_pk_siklus, r.E_m_siklus, r.tau_m_pk, r.I_a_pk, ...
        r.prop.F_bantalan, r.SF_motor);
end

fprintf('\n    Cek ODE45: galat sudut maks = %.2e rad, residu energi maks = %.2e J\n', max_err_th, max_res_E);

%% 4. TABEL III: PENGARUH POSISI r_b PADA SETIMBANG STATIS (kappa = 1.00)
fprintf('\n[3] TABEL III: Pengaruh Posisi r_b pada Setimbang Statis (kappa = 1.00)\n');
fprintf('%5s %6s %5s %6s %6s %7s %7s %7s %8s %8s\n', ...
    'r_b', 'm_b*', 'I_b', 'I_tot', 'F_ban', 't(3s)', 'P(3s)', 'E(3s)', 't(1.5s)', 'P(1.5s)');

rb_list = 0.15:0.05:0.55;
for idx = 1:length(rb_list)
    rb = rb_list(idx);
    mb_opt = prop0.M1_0 / rb;

    p3 = p_nom; p3.r_b = rb; p3.m_b = mb_opt; p3.T = 3.0;
    r3 = simulasi_siklus(p3, 'quintic', 4001);

    p15 = p3; p15.T = 1.5;
    r15 = simulasi_siklus(p15, 'quintic', 4001);

    fprintf('%5.2f %6.2f %5.2f %6.2f %6.1f %7.2f %7.2f %7.2f %8.2f %8.2f\n', ...
        rb, mb_opt, r3.prop.I_b, r3.prop.I_tot, r3.prop.F_bantalan, ...
        r3.tau_pk_siklus, r3.P_m_pk_siklus, r3.E_m_siklus, ...
        r15.tau_pk_siklus, r15.P_m_pk_siklus);
end

%% 5. TABEL IV: MATRIKS INTERAKSI 2D (m_b x r_b) PADA T = 3.0 s
fprintf('\n[4] TABEL IV: Matriks Torsi Puncak Siklus (N.m) pada T = 3.0 s\n');
rb_cols = [0.20, 0.30, 0.40, 0.50];
mb_rows = [0.0, 10.0, 15.0, 20.0, 24.5, 30.0, 40.0, 49.0];

fprintf('%6s %8.2fm %8.2fm %8.2fm %8.2fm\n', 'm_b', rb_cols(1), rb_cols(2), rb_cols(3), rb_cols(4));
for i_m = 1:length(mb_rows)
    fprintf('%6.1f', mb_rows(i_m));
    for i_r = 1:length(rb_cols)
        p_mat = p_nom;
        p_mat.m_b = mb_rows(i_m);
        p_mat.r_b = rb_cols(i_r);
        p_mat.T = 3.0;
        rm = simulasi_siklus(p_mat, 'quintic', 4001);
        fprintf(' %9.2f', rm.tau_pk_siklus);
    end
    fprintf('\n');
end

%% 6. TABEL V: LINTAS WAKTU T, PROFIL KINEMATIKA, GEARBOX, DAN T_KRITIS
fprintf('\n[5] TABEL V: Efektivitas Lintas Waktu T, Profil, dan Gearbox (r_b = 0.40 m)\n');
fprintf('%-34s %7s %7s %7s %7s %7s %7s\n', 'Skenario', 't(k=0)', 't(k=1)', 'RedT%', 'P(k=0)', 'P(k=1)', 'RedP%');

skenario = {
    'Quintic, T=6.0s, Planetary',       'quintic',   6.0, 0.85;
    'Quintic, T=4.5s, Planetary',       'quintic',   4.5, 0.85;
    'Quintic, T=3.0s, Planetary',       'quintic',   3.0, 0.85;
    'Quintic, T=2.0s, Planetary',       'quintic',   2.0, 0.85;
    'Quintic, T=1.5s, Planetary',       'quintic',   1.5, 0.85;
    'Quintic, T=1.2s, Planetary',       'quintic',   1.2, 0.85;
    'Quintic, T=1.0s, Planetary',       'quintic',   1.0, 0.85;
    'Quintic, T=0.8s, Planetary',       'quintic',   0.8, 0.85;
    'Quintic, T=0.6s, Planetary',       'quintic',   0.6, 0.85;
    'Trapesium, T=3.0s, Planetary',     'trapesium', 3.0, 0.85;
    'Segitiga, T=3.0s, Planetary',      'segitiga',  3.0, 0.85;
    'Quintic, T=3.0s, Worm (eta=0.60)', 'quintic',   3.0, 0.60 ...
};

daya_g4 = zeros(1, 4);
for k = 1:size(skenario, 1)
    lbl = skenario{k, 1};
    prof = skenario{k, 2};
    Tv = skenario{k, 3};
    etav = skenario{k, 4};

    pa = p_nom; pa.m_b = 0.0;  pa.T = Tv; pa.eta = etav;
    pb = p_nom; pb.m_b = 24.5; pb.T = Tv; pb.eta = etav;
    ra = simulasi_siklus(pa, prof, 4001);
    rb_res = simulasi_siklus(pb, prof, 4001);

    red_t = (ra.tau_pk_siklus - rb_res.tau_pk_siklus) / ra.tau_pk_siklus * 100.0;
    red_p = (ra.P_m_pk_siklus - rb_res.P_m_pk_siklus) / ra.P_m_pk_siklus * 100.0;

    fprintf('%-34s %7.2f %7.2f %7.2f %7.2f %7.2f %7.2f\n', ...
        lbl, ra.tau_pk_siklus, rb_res.tau_pk_siklus, red_t, ...
        ra.P_m_pk_siklus, rb_res.P_m_pk_siklus, red_p);

    if k == 3,  daya_g4(1) = rb_res.P_m_pk_siklus; end
    if k == 10, daya_g4(2) = rb_res.P_m_pk_siklus; end
    if k == 11, daya_g4(3) = rb_res.P_m_pk_siklus; end
    if k == 12, daya_g4(4) = rb_res.P_m_pk_siklus; end
end

fprintf('\n    Batas Waktu Kritis T_kritis:\n');
rb_kritis = [0.20, 0.30, 0.40, 0.55];
tk_040 = 0.616;
for idx = 1:length(rb_kritis)
    tk = cari_T_kritis(p_nom, rb_kritis(idx), 35);
    if abs(rb_kritis(idx) - 0.40) < 1e-9
        tk_040 = tk;
    end
    fprintf('    r_b = %.2f m -> T_kritis = %.3f s\n', rb_kritis(idx), tk);
end

fprintf('\n    Sensitivitas Gesekan Coulomb (T = 3.0 s):\n');
tf0_list = [1.0, 2.5, 5.0];
mb_pair = [0.0, 24.5];
kap_lbl = {'k=0', 'k=1'};
for ik = 1:2
    for idx = 1:length(tf0_list)
        pf = p_nom; pf.m_b = mb_pair(ik); pf.tau_f0 = tf0_list(idx);
        rf = simulasi_siklus(pf, 'quintic', 4001);
        pangsa_f = rf.W_gesek_siklus / rf.E_poros_pos_siklus * 100.0;
        fprintf('    [%s] tau_f0 = %.1f N.m -> tau_pk = %.2f N.m, E_m = %.2f J, pangsa gesek = %.2f%%\n', ...
            kap_lbl{ik}, tf0_list(idx), rf.tau_pk_siklus, rf.E_m_siklus, pangsa_f);
    end
end

%% 7. TABEL VI: RAMBATAN RALAT & KONTRIBUSI KUADRAT RALAT (PERS. 14-15, TAYLOR 1997)
fprintf('\n[6] TABEL VI: Rambatan Ralat Pengukuran Dasar (T = 3.0 s, r_b = 0.40 m)\n');
keys_k0 = {'L', 'm_p', 'm_u', 'L_e', 'm_e', 'T', 'tau_f0', 'b_visc', 'eta'};
keys_k1 = {'L', 'm_p', 'm_u', 'L_e', 'm_e', 'R_b', 'm_b', 'r_b', 'T', 'tau_f0', 'b_visc', 'eta'};

[nom0, err0] = hitung_rambatan_ralat(p0, ralat_p, keys_k0);
[nom1, err1] = hitung_rambatan_ralat(p_nom, ralat_p, keys_k1);

metrik_list = {'I_tot', 'tau_pk_buka', 'P_m_pk_buka', 'E_m_siklus'};
fprintf('    --- kappa = 0 (Tanpa Penyeimbang) ---\n');
for i = 1:length(metrik_list)
    mn = metrik_list{i};
    fprintf('    %-14s = %7.2f +/- %5.2f (%.2f%%)\n', mn, nom0.(mn), err0.(mn), err0.(mn)/nom0.(mn)*100);
end

fprintf('    --- kappa = 1 (Setimbang Statis) ---\n');
for i = 1:length(metrik_list)
    mn = metrik_list{i};
    fprintf('    %-14s = %7.2f +/- %5.2f (%.2f%%)\n', mn, nom1.(mn), err1.(mn), err1.(mn)/nom1.(mn)*100);
end

%% 8. PEMBUATAN GRAFIK MONOKROM (HITAM, ABU, PUTIH)
buat_grafik_matlab(p_nom, daya_g4, tk_040);
fprintf('\n[7] Grafik monokrom MATLAB berhasil disimpan:\n');
fprintf('    - fig2_massa_respons_matlab.png\n');
fprintf('    - fig3_waktu_kritis_matlab.png\n');
fprintf('    - fig4_torsi_profil_matlab.png\n');


%% =============================================================================
%  FUNGSI-FUNGSI LOKAL
%  =============================================================================

function prop = hitung_properti_massa(p)
    prop.M1_0 = p.m_p * (p.L / 2.0) + p.m_u * p.L - p.m_e * (p.L_e / 2.0);
    prop.M1_net = prop.M1_0 - p.m_b * p.r_b;
    prop.kappa = (p.m_b * p.r_b) / prop.M1_0;
    prop.M_tot = p.m_p + p.m_u + p.m_e + p.m_b;
    prop.x_cm = prop.M1_net / prop.M_tot;

    prop.I_0 = (1.0/3.0) * p.m_p * p.L^2 + p.m_u * p.L^2 + (1.0/3.0) * p.m_e * p.L_e^2;
    prop.I_b = p.m_b * (0.5 * p.R_b^2 + p.r_b^2);
    prop.I_tot = prop.I_0 + prop.I_b;
    prop.F_bantalan = prop.M_tot * p.g;
end

function [th, om, al] = profil_kinematika(t, T, theta_f, profil, menutup)
    s = t / T;
    if strcmp(profil, 'quintic')
        q = 10.0 * s.^3 - 15.0 * s.^4 + 6.0 * s.^5;
        dq = (30.0 * s.^2 - 60.0 * s.^3 + 30.0 * s.^4) / T;
        ddq = (60.0 * s - 180.0 * s.^2 + 120.0 * s.^3) / (T^2);
        if menutup
            th = theta_f * (1.0 - q); om = -theta_f * dq; al = -theta_f * ddq;
        else
            th = theta_f * q; om = theta_f * dq; al = theta_f * ddq;
        end
    elseif strcmp(profil, 'trapesium')
        ta = 0.25 * T;
        v_puncak = theta_f / (T - ta);
        a_konst = v_puncak / ta;
        q = zeros(size(t)); dq = zeros(size(t)); ddq = zeros(size(t));

        m1 = t <= ta;
        m2 = (t > ta) & (t < T - ta);
        m3 = t >= T - ta;

        q(m1) = 0.5 * a_konst * t(m1).^2;
        dq(m1) = a_konst * t(m1);
        ddq(m1) = a_konst;

        q(m2) = 0.5 * a_konst * ta^2 + v_puncak * (t(m2) - ta);
        dq(m2) = v_puncak;
        ddq(m2) = 0.0;

        dt3 = T - t(m3);
        q(m3) = theta_f - 0.5 * a_konst * dt3.^2;
        dq(m3) = a_konst * dt3;
        ddq(m3) = -a_konst;

        if menutup
            th = theta_f - q; om = -dq; al = -ddq;
        else
            th = q; om = dq; al = ddq;
        end
    elseif strcmp(profil, 'segitiga')
        ta = 0.50 * T;
        a_konst = theta_f / (ta^2);
        q = zeros(size(t)); dq = zeros(size(t)); ddq = zeros(size(t));

        m1 = t <= ta;
        m2 = t > ta;

        q(m1) = 0.5 * a_konst * t(m1).^2;
        dq(m1) = a_konst * t(m1);
        ddq(m1) = a_konst;

        dt2 = T - t(m2);
        q(m2) = theta_f - 0.5 * a_konst * dt2.^2;
        dq(m2) = a_konst * dt2;
        ddq(m2) = -a_konst;

        if menutup
            th = theta_f - q; om = -dq; al = -ddq;
        else
            th = q; om = dq; al = ddq;
        end
    else
        error('Profil kinematika tidak dikenal: %s', profil);
    end
end

function out = simulasi_siklus(p, profil, N)
    prop = hitung_properti_massa(p);
    T = p.T;
    t = linspace(0.0, T, N);

    fase_names = {'buka', 'tutup'};
    fase_flags = [false, true];
    res_f = struct();

    for idx = 1:2
        [th, om, al] = profil_kinematika(t, T, p.theta_f, profil, fase_flags(idx));
        tau_f = p.tau_f0 * sign(om) + p.b_visc * om;
        tau_akt = prop.I_tot * al + prop.M1_net * p.g * cos(th) + tau_f;
        P_poros = tau_akt .* om;

        tau_m = p.J_m * p.i_gear * al + ...
            (P_poros >= 0.0) .* (tau_akt / (p.i_gear * p.eta)) + ...
            (P_poros < 0.0)  .* (p.eta * tau_akt / p.i_gear);
        om_m = p.i_gear * om;
        P_m = tau_m .* om_m;

        W_poros = trapz(t, P_poros);
        W_gesek = trapz(t, tau_f .* om);
        dU_g = prop.M1_net * p.g * (sin(th(end)) - sin(th(1)));
        dK_rot = 0.5 * prop.I_tot * (om(end)^2 - om(1)^2);
        residu_E = abs(W_poros - (dK_rot + dU_g + W_gesek));

        f = struct();
        f.t = t;
        f.tau_akt = tau_akt;
        f.tau_pk = max(abs(tau_akt));
        f.tau_rms = sqrt(trapz(t, tau_akt.^2) / T);
        f.tau_m_pk = max(abs(tau_m));
        f.P_m_pk = max(max(P_m, 0.0));
        f.E_m_pos = trapz(t, max(P_m, 0.0));
        f.E_poros_pos = trapz(t, max(P_poros, 0.0));
        f.W_gesek = W_gesek;
        f.residu_E = residu_E;

        res_f.(fase_names{idx}) = f;
    end

    out = struct();
    out.prop = prop;
    out.buka = res_f.buka;
    out.tutup = res_f.tutup;
    out.tau_pk_buka = res_f.buka.tau_pk;
    out.tau_pk_tutup = res_f.tutup.tau_pk;
    out.tau_pk_siklus = max(res_f.buka.tau_pk, res_f.tutup.tau_pk);
    out.tau_rms_siklus = sqrt(0.5 * (res_f.buka.tau_rms^2 + res_f.tutup.tau_rms^2));
    out.tau_m_pk = max(res_f.buka.tau_m_pk, res_f.tutup.tau_m_pk);
    out.I_a_pk = out.tau_m_pk / p.K_t;
    out.SF_motor = p.tau_m_maks / out.tau_m_pk;
    out.P_m_pk_buka = res_f.buka.P_m_pk;
    out.P_m_pk_siklus = max(res_f.buka.P_m_pk, res_f.tutup.P_m_pk);
    out.E_m_siklus = res_f.buka.E_m_pos + res_f.tutup.E_m_pos;
    out.W_gesek_siklus = res_f.buka.W_gesek + res_f.tutup.W_gesek;
    out.E_poros_pos_siklus = res_f.buka.E_poros_pos + res_f.tutup.E_poros_pos;
    out.residu_E_max = max(res_f.buka.residu_E, res_f.tutup.residu_E);
end

function [err_theta, err_omega] = verifikasi_ode45(p)
    prop = hitung_properti_massa(p);
    T = p.T;
    th_f = p.theta_f;
    I_tot = prop.I_tot;
    M1_net = prop.M1_net;

    ode_fun = @(t_s, y) dinamika_maju_rhs(t_s, y, T, th_f, I_tot, M1_net, p.g, p.tau_f0, p.b_visc);
    t_eval = linspace(0.0, T, 4001);
    opts = odeset('RelTol', 1e-9, 'AbsTol', 1e-11);
    [~, Y] = ode45(ode_fun, t_eval, [0.0; 0.0], opts);

    [th_ref, om_ref, ~] = profil_kinematika(t_eval', T, th_f, 'quintic', false);
    err_theta = max(abs(Y(:, 1) - th_ref));
    err_omega = max(abs(Y(:, 2) - om_ref));
end

function dydt = dinamika_maju_rhs(t_s, y, T, th_f, I_tot, M1_net, g_val, tau_f0, b_visc)
    s = t_s / T;
    th_a = th_f * (10.0 * s^3 - 15.0 * s^4 + 6.0 * s^5);
    om_a = th_f * (30.0 * s^2 - 60.0 * s^3 + 30.0 * s^4) / T;
    al_a = th_f * (60.0 * s - 180.0 * s^2 + 120.0 * s^3) / (T^2);

    if (t_s > 0.0) && (t_s < T)
        sgn_a = 1.0;
    else
        sgn_a = 0.0;
    end
    tau_in = I_tot * al_a + M1_net * g_val * cos(th_a) + tau_f0 * sgn_a + b_visc * om_a;

    th = y(1);
    om = y(2);
    if (om > 0.0) || ((t_s > 0.0) && (t_s < T))
        sgn_cur = 1.0;
    else
        sgn_cur = 0.0;
    end
    al = (tau_in - M1_net * g_val * cos(th) - tau_f0 * sgn_cur - b_visc * om) / I_tot;
    dydt = [om; al];
end

function tk = cari_T_kritis(p_nom, rb_val, n_iter)
    p_base = p_nom;
    p_base.r_b = rb_val;
    prop_b = hitung_properti_massa(p_base);
    mb_opt = prop_b.M1_0 / rb_val;

    lo = 0.20;
    hi = 2.00;
    for it = 1:n_iter
        mid = 0.5 * (lo + hi);
        p0 = p_base; p0.m_b = 0.0;    p0.T = mid;
        p1 = p_base; p1.m_b = mb_opt; p1.T = mid;
        r0 = simulasi_siklus(p0, 'quintic', 2001);
        r1 = simulasi_siklus(p1, 'quintic', 2001);
        if (r1.tau_pk_siklus - r0.tau_pk_siklus) > 0.0
            lo = mid;
        else
            hi = mid;
        end
    end
    tk = 0.5 * (lo + hi);
end

function [nom, err_tot] = hitung_rambatan_ralat(p_nom, ralat_p, keys_aktif)
    r_nom = simulasi_siklus(p_nom, 'quintic', 2001);
    nom = ekstrak_metrik(r_nom);
    metrik_names = fieldnames(nom);
    err_tot = struct();

    for im = 1:length(metrik_names)
        mn = metrik_names{im};
        sum_sq = 0.0;
        for ik = 1:length(keys_aktif)
            k = keys_aktif{ik};
            dx = ralat_p.(k);
            p_plus = p_nom;  p_plus.(k) = p_nom.(k) + dx;
            p_minus = p_nom; p_minus.(k) = p_nom.(k) - dx;
            f_plus = ekstrak_metrik(simulasi_siklus(p_plus, 'quintic', 2001)).(mn);
            f_minus = ekstrak_metrik(simulasi_siklus(p_minus, 'quintic', 2001)).(mn);
            dy_k = 0.5 * (f_plus - f_minus);
            sum_sq = sum_sq + dy_k^2;
        end
        err_tot.(mn) = sqrt(sum_sq);
    end
end

function m = ekstrak_metrik(r)
    m.I_tot = r.prop.I_tot;
    m.tau_pk_buka = r.tau_pk_buka;
    m.P_m_pk_buka = r.P_m_pk_buka;
    m.E_m_siklus = r.E_m_siklus;
end

function buat_grafik_matlab(p_nom, daya_g4, tk_040)
    % --- GAMBAR 2: RESPONS MASSA PENYEIMBANG ---
    mb_grid = unique(sort([linspace(0.0, 32.0, 65), 0.0, 6.125, 12.25, 18.375, 24.5, 30.625]));
    n_mb = length(mb_grid);
    tau_o = zeros(1, n_mb); tau_c = zeros(1, n_mb);
    Pm_arr = zeros(1, n_mb); Fb_arr = zeros(1, n_mb);
    for i = 1:n_mb
        pc = p_nom; pc.m_b = mb_grid(i);
        r = simulasi_siklus(pc, 'quintic', 1001);
        tau_o(i) = r.tau_pk_buka;
        tau_c(i) = r.tau_pk_tutup;
        Pm_arr(i) = r.P_m_pk_siklus;
        Fb_arr(i) = r.prop.F_bantalan;
    end
    r_k1 = simulasi_siklus(p_nom, 'quintic', 4001);

    f2 = figure('Visible', 'off', 'Color', 'w', 'Units', 'inches', 'Position', [1, 1, 3.6, 4.0]);
    subplot(2, 1, 1); hold on; box off;
    plot(mb_grid, tau_o, '-', 'Color', [0 0 0], 'LineWidth', 1.3, 'DisplayName', 'Buka');
    plot(mb_grid, tau_c, '--', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.2, 'DisplayName', 'Tutup');
    plot([24.5 24.5], [0 145], ':', 'Color', [0.55 0.55 0.55], 'LineWidth', 0.8, 'HandleVisibility', 'off');
    plot(24.5, r_k1.tau_pk_buka, 'o', 'MarkerFaceColor', [0 0 0], 'MarkerEdgeColor', [0 0 0], 'MarkerSize', 4.5, 'HandleVisibility', 'off');
    text(25.2, 54, '\kappa = 1', 'FontName', 'Times New Roman', 'FontSize', 8);
    ylabel('\tau_{pk} (N\cdotm)', 'FontName', 'Times New Roman', 'FontSize', 8.5);
    xlim([0 32]); ylim([0 145]); grid on;
    legend('Location', 'northeast', 'FontName', 'Times New Roman', 'FontSize', 7.5);
    set(gca, 'FontName', 'Times New Roman', 'FontSize', 8, 'GridLineStyle', ':');

    subplot(2, 1, 2); box off;
    yyaxis left;
    plot(mb_grid, Pm_arr, '-', 'Color', [0 0 0], 'LineWidth', 1.3); hold on;
    plot(24.5, r_k1.P_m_pk_siklus, 'o', 'MarkerFaceColor', [0 0 0], 'MarkerEdgeColor', [0 0 0], 'MarkerSize', 4.5);
    ylabel('P_{m,pk} (W)', 'FontName', 'Times New Roman', 'FontSize', 8.5, 'Color', [0 0 0]);
    ylim([0 130]); set(gca, 'YColor', [0 0 0]);

    yyaxis right;
    plot(mb_grid, Fb_arr, '-.', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.2);
    ylabel('F_{bantalan} (N)', 'FontName', 'Times New Roman', 'FontSize', 8.5, 'Color', [0.3 0.3 0.3]);
    ylim([0 420]); set(gca, 'YColor', [0.3 0.3 0.3]);

    xlabel('m_b (kg)', 'FontName', 'Times New Roman', 'FontSize', 8.5);
    xlim([0 32]); grid on;
    set(gca, 'FontName', 'Times New Roman', 'FontSize', 8, 'GridLineStyle', ':');
    print(f2, 'fig2_massa_respons_matlab.png', '-dpng', '-r300');
    close(f2);

    % --- GAMBAR 3: REDUKSI TORSI VS WAKTU GERAK T ---
    T_grid = linspace(0.50, 6.0, 90);
    M1_0 = hitung_properti_massa(p_nom).M1_0;
    rb_cfgs = [0.20, 0.40, 0.55];
    ls_cfgs = {'-', '--', ':'};
    col_cfgs = {[0 0 0], [0.3 0.3 0.3], [0 0 0]};
    lbl_cfgs = {'r_b = 0,20 m', 'r_b = 0,40 m', 'r_b = 0,55 m'};

    f3 = figure('Visible', 'off', 'Color', 'w', 'Units', 'inches', 'Position', [1, 1, 3.6, 2.5]);
    hold on; box off;
    fill([0.5 6.0 6.0 0.5], [-18 -18 0 0], [0.92 0.92 0.92], 'EdgeColor', 'none', 'HandleVisibility', 'off');
    plot([0.5 6.0], [0 0], '-', 'Color', [0 0 0], 'LineWidth', 0.8, 'HandleVisibility', 'off');
    for c = 1:3
        rb_v = rb_cfgs(c);
        mb_opt = M1_0 / rb_v;
        red_arr = zeros(1, length(T_grid));
        for it = 1:length(T_grid)
            p_a = p_nom; p_a.m_b = 0.0;    p_a.r_b = rb_v; p_a.T = T_grid(it);
            p_b = p_nom; p_b.m_b = mb_opt; p_b.r_b = rb_v; p_b.T = T_grid(it);
            r0 = simulasi_siklus(p_a, 'quintic', 801).tau_pk_siklus;
            r1 = simulasi_siklus(p_b, 'quintic', 801).tau_pk_siklus;
            red_arr(it) = (r0 - r1) / r0 * 100.0;
        end
        plot(T_grid, red_arr, ls_cfgs{c}, 'Color', col_cfgs{c}, 'LineWidth', 1.25, 'DisplayName', lbl_cfgs{c});
    end
    plot(tk_040, 0.0, 'o', 'MarkerFaceColor', [0 0 0], 'MarkerEdgeColor', [0 0 0], 'MarkerSize', 4.5, 'HandleVisibility', 'off');
    text(0.85, -10.5, sprintf('T_{kritis} = %.3f s', tk_040), 'FontName', 'Times New Roman', 'FontSize', 7.5);
    xlabel('T (s)', 'FontName', 'Times New Roman', 'FontSize', 8.5);
    ylabel('Reduksi torsi puncak (%)', 'FontName', 'Times New Roman', 'FontSize', 8.5);
    xlim([0.5 6.0]); ylim([-18 98]); grid on;
    legend('Location', 'southeast', 'FontName', 'Times New Roman', 'FontSize', 7.5);
    set(gca, 'FontName', 'Times New Roman', 'FontSize', 8, 'GridLineStyle', ':');
    print(f3, 'fig3_waktu_kritis_matlab.png', '-dpng', '-r300');
    close(f3);

    % --- GAMBAR 4: (a) PROFIL TORSI 1 SIKLUS & (b) DAYA PUNCAK PROFIL/GEARBOX ---
    p_k0 = p_nom; p_k0.m_b = 0.0;
    rk0 = simulasi_siklus(p_k0, 'quintic', 1001);
    rk1 = simulasi_siklus(p_nom, 'quintic', 1001);
    t_sik = [rk0.buka.t, rk0.tutup.t + p_nom.T];
    tau_k0 = [rk0.buka.tau_akt, rk0.tutup.tau_akt];
    tau_k1 = [rk1.buka.tau_akt, rk1.tutup.tau_akt];

    f4 = figure('Visible', 'off', 'Color', 'w', 'Units', 'inches', 'Position', [1, 1, 3.6, 3.8]);
    subplot(2, 1, 1); hold on; box off;
    plot(t_sik, tau_k0, '--', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.15, 'DisplayName', '\kappa = 0');
    plot(t_sik, tau_k1, '-', 'Color', [0 0 0], 'LineWidth', 1.25, 'DisplayName', '\kappa = 1');
    plot([3 3], [-50 145], ':', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
    xlabel('t (s)', 'FontName', 'Times New Roman', 'FontSize', 8.5);
    ylabel('\tau_{akt} (N\cdotm)', 'FontName', 'Times New Roman', 'FontSize', 8.5);
    xlim([0 6]); ylim([-50 145]); grid on;
    legend('Location', 'north', 'Orientation', 'horizontal', 'FontName', 'Times New Roman', 'FontSize', 7.5);
    set(gca, 'FontName', 'Times New Roman', 'FontSize', 8, 'GridLineStyle', ':');

    subplot(2, 1, 2); box off;
    bar(daya_g4, 0.52, 'FaceColor', [0.45 0.45 0.45], 'EdgeColor', [0 0 0]);
    set(gca, 'XTick', 1:4, 'XTickLabel', {'Quintic (Plan.)', 'Trap. (Plan.)', 'Segit. (Plan.)', 'Quintic (Worm)'});
    ylabel('P_{m,pk} (W)', 'FontName', 'Times New Roman', 'FontSize', 8.5);
    ylim([0 46]); grid on;
    set(gca, 'FontName', 'Times New Roman', 'FontSize', 7.5, 'GridLineStyle', ':');
    print(f4, 'fig4_torsi_profil_matlab.png', '-dpng', '-r300');
    close(f4);
end
