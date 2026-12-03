%  =========================================================================
%   File        : calib_phi_M04b.m  (dulu MODEL_04c/calib_phi_M04.m)
%   Proyek      : Tesis MSc - Regional Economic Linkages and the Macroeconomic Effects of Large Natural Disasters
%   Penulis     : Andreas Syaloom Kurniawan
%   Versi       : 0.1
%   Dibuat      : 21 Oktober 2026
%   Diperbarui  : 21 Oktober 2026
%  =========================================================================
%   Environment : MATLAB R2025a, Dynare 7.2
%   Depends on  : M04b.mod  (M_ dari Dynare: sigma, nu, Lbar, lambar, aLd, aLnd,
%                            Qdbar, Qndbar, Cdbar, Cndbar dibaca dari M_.params)
%                 fzero  (MATLAB)
%   Dependents  : MODEL_04b/M04b.mod, lewat M_ = calib_phi_M04b(M_);
%                   (di blok kalibrasi, sebelum model;)
%                 (MODEL_04a/calib_phi_M04a.m adalah salinan kembar untuk M04a.mod:
%                  isi fungsi identik, hanya nama file & fungsi yang berbeda)
%   Output      : M_ dengan M_.params untuk phi_d dan phi_nd sudah terisi (tidak menulis file)
%                 ringkasan kalibrasi per wilayah (phi, L_n, L_m, C_n/C, C_m/C) di command window
%  =========================================================================
%   Deskripsi   : Kalibrasi numerik bobot disutilitas kerja phi_j untuk Model 04a (04a1/04a2) dan 04b
%                 - dipanggil dari M04b.mod
%                 - phi_j dipilih agar (1-lambar) L_n + lambar L_m = Lbar di tiap wilayah
%                 - input (aLd, aLnd, Qdbar, Qndbar, Cdbar, Cndbar) dibaca dari M_.params
%                 - otomatis memuat alpha_d, alpha_nd dan xi (04a1 maupun 04a2)
%                 - diselesaikan dengan fzero dalam log(L_m), akar unik
%  -------------------------------------------------------------------------
%   Sistem steady state per wilayah (w, C agregat, Lbar diketahui):
%     HtM       : phi L_m^(nu+sigma) = w^(1-sigma),   C_m = w L_m
%     agregasi  : (1-lam) L_n + lam L_m = Lbar
%                 (1-lam) C_n + lam C_m = C
%     Ricardian : phi L_n^nu = w C_n^(-sigma)
%   Disubstitusikan ke satu persamaan dalam x = log(L_m), diselesaikan
%   dengan fzero. Residual turun monoton dalam L_m, sehingga akarnya unik.
%  =========================================================================

%  --- calib_phi_M04b -------------------------------------------------------
%   Fungsi utama: isi M_.params phi_d dan phi_nd lewat fzero dalam log(L_m)
%   agar jam kerja agregat steady state = Lbar di tiap wilayah.
function M_ = calib_phi_M04b(M_)

par   = @(n) M_.params(strcmp(M_.param_names, n));
sigma = par('sigma');  nu = par('nu');  Lbar = par('Lbar');  lam = par('lambar');

regs = {'d',  par('aLd')*par('Qdbar')/Lbar,   par('Cdbar');
        'nd', par('aLnd')*par('Qndbar')/Lbar, par('Cndbar')};

for r = 1:size(regs,1)
    w = regs{r,2};  C = regs{r,3};
    Lm_max = Lbar/lam;                          % batas atas agar L_n > 0
    res = @(x) resid_phi(exp(x), w, C, Lbar, lam, sigma, nu);
    x   = fzero(res, [log(1e-6*Lbar), log((1 - 1e-9)*Lm_max)]);
    Lm  = exp(x);
    phi = w^(1-sigma)/Lm^(nu+sigma);
    M_.params(strcmp(M_.param_names, ['phi_' regs{r,1}])) = phi;

    Ln = (Lbar - lam*Lm)/(1-lam);
    Cn = (C - lam*w*Lm)/(1-lam);
    fprintf('calib_phi_M04b [%2s]: phi = %.6g | L_n = %.4f, L_m = %.4f | C_n/C = %.3f, C_m/C = %.3f\n', ...
            regs{r,1}, phi, Ln, Lm, Cn/C, w*Lm/C);
    if Cn <= 0
        error('calib_phi_M04b: C_n <= 0 di wilayah %s.', regs{r,1});
    end
end
end

%  --- resid_phi -----------------------------------------------------------
%   Residual FOC kerja Ricardian (dalam log) untuk tebakan L_m; dipakai fzero.
%   Mengembalikan -1e3 bila L_n atau C_n <= 0 (di luar domain).
function f = resid_phi(Lm, w, C, Lbar, lam, sigma, nu)
% Residual FOC kerja Ricardian (dalam log agar skala wilayah tidak berpengaruh)
phi = w^(1-sigma)/Lm^(nu+sigma);
Ln  = (Lbar - lam*Lm)/(1-lam);
Cn  = (C - lam*w*Lm)/(1-lam);
if Ln <= 0 || Cn <= 0
    f = -1e3;                                    % di luar domain: residual negatif
    return
end
f = log(phi) + nu*log(Ln) - log(w) + sigma*log(Cn);
end
