%  =========================================================================
%   File        : M02.mod
%   Proyek      : Tesis MSc - Regional Economic Linkages and the Macroeconomic Effects of Large Natural Disasters
%   Penulis     : Andreas Syaloom Kurniawan
%   Versi       : 0.1
%   Dibuat      : 21 Oktober 2026
%   Diperbarui  : 21 Oktober 2026
%  =========================================================================
%   Environment : MATLAB R2025a, Dynare 7.2
%   Depends on  : ../param_common.mod  (@#define KAPPUB = 1 lalu @#include; blok A + B)
%   Dependents  : run_M02.m : dynare M02 -DDCASE=50 / 70 noclearall nograph
%                             (lalu DCASE = 29, 31, 69, 71 untuk semi-elastisitas)
%   Output      : output/mat/model02_results_D{DCASE}_S{SHP}_R{PHIREC}.mat  (IRF, REC, SSV, vnames,
%                   labels, thr, CEV, WA, Wss, theta, zP, zG, zbar, KY, KGY, chi0)
%                 ringkasan kalibrasi, tabel dampak/pemulihan, CEV di command window
%                 file kerja Dynare (+M02/, M02/, M02.log)
%  =========================================================================
%   Deskripsi   : Model 02 - satu wilayah dengan kapital publik
%                 - rumah tangga representatif
%                 - kapital privat & publik digabung CES
%                 - kerusakan dibagi ke K^P dan K^G (macro SHP)
%                 - pemerintah: belanja rutin, konsumsi pemerintah, rekonstruksi (macro PHIREC)
%                 - pajak lump-sum, anggaran berimbang
%                 - perfect foresight, bencana tidak diantisipasi di t = 1
%                 - tabel dampak & horizon pemulihan, welfare & CEV, simpan .mat
%   Cara jalan  : run_M02.m  (theta = 50% dan 70%, tabel + grafik)
%                 atau satu skenario: dynare M02 [-DDCASE=50]
%                 dekomposisi       : run_M02_decomp.m  (tidak ada di folder ini)
%   Macro       : (default ketiganya di param_common.mod)
%                 DCASE  = theta (%), default 70
%                 SHP    = porsi kerusakan privat (%), default 78
%                          (100 = seluruh kerusakan jatuh ke K^P, zG = 0)
%                 PHIREC = kecepatan rekonstruksi (%), default 10
%                          (0 = tanpa rekonstruksi; K^G pulih lewat Greg)
%  -------------------------------------------------------------------------
%   Skenario    : theta = kerusakan aset / PDRB tahunan (Bappenas 2005)
%                 zP = 0,78*theta*4*Y/KP_ss   (kerusakan privat, Eq. destruction_calib)
%                 zG = 0,22*theta*4*Y/KG_ss   (kerusakan publik)
%                 chi0 = 1 - zbar, zbar = rata-rata zP dan zG tertimbang stok
%                        = theta*4*Y/(KP_ss + KG_ss)  (Gourio 2012; FV-L 2018)
%   Perubahan dari M01:
%     - kapital dibagi K^P (rumah tangga) dan K^G (pemerintah), digabung CES
%     - laba perusahaan = sewa infrastruktur publik, dibayar ke rumah tangga
%     - pemerintah: G = Greg + Gc + Grec, dibiayai pajak lump-sum T = G
%  =========================================================================

var C L KP KPtil KG KGtil K Y w rK sPt Pi IP Grec G T chi gap U W;
varexo e_zP e_zG e_chi;

%  --- parameter bersama (../param_common.mod) --------------------------------
%   A: beta sigma nu deltaP alpha Lbar rhochi theta
%   B: deltaG eG rhoK xG phirec shareP
@#define KAPPUB = 1
@#include "../param_common.mod"

parameters gcY sPbar KPbar KGbar omegaK Kbar A phi
           Greg Gc zP zG zbar chi0 Wss;

%  --- pemerintah (khusus M02) ---------------------------------------------------
gcY    = 0.095;     % konsumsi pemerintah / output (cek angka BPS 2016)

%  --- steady state terkalibrasi (Y = 1, L = Lbar) ----------------------------
sPbar  = 1 - eG/alpha;                                  % pangsa K^P dalam komposit
KPbar  = alpha*sPbar/(1/beta-1+deltaP);                 % dari FOC kapital privat
KGbar  = xG/deltaG;                                     % Greg = deltaG*KG = xG*Y
omegaK = (sPbar/(1-sPbar)*(KGbar/KPbar)^rhoK) / (1 + sPbar/(1-sPbar)*(KGbar/KPbar)^rhoK);
Kbar   = (omegaK*KPbar^rhoK + (1-omegaK)*KGbar^rhoK)^(1/rhoK);
A      = 1/(Kbar^alpha * Lbar^(1-alpha));
Greg   = deltaG*KGbar;
Gc     = gcY;
phi    = ((1-alpha)/Lbar) * (1 - deltaP*KPbar - Greg - Gc)^(-sigma) / Lbar^nu;
Wss    = ( (1 - deltaP*KPbar - Greg - Gc)^(1-sigma)/(1-sigma)
           - phi*Lbar^(1+nu)/(1+nu) ) / (1-beta);

%  --- besaran guncangan -------------------------------------------------------
zP     = shareP*theta*4/KPbar;              % fraksi kapital privat yang hancur
zG     = (1-shareP)*theta*4/KGbar;          % fraksi kapital publik yang hancur
zbar   = (zP*KPbar + zG*KGbar)/(KPbar + KGbar);  % fraksi seluruh kapital yang hancur
                                            % (= theta*4/(KPbar+KGbar), tidak bergantung shareP)
chi0   = 1 - zbar;                          % wedge = proporsi seluruh kapital yang tersisa

%  =========================================================================
%   Model
%  =========================================================================
model;

  % --- Rumah tangga (representatif, tidak meminjam)
  phi*L^nu   = w*C^(-sigma);                                              // FOC tenaga kerja
  C^(-sigma) = beta*C(+1)^(-sigma)*(1 - e_zP(+1))*(rK(+1) + 1 - deltaP);  // Euler
  C + KP     = w*L + rK*KPtil + (1-deltaP)*KPtil + Pi - T;                // anggaran

  % --- Kapital: kerusakan, akumulasi, komposit
  KPtil = KP(-1)*(1 - e_zP);
  KGtil = KG(-1)*(1 - e_zG);
  KG    = (1-deltaG)*KGtil + Greg + Grec;
  K     = (omegaK*KPtil^rhoK + (1-omegaK)*KGtil^rhoK)^(1/rhoK);
  IP    = KP - (1-deltaP)*KPtil;

  % --- Wedge produktivitas
  chi = 1 - gap;
  gap = rhochi*gap(-1) + e_chi;

  % --- Perusahaan
  Y   = A*K^alpha*(chi*L)^(1-alpha);
  sPt = omegaK*(KPtil/K)^rhoK;                        // pangsa K^P dalam komposit
  w   = (1-alpha)*Y/L;
  rK  = alpha*sPt*Y/KPtil;
  Pi  = alpha*(1-sPt)*Y;                              // sewa infrastruktur publik

  % --- Pemerintah (anggaran berimbang)
  Grec = phirec*(KGbar - KGtil);                      // max(.,0) tidak pernah mengikat
  G    = Greg + Gc + Grec;
  T    = G;

  % --- Kesejahteraan
  U = C^(1-sigma)/(1-sigma) - phi*L^(1+nu)/(1+nu);
  W = U + beta*W(+1);

end;

%  =========================================================================
%   Steady state
%  =========================================================================
steady_state_model;

  rK    = 1/beta - 1 + deltaP;
  Y     = 1;
  L     = Lbar;
  KP    = KPbar;
  KPtil = KPbar;
  KG    = KGbar;
  KGtil = KGbar;
  K     = Kbar;
  sPt   = sPbar;
  IP    = deltaP*KPbar;
  Grec  = 0;
  G     = Greg + Gc;
  T     = G;
  C     = Y - IP - G;
  w     = (1-alpha)*Y/L;
  Pi    = alpha*(1-sPbar)*Y;
  chi   = 1;
  gap   = 0;
  U     = C^(1-sigma)/(1-sigma) - phi*L^(1+nu)/(1+nu);
  W     = U/(1-beta);

end;

steady;
check;

%  =========================================================================
%   Bencana pada t = 1 (tidak diantisipasi sebelumnya)
%  =========================================================================
shocks;
  var e_zP;  periods 1; values (zP);
  var e_zG;  periods 1; values (zG);
  var e_chi; periods 1; values (1-chi0);
end;

perfect_foresight_setup(periods=800);
perfect_foresight_solver;

%  =========================================================================
%   Pasca-pemrosesan: IRF, horizon pemulihan, welfare & CEV
%   (grafik gabungan dibuat di run_M02.m)
%  =========================================================================

if ~oo_.deterministic_simulation.status
    error('Perfect foresight solver gagal konvergen (theta = %d%%).', @{DCASE});
end

H    = 800;
ss_  = oo_.steady_state;
sim_ = oo_.endo_simul(:, 2:H+1);          // kolom 1 = t = 0 (steady state)
ix   = @(n) find(strcmp(M_.endo_names, n));
Yss  = ss_(ix('Y'));

%  --- Cek: jalur sudah kembali ke SS sebelum terminal condition ------------
tail = max(abs(sim_(1:M_.orig_endo_nbr, end-49:end) - ss_(1:M_.orig_endo_nbr)), [], 'all');
if tail > 1e-6
    warning('Belum konvergen di 50 kuartal terakhir (maks. deviasi = %.2e). Perpanjang H.', tail);
end

vnames = {'Y','C','L','KPtil','KGtil','IP','Grec','T','w','rK','chi'};
labels = {'Output Y','Consumption C','Labor L','Private capital K^P', ...
          'Public capital K^G','Private investment I^P', ...
          'Reconstruction G^{rec} (% Y_{ss})','Lump-sum tax T', ...
          'Real wage w','Rental return r^K','Productivity wedge \chi'};

%  --- Ringkasan kalibrasi skenario -------------------------------------------
KY  = KPbar/4;                            // K^P/Y tahunan
KGY = KGbar/4;                            // K^G/Y tahunan
fprintf('\nModel 02 - skenario theta = %d%% GRDP (shareP = %d%%, phirec = %d%%)\n', @{DCASE}, @{SHP}, @{PHIREC});
fprintf('K^P/Y = %.3f, K^G/Y = %.3f (tahunan), C/Y = %.3f, I^P/Y = %.3f, G/Y = %.3f\n', ...
        KY, KGY, ss_(ix('C')), ss_(ix('IP')), ss_(ix('G')));
fprintf('zP = %.4f, zG = %.4f, zbar = %.4f, chi0 = %.4f, omegaK = %.4f\n', zP, zG, zbar, chi0, omegaK);

%  --- Tabel dampak dan horizon pemulihan -----------------------------------
%   Deviasi dalam % dari SS; variabel dengan SS = 0 (Grec) dalam % dari Y_ss.
%   Recovery = kuartal pertama sejak deviasi menetap di dalam band +/- thr.
thr = 1;
fprintf('%-34s %10s %10s %8s %8s\n','Variabel','SS','Impact%','Rec(q)','Rec(y)');
IRF = zeros(H, numel(vnames));
REC = zeros(1, numel(vnames));
for k = 1:numel(vnames)
    x0 = ss_(ix(vnames{k}));
    if abs(x0) < 1e-12
        d = 100*(sim_(ix(vnames{k}),:)' - x0)/Yss;
    else
        d = 100*(sim_(ix(vnames{k}),:)'/x0 - 1);
    end
    IRF(:,k) = d;
    out = find(abs(d) >= thr, 1, 'last');
    if isempty(out),  q = 0;
    elseif out == H,  q = NaN;
    else,             q = out;
    end
    REC(k) = q;
    fprintf('%-34s %10.4f %10.4f %8g %8.2f\n', labels{k}, x0, d(1), q, q/4);
end

%  --- CEV (Persamaan cev_closed): benchmark = steady state -----------------
Css = ss_(ix('C'));  Lss = ss_(ix('L'));
VC  = Css^(1-sigma)/(1-sigma)/(1-beta);
VL  = phi*Lss^(1+nu)/(1+nu)/(1-beta);
WA  = sim_(ix('W'),1);
CEV = 100*(((WA + VL)/VC)^(1/(1-sigma)) - 1);
fprintf('Welfare SS = %.4f, pascabencana = %.4f, CEV = %.4f%%\n', Wss, WA, CEV);
fprintf('A = %.4f, phi = %.4f\n', A, phi);

%  --- Simpan hasil ---------------------------------------------------------
SSV = cellfun(@(n) ss_(ix(n)), vnames);
if ~isfolder(fullfile('output','mat')), mkdir(fullfile('output','mat')); end
save(fullfile('output','mat','model02_results_D@{DCASE}_S@{SHP}_R@{PHIREC}.mat'), 'IRF', 'REC', 'SSV', 'vnames', 'labels', ...
     'thr', 'CEV', 'WA', 'Wss', 'theta', 'zP', 'zG', 'zbar', 'KY', 'KGY', 'chi0');
