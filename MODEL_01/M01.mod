%  =========================================================================
%   File        : M01.mod
%   Proyek      : Tesis MSc - Regional Economic Linkages and the Macroeconomic Effects of Large Natural Disasters
%   Penulis     : Andreas Syaloom Kurniawan
%   Versi       : 0.1
%   Dibuat      : 21 Oktober 2026
%   Diperbarui  : 21 Oktober 2026
%  =========================================================================
%   Environment : MATLAB R2025a, Dynare 7.2
%   Depends on  : ../param_common.mod  (@#include; blok A saja, KAPPUB tidak didefinisikan)
%   Dependents  : run_M01.m : dynare M01 -DDCASE=50 / 70 noclearall nograph
%                             (lalu DCASE = 29, 31, 69, 71 untuk semi-elastisitas)
%   Output      : output/mat/model01_results_D{DCASE}.mat  (IRF, REC, SSV, vnames, labels, thr,
%                                                           CEV, WA, Wss, theta, zP, KY, chi0)
%                 ringkasan kalibrasi, tabel dampak/pemulihan, CEV di command window
%                 file kerja Dynare (+M01/, M01/, M01.log)
%  =========================================================================
%   Deskripsi   : Model 01 - RBC dengan bencana
%                 - satu wilayah, rumah tangga representatif
%                 - kerusakan kapital (zP) saat bencana
%                 - wedge produktivitas chi0 = 1 - zP dengan pemulihan AR(1)
%                 - perfect foresight, bencana tidak diantisipasi di t = 1
%                 - tabel dampak & horizon pemulihan, welfare & CEV, simpan .mat
%   Cara jalan  : run_M01.m  (menjalankan theta = 50% dan 70%, tabel + grafik)
%                 atau satu skenario: dynare M01 [-DDCASE=50]   (DCASE = theta dalam persen)
%   Macro       : DCASE  = theta (%), default 70  (default di param_common.mod)
%  -------------------------------------------------------------------------
%   Skenario    : theta = kerusakan aset / GRDP tahunan wilayah terdampak.
%                 zP   = theta / (K/Y tahunan) = theta*4*rK/alpha
%                 chi0 = 1 - zP  (Gourio 2012; Fernandez-Villaverde & Levintal 2018)
%   Riwayat     : dulu M01a.mod; menggantikan M01.mod lama
%                 (chi0 = 0,85 tetap), yang sudah dihapus
%  =========================================================================

var C L K Ktil Y w rK I chi gap U W;
varexo e_z e_chi;

%  --- parameter bersama: beta sigma nu deltaP alpha Lbar rhochi theta -----
%   (nilai di ../param_common.mod; default DCASE = 70 juga di sana)
@#include "../param_common.mod"

parameters A phi chi0 zP Wss;

%  --- parameter bencana -----------------------------------------------------
zP     = theta*4*(1/beta-1+deltaP)/alpha;    % fraksi kapital yang hancur
chi0   = 1 - zP;                            % wedge = proporsi kapital yang tersisa

%  --- parameter terkalibrasi dari steady state (Y = 1, L = Lbar) ----------
A   = 1/((alpha/(1/beta-1+deltaP))^alpha * Lbar^(1-alpha));
phi = ((1-alpha)/Lbar) * (1-deltaP*alpha/(1/beta-1+deltaP))^(-sigma) / Lbar^nu;
Wss = ( (1-deltaP*alpha/(1/beta-1+deltaP))^(1-sigma)/(1-sigma)
        - phi*Lbar^(1+nu)/(1+nu) ) / (1-beta);

%  =========================================================================
%   Model
%  =========================================================================
model;

  % --- Rumah tangga
  phi*L^nu   = w*C^(-sigma);                                           // FOC tenaga kerja
  C^(-sigma) = beta*C(+1)^(-sigma)*(1 - e_z(+1))*(rK(+1) + 1 - deltaP); // Euler
  C + K      = Y + (1-deltaP)*Ktil;                                     // anggaran

  % --- Bencana: kapital rusak dan wedge produktivitas
  Ktil = K(-1)*(1 - e_z);                                 // kapital tersedia
  chi  = 1 - gap;
  gap  = rhochi*gap(-1) + e_chi;

  % --- Perusahaan
  Y  = A*Ktil^alpha*(chi*L)^(1-alpha);
  w  = (1-alpha)*Y/L;
  rK = alpha*Y/Ktil;
  I  = K - (1-deltaP)*Ktil;

  % --- Kesejahteraan
  U = C^(1-sigma)/(1-sigma) - phi*L^(1+nu)/(1+nu);
  W = U + beta*W(+1);

end;

%  =========================================================================
%   Steady state
%  =========================================================================
steady_state_model;

  rK   = 1/beta - 1 + deltaP;
  Y    = 1;
  L    = Lbar;
  K    = alpha*Y/rK;
  Ktil = K;
  I    = deltaP*K;
  C    = Y - I;
  w    = (1-alpha)*Y/L;
  chi  = 1;
  gap  = 0;
  U    = C^(1-sigma)/(1-sigma) - phi*L^(1+nu)/(1+nu);
  W    = U/(1-beta);

end;

steady;
check;

%  =========================================================================
%   Bencana pada t = 1 (tidak diantisipasi sebelumnya)
%  =========================================================================
shocks;
  var e_z;   periods 1; values (zP);
  var e_chi; periods 1; values (1-chi0);
end;

perfect_foresight_setup(periods=800);
perfect_foresight_solver;

%  =========================================================================
%   Pasca-pemrosesan: IRF, horizon pemulihan, welfare & CEV
%   (grafik gabungan dibuat di run_M01.m)
%  =========================================================================

if ~oo_.deterministic_simulation.status
    error('Perfect foresight solver gagal konvergen (theta = %d%%).', @{DCASE});
end

H    = 800;
ss_  = oo_.steady_state;
sim_ = oo_.endo_simul(:, 2:H+1);          // kolom 1 = t = 0 (steady state)
ix   = @(n) find(strcmp(M_.endo_names, n));
dev  = @(n) 100*(sim_(ix(n),:)'/ss_(ix(n)) - 1);

%  --- Cek: jalur sudah kembali ke SS sebelum terminal condition ------------
tail = max(abs(sim_(1:M_.orig_endo_nbr, end-49:end) - ss_(1:M_.orig_endo_nbr)), [], 'all');
if tail > 1e-6
    warning('Belum konvergen di 50 kuartal terakhir (maks. deviasi = %.2e). Perpanjang H.', tail);
end

vnames = {'Y','C','L','Ktil','I','w','rK','chi'};
labels = {'Output Y','Consumption C','Labor L','Private capital K^P', ...
          'Private investment I^P','Real wage w','Rental return r^K', ...
          'Productivity wedge \chi'};

%  --- Ringkasan kalibrasi skenario -------------------------------------------
KY = ss_(ix('K'))/4;                      // K/Y tahunan
fprintf('\nModel 01 - skenario theta = %d%% GRDP\n', @{DCASE});
fprintf('K/Y tahunan = %.3f, I/Y = %.3f, zP = %.4f, chi0 = %.3f\n', ...
        KY, ss_(ix('I')), zP, chi0);

%  --- Tabel dampak dan horizon pemulihan -----------------------------------
%   Recovery = kuartal pertama sejak deviasi menetap di dalam band +/- thr
%   (terakhir keluar band), bukan pertama kali menyentuh band.
thr = 1;                                  // ambang pemulihan: 1 persen
fprintf('%-26s %10s %10s %8s %8s\n','Variabel','SS','Impact%','Rec(q)','Rec(y)');
IRF = zeros(H, numel(vnames));
REC = zeros(1, numel(vnames));
for k = 1:numel(vnames)
    d = dev(vnames{k});  IRF(:,k) = d;
    out = find(abs(d) >= thr, 1, 'last');
    if isempty(out),  q = 0;              // tidak pernah keluar band
    elseif out == H,  q = NaN;            // tidak pulih dalam H kuartal
    else,             q = out;
    end
    REC(k) = q;
    fprintf('%-26s %10.4f %10.4f %8g %8.2f\n', labels{k}, ...
            ss_(ix(vnames{k})), d(1), q, q/4);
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
save(fullfile('output','mat','model01_results_D@{DCASE}.mat'), 'IRF', 'REC', 'SSV', 'vnames', 'labels', ...
     'thr', 'CEV', 'WA', 'Wss', 'theta', 'zP', 'KY', 'chi0');
