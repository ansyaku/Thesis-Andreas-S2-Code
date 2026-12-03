%  =========================================================================
%   File        : post_M03a.m  (dulu post_M03.m)
%   Proyek      : Tesis MSc - Regional Economic Linkages and the Macroeconomic Effects of Large Natural Disasters
%   Penulis     : Andreas Syaloom Kurniawan
%   Versi       : 0.1
%   Dibuat      : 21 Oktober 2026
%   Diperbarui  : 21 Oktober 2026
%  =========================================================================
%   Environment : MATLAB R2025a, Dynare 7.2
%   Depends on  : M03a.mod  (M_, oo_ dari Dynare: parameter dibaca dari M_.params, jalur
%                           simulasi dari oo_.endo_simul, steady state dari oo_.steady_state)
%   Dependents  : M03a.mod (baris terakhir), dipanggil sebagai
%                   post_M03a(M_, oo_, PROV, REGNAME, DCASE, SHP, PHIREC)
%                 scatter_linkage_M03a.m, scatter_linkage_M03a_nolabel.m,
%                 scatter_linkage_M03a_report.m mem-parse tabel yang dicetak fungsi ini
%                   (lewat evalc), jadi label baris & format fprintf jangan diubah sembarangan
%   Output      : output/mat/model03a_results_P{PROV}_D{DCASE}_S{SHP}_R{PHIREC}.mat
%                 cek IRIO, SS, Walras, konvergensi; tabel dampak/puncak/pemulihan; CEV
%                 per wilayah di command window
%  =========================================================================
%   Deskripsi   : Pasca-pemrosesan Model 03a
%                 - cek konsistensi data IRIO
%                 - cek steady state & Walras
%                 - tabel dampak/puncak/pemulihan per wilayah dan nasional
%                 - CEV per wilayah
%                 - simpan .mat
%  =========================================================================

%  --- post_M03a ------------------------------------------------------------
%   Fungsi utama: pasca-pemrosesan satu run M03a (cek IRIO/SS/Walras, tabel
%   dampak/puncak/pemulihan, CEV per wilayah, simpan .mat).
function post_M03a(M_, oo_, PROV, REGNAME, DCASE, SHP, PHIREC)

H    = size(oo_.endo_simul, 2) - 2;            % jumlah periode simulasi
ss_  = oo_.steady_state;
sim_ = oo_.endo_simul(:, 2:H+1);               % kolom 1 = t = 0 (steady state)
ix   = @(n) find(strcmp(M_.endo_names, n));
par  = @(n) M_.params(strcmp(M_.param_names, n));

beta = par('beta');  sigma = par('sigma');  nu = par('nu');  Lbar = par('Lbar');

%  --- Cek 0: konsistensi data IRIO di param_IRIO.mod -------------------------
%   VA dari identitas (output bruto - input antara) vs VA yang diisi
VAd_id  = par('FDdd') + par('FDdnd') + par('XMdnd') - par('XMndd');
VAnd_id = par('FDndd') + par('FDndnd') + par('XMndd') - par('XMdnd');
gapIRIO = max(abs([VAd_id/par('VAd0') - 1, VAnd_id/par('VAnd0') - 1]));
fprintf('\nCek IRIO (%s, PROV = %d): selisih relatif VA identitas vs isian = %.2e\n', ...
        REGNAME, PROV, gapIRIO);
if gapIRIO > 1e-4
    warning('Data IRIO %s tidak konsisten (selisih %.2e): periksa ../param_IRIO.mod.', REGNAME, gapIRIO);
end

%  --- Cek 1: steady state mereproduksi IRIO ----------------------------------
fprintf('Cek SS: F_nd->d model = %.6f, IRIO = %.6f\n', ...
        ss_(ix('F_ndd')), par('muFndd')*par('Qndbar'));

%  --- Cek 2: Walras dan konvergensi ------------------------------------------
walras = max(abs(sim_(ix('wres'),:)));
fprintf('Cek Walras: maks |wres| sepanjang jalur = %.2e\n', walras);
n0   = M_.orig_endo_nbr;
dev0 = sim_(1:n0, end-49:end) - ss_(1:n0);
tail = max(abs(dev0(:)));
if tail > 1e-6
    warning('Belum konvergen di 50 kuartal terakhir (maks. deviasi = %.2e). Perpanjang H.', tail);
end

%  --- Variabel yang dilaporkan -----------------------------------------------
%   kolom 3: basis untuk variabel ber-SS nol ('' = deviasi % dari SS sendiri)
rep = {
  'VA_d',    'Value added VA_d',                     ''
  'C_d',     'Consumption C_d',                      ''
  'L_d',     'Labor L_d',                            ''
  'KPtil_d', 'Private capital K^P_d',                ''
  'KGtil_d', 'Public capital K^G_d',                 ''
  'IP_d',    'Private investment I^P_d',             ''
  'Grec_d',  'Reconstruction G^{rec}_d (% VA_d)',    'VA_d'
  'T_d',     'Tax paid by d, T_d',                   ''
  'w_d',     'Real wage w_d',                        ''
  'rK_d',    'Rental return r^K_d',                  ''
  'chi_d',   'Productivity wedge \chi_d',            ''
  'F_ndd',   'Shipments nd \rightarrow d',           ''
  'F_dnd',   'Shipments d \rightarrow nd',           ''   % = %dev Q_d: X^M_{d->nd} & F_{d->nd} proporsional thd Q_d
  'VA_nd',   'Value added VA_{nd}',                  ''
  'C_nd',    'Consumption C_{nd}',                   ''
  'L_nd',    'Labor L_{nd}',                         ''
  'IP_nd',   'Private investment I^P_{nd}',          ''
  'M_nd',    'Intermediate inputs M_{nd}',           ''
  'T_nd',    'Tax paid by nd, T_{nd}',               ''
  'Y',       'National value added Y',               ''
  'C',       'National consumption C',               ''};
vnames = rep(:,1)';
labels = rep(:,2)';

%  --- Ringkasan kalibrasi -----------------------------------------------------
fprintf('\nModel 03a - d = %s (PROV %d), theta = %d%% PDRB d (shareP = %d%%, phirec = %d%%)\n', ...
        REGNAME, PROV, DCASE, SHP, PHIREC);
fprintf('s_d = %.4f, aM_d = %.3f, aM_nd = %.3f, Gc_d/VA_d = %.3f\n', ...
        par('s_d'), par('aMd'), par('aMnd'), par('Gc_d')/par('VAdbar'));
fprintf('alpha_d = %.4f, alpha_nd = %.4f, omegaK_d = %.4f, omegaK_nd = %.4f\n', ...
        par('alpha_d'), par('alpha_nd'), par('omegaK_d'), par('omegaK_nd'));
fprintf('zP = %.4f, zG = %.4f, zbar = %.4f, chi0 = %.4f\n', ...
        par('zP'), par('zG'), par('zbar'), par('chi0'));

%  --- Tabel: dampak, puncak, dan pemulihan -----------------------------------
%   Recovery = kuartal pertama sejak deviasi menetap dalam band +/- thr.
thr = 1;
fprintf('%-38s %11s %10s %10s %6s %7s %7s\n', ...
        'Variabel', 'SS', 'Impact%', 'Peak%', 'Pk(q)', 'Rec(q)', 'Rec(y)');
nv    = numel(vnames);
IRF   = zeros(H, nv);
REC   = zeros(1, nv);
PEAK  = zeros(1, nv);
PEAKQ = zeros(1, nv);
SSV   = zeros(1, nv);
for k = 1:nv
    x0 = ss_(ix(vnames{k}));  SSV(k) = x0;
    if isempty(rep{k,3})
        d = 100*(sim_(ix(vnames{k}),:)'/x0 - 1);
    else
        d = 100*(sim_(ix(vnames{k}),:)' - x0)/ss_(ix(rep{k,3}));
    end
    IRF(:,k) = d;
    [~, ip]  = max(abs(d));  PEAK(k) = d(ip);  PEAKQ(k) = ip - 1;
    out = find(abs(d) >= thr, 1, 'last');
    if isempty(out),  q = 0;
    elseif out == H,  q = NaN;
    else,             q = out;
    end
    REC(k) = q;
    fprintf('%-38s %11.6f %10.4f %10.4f %6d %7g %7.2f\n', ...
            labels{k}, x0, d(1), PEAK(k), PEAKQ(k), q, q/4);
end

%  --- CEV per wilayah (Persamaan cev_closed) ----------------------------------
cev = @(Cs, ph, WA) 100*(((WA + ph*Lbar^(1+nu)/(1+nu)/(1-beta)) ...
                     / (Cs^(1-sigma)/(1-sigma)/(1-beta)))^(1/(1-sigma)) - 1);
WA_d   = sim_(ix('W_d'),1);
WA_nd  = sim_(ix('W_nd'),1);
CEV_d  = cev(par('Cdbar'),  par('phi_d'),  WA_d);
CEV_nd = cev(par('Cndbar'), par('phi_nd'), WA_nd);
fprintf('CEV wilayah d = %.4f%%, CEV wilayah nd = %.6f%%\n', CEV_d, CEV_nd);

%  --- Simpan hasil ---------------------------------------------------------
theta = par('theta');  zP = par('zP');  zG = par('zG');
zbar  = par('zbar');   chi0 = par('chi0');  s_d = par('s_d');
alpha_d = par('alpha_d');  alpha_nd = par('alpha_nd');
if ~isfolder(fullfile('output','mat')), mkdir(fullfile('output','mat')); end
save(fullfile('output','mat',sprintf('model03a_results_P%d_D%d_S%d_R%d.mat', PROV, DCASE, SHP, PHIREC)), ...
     'IRF', 'REC', 'PEAK', 'PEAKQ', 'SSV', 'vnames', 'labels', 'thr', ...
     'CEV_d', 'CEV_nd', 'theta', 'zP', 'zG', 'zbar', 'chi0', 's_d', 'walras', ...
     'PROV', 'REGNAME', 'alpha_d', 'alpha_nd');
end
