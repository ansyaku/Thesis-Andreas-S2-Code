%  =========================================================================
%   File        : post_M04b.m  (dulu MODEL_04c/post_M04c.m)
%   Proyek      : Tesis MSc - DSGE Bencana Alam Besar di Indonesia
%   Penulis     : Andreas Syaloom Kurniawan
%   Versi       : 3.0-c1 (dari post_M04a.m v3.0)
%   Dibuat      : 24 Oktober 2026
%   Diperbarui  : 24 Oktober 2026
%  =========================================================================
%   Environment : MATLAB R2025a, Dynare 7.2
%   Depends on  : M04b.mod  (M_, oo_ dari Dynare)
%   Dependents  : M04b.mod (baris terakhir), dipanggil sebagai
%                   post_M04b(M_, oo_, PROV, REGNAME, DCASE, SHP, PHIREC, XI, WO, LAMUP, CAP, HL, KAP)
%   Output      : model04b_results_P{PROV}_D{DCASE}_S{SHP}_R{PHIREC}_X{XI}_W{WO}_L{LAMUP}_C{CAP}_H{HL}_K{KAP}.mat
%                   (di folder kerja MODEL_04b, bukan output/mat)
%                 cek IRIO, SS, Walras, konvergensi; tabel dampak/puncak/pemulihan per tipe RT;
%                 laporan kuartal batas jam kerja mengikat; CEV per tipe & wilayah di command window
%  =========================================================================
%   Deskripsi   : Pasca-pemrosesan Model 04b (= post_M04a.m + laporan batas jam kerja)
%                 - cek konsistensi data IRIO
%                 - cek steady state & Walras
%                 - tabel dampak/puncak/pemulihan per tipe rumah tangga, wilayah, dan nasional
%                 - laporan kapan batas jam kerja mengikat per tipe RT & wilayah (04b)
%                 - CEV per tipe rumah tangga dan per wilayah
%                 - simpan .mat
%   Catatan     : XI = 0 -> Model 04a1, XI > 0 -> Model 04a2. D_d, S_d, NF_d
%                 dilaporkan dalam % VA_d agar terdefinisi juga saat xi = 0.
%  =========================================================================

%  --- post_M04b -----------------------------------------------------------
%   Fungsi utama: pasca-pemrosesan satu run M04b (cek IRIO/SS/Walras, tabel
%   per tipe RT, laporan batas jam kerja, CEV per tipe & wilayah, simpan .mat).
function post_M04b(M_, oo_, PROV, REGNAME, DCASE, SHP, PHIREC, XI, WO, LAMUP, CAP, HL, KAP)

H    = size(oo_.endo_simul, 2) - 2;            % jumlah periode simulasi
ss_  = oo_.steady_state;
sim_ = oo_.endo_simul(:, 2:H+1);               % kolom 1 = t = 0 (steady state)
ix   = @(n) find(strcmp(M_.endo_names, n));
par  = @(n) M_.params(strcmp(M_.param_names, n));

beta = par('beta');  sigma = par('sigma');  nu = par('nu');
if XI > 0, mlab = 'Model 04a2'; else, mlab = 'Model 04a1'; end
if CAP == 1, mlab = sprintf('%s, batas jam +%d%%', mlab, HL); end

%  --- Cek 0: konsistensi data IRIO di param_IRIO.mod (sama dengan post_M03a) --
%   VA dari identitas (output bruto - input antara) vs VA yang diisi
VAd_id  = par('FDdd') + par('FDdnd') + par('XMdnd') - par('XMndd');
VAnd_id = par('FDndd') + par('FDndnd') + par('XMndd') - par('XMdnd');
gapIRIO = max(abs([VAd_id/par('VAd0') - 1, VAnd_id/par('VAnd0') - 1]));
fprintf('\nCek IRIO (%s, PROV = %d): selisih relatif VA identitas vs isian = %.2e\n', ...
        REGNAME, PROV, gapIRIO);
if gapIRIO > 1e-4
    warning('Data IRIO %s tidak konsisten (selisih %.2e): periksa param_IRIO.mod.', REGNAME, gapIRIO);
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
%   kolom 3: '' = deviasi % dari SS sendiri; 'pp' = poin persen (x100);
%            nama variabel = deviasi dalam % dari SS variabel tersebut
rep = {
  'VA_d',    'Value added VA_d',                     ''
  'C_d',     'Consumption C_d',                      ''
  'Cn_d',    'Consumption, Ricardian C_{n,d}',       ''
  'Cm_d',    'Consumption, HtM C_{m,d}',             ''
  'L_d',     'Labor L_d',                            ''
  'Ln_d',    'Labor, Ricardian L_{n,d}',             ''
  'Lm_d',    'Labor, HtM L_{m,d}',                   ''
  'muLn_d',  'Hours-cap shadow price, Ric. (pp)',    'pp'
  'muLm_d',  'Hours-cap shadow price, HtM (pp)',     'pp'
  'lam_d',   'HtM share \lambda_d (pp)',             'pp'
  'tau_d',   'Tax per Ricardian HH \tau_d',          ''
  'D_d',     'Household debt D_d (% VA_d)',          'VA_d'
  'NF_d',    'Net flow to lenders NF_d (% VA_d)',    'VA_d'
  'S_d',     'Interest payments S_d (% VA_d)',       'VA_d'
  'KPtil_d', 'Private capital K^P_d',                ''
  'KGtil_d', 'Public capital K^G_d',                 ''
  'IP_d',    'Private investment I^P_d',             ''
  'Grec_d',  'Reconstruction G^{rec}_d (% VA_d)',    'VA_d'
  'T_d',     'Tax paid by d, T_d',                   ''
  'w_d',     'Real wage w_d',                        ''
  'rK_d',    'Rental return r^K_d',                  ''
  'chi_d',   'Productivity wedge \chi_d',            ''
  'F_ndd',   'Shipments nd \rightarrow d',           ''
  'VA_nd',   'Value added VA_{nd}',                  ''
  'C_nd',    'Consumption C_{nd}',                   ''
  'Cn_nd',   'Consumption, Ricardian C_{n,nd}',      ''
  'Cm_nd',   'Consumption, HtM C_{m,nd}',            ''
  'L_nd',    'Labor L_{nd}',                         ''
  'IP_nd',   'Private investment I^P_{nd}',          ''
  'M_nd',    'Intermediate inputs M_{nd}',           ''
  'T_nd',    'Tax paid by nd, T_{nd}',               ''
  'Y',       'National value added Y',               ''
  'C',       'National consumption C',               ''};
vnames = rep(:,1)';
labels = rep(:,2)';

%  --- Ringkasan kalibrasi -----------------------------------------------------
fprintf('\n%s - d = %s (PROV %d), theta = %d%% PDRB d (shareP = %d%%, phirec = %d%%, xi = %.3f, wo = %d%%, lamup = %d)\n', ...
        mlab, REGNAME, PROV, DCASE, SHP, PHIREC, XI/1000, WO, LAMUP);
fprintf('alpha_d = %.4f, alpha_nd = %.4f, omegaK_d = %.4f, omegaK_nd = %.4f\n', ...
        par('alpha_d'), par('alpha_nd'), par('omegaK_d'), par('omegaK_nd'));
fprintf('rK_ss = %.4f, r^L = %.4f, utang/PDB tahunan d = %.3f, beban bunga S_d/VA_d = %.4f\n', ...
        par('rKbar'), par('rL'), ss_(ix('D_d'))/(4*ss_(ix('VA_d'))), ss_(ix('S_d'))/ss_(ix('VA_d')));
fprintf('s_d = %.4f, aM_d = %.3f, aM_nd = %.3f, Gc_d/VA_d = %.3f, TR/VA_d = %.3f\n', ...
        par('s_d'), par('aMd'), par('aMnd'), par('Gc_d')/par('VAdbar'), par('TRbar')/par('VAdbar'));
fprintf('zP = %.4f, zG = %.4f, zbar = %.4f, chi0 = %.4f\n', ...
        par('zP'), par('zG'), par('zbar'), par('chi0'));
if par('zP') >= 1 || par('zG') >= 1
    warning('zP atau zG >= 1: kerusakan melebihi stok kapital wilayah d (theta terlalu besar untuk provinsi ini).');
end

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
    elseif strcmp(rep{k,3}, 'pp')
        d = 100*(sim_(ix(vnames{k}),:)' - x0);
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

%  --- 04b: kapan batas jam kerja mengikat ----------------------------------
%   mengikat = harga bayangan muL > 1e-6; slack harus >= 0 (cek -1e-8)
fprintf('Batas jam kerja: CAP = %d, hL = %d%%, kappaL = %.2f\n', CAP, HL, KAP/100);
capv = {'muLn_d','SLn_d','Ricardian d'; 'muLm_d','SLm_d','HtM d'; ...
        'muLn_nd','SLn_nd','Ricardian nd'; 'muLm_nd','SLm_nd','HtM nd'};
for k = 1:size(capv,1)
    mu = sim_(ix(capv{k,1}),:);
    q  = find(mu > 1e-6) - 1;                  % kuartal (0 = dampak)
    if isempty(q)
        fprintf('  %-13s: tidak pernah mengikat\n', capv{k,3});
    else
        fprintf('  %-13s: mengikat %d kuartal (q%d-q%d), maks. muL = %.4f\n', ...
                capv{k,3}, numel(q), q(1), q(end), max(mu));
    end
    if min(sim_(ix(capv{k,2}),:)) < -1e-8
        warning('Slack %s negatif (%.2e): complementarity tidak terpenuhi.', capv{k,2}, min(sim_(ix(capv{k,2}),:)));
    end
end

%  --- CEV per tipe dan per wilayah (Persamaan cev_type, cev_closed) --------
%   Benchmark = steady state; regional memakai komposisi benchmark lambar.
lam0 = par('lambar');
cevf = @(WA, VC, VL) 100*(((WA + VL)/VC)^(1/(1-sigma)) - 1);
vc   = @(Cs) Cs^(1-sigma)/(1-sigma)/(1-beta);
vl   = @(Ls, ph) ph*Ls^(1+nu)/(1+nu)/(1-beta);
CEV = struct();
for rg = {'d', 'nd'}
    j  = rg{1};  ph = par(['phi_' j]);
    Cn = ss_(ix(['Cn_' j]));  Ln = ss_(ix(['Ln_' j]));
    Cm = ss_(ix(['Cm_' j]));  Lm = ss_(ix(['Lm_' j]));
    CEV.(['n_' j]) = cevf(sim_(ix(['Wn_' j]),1), vc(Cn), vl(Ln, ph));
    CEV.(['m_' j]) = cevf(sim_(ix(['Wm_' j]),1), vc(Cm), vl(Lm, ph));
    CEV.(j)        = cevf(sim_(ix(['W_'  j]),1), ...
                          (1-lam0)*vc(Cn) + lam0*vc(Cm), (1-lam0)*vl(Ln, ph) + lam0*vl(Lm, ph));
end
fprintf('CEV wilayah d  = %8.4f%%  (Ricardian %8.4f%%, HtM %8.4f%%)\n', CEV.d,  CEV.n_d,  CEV.m_d);
fprintf('CEV wilayah nd = %8.4f%%  (Ricardian %8.4f%%, HtM %8.4f%%)\n', CEV.nd, CEV.n_nd, CEV.m_nd);
CEV_d = CEV.d;  CEV_nd = CEV.nd;
lam_peak = max(sim_(ix('lam_d'),:));
fprintf('Puncak lambda_d = %.4f (kuartal %d)\n', lam_peak, find(sim_(ix('lam_d'),:) == lam_peak, 1) - 1);

%  --- Simpan hasil ---------------------------------------------------------
theta = par('theta');  zP = par('zP');  zG = par('zG');
zbar  = par('zbar');   chi0 = par('chi0');  s_d = par('s_d');
alpha_d = par('alpha_d');  alpha_nd = par('alpha_nd');
model = mlab;  xi = XI/1000;  wo = WO;  lamup = LAMUP;
cap = CAP;  hl = HL;  kap = KAP;
save(sprintf('model04b_results_P%d_D%d_S%d_R%d_X%d_W%d_L%d_C%d_H%d_K%d.mat', ...
             PROV, DCASE, SHP, PHIREC, XI, WO, LAMUP, CAP, HL, KAP), ...
     'IRF', 'REC', 'PEAK', 'PEAKQ', 'SSV', 'vnames', 'labels', 'thr', ...
     'CEV', 'CEV_d', 'CEV_nd', 'lam_peak', 'theta', 'zP', 'zG', 'zbar', 'chi0', 's_d', 'walras', ...
     'PROV', 'REGNAME', 'alpha_d', 'alpha_nd', 'model', 'xi', 'wo', 'lamup', 'cap', 'hl', 'kap');
end
