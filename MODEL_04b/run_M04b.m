%  =========================================================================
%   File        : run_M04b.m  (dulu MODEL_04c/run_M04c.m)
%   Proyek      : Tesis MSc - DSGE Bencana Alam Besar di Indonesia
%   Penulis     : Andreas Syaloom Kurniawan
%   Versi       : 3.0-c1 (dari run_M04a.m v3.0)
%   Dibuat      : 24 Oktober 2026
%   Diperbarui  : 24 Oktober 2026
%  =========================================================================
%   Environment : MATLAB R2025a, Dynare 7.2
%   Depends on  : M04b.mod  (dynare('M04b', ...); M04b.mod sendiri memakai ../param_IRIO.mod,
%                            calib_phi_M04b.m, post_M04b.m)
%                 model04b_results_P*_*.mat  (ditulis post_M04b.m di folder kerja, dibaca di sini)
%   Dependents  : - (skrip utama; dijalankan langsung dari MATLAB, tidak dipanggil file lain)
%   Output      : per provinsi P (kode BPS), semua di folder kerja MODEL_04b (tanpa subfolder output/):
%                 model04b_table_P{P}_D{theta}_X{xi}_W{wo}_L{lamup}_C{cap}_H{hL}.csv
%                 model04b_cev_P{P}.csv      (konsumsi, jam kerja & CEV per
%                                             tipe RT, selisih thd acuan)
%                 model04b_cons_P{P}.png     (konsumsi & CEV per tipe RT)
%                 model04b_irf_d_P{P}.png, model04b_irf_nd_P{P}.png
%                 (prefiks model04b_ -> tidak menimpa hasil run_M04a.m)
%                 tabel per skenario + perbandingan per tipe RT di command window
%  =========================================================================
%   Deskripsi   : Menjalankan Model 04b (M04b.mod: Model 04a + batas atas jam kerja untuk
%                 semua tipe RT)
%                 - loop provinsi di 'provs', theta di 'cases', skenario di 'scen'
%                   (04a1/04a2, tanpa/dengan batas jam kerja); guncangan identik antarskenario
%                 - tabel per skenario (layar + .csv)
%                 - perbandingan konsumsi, jam kerja & CEV per tipe rumah tangga
%                 - tiga grafik per provinsi (konsumsi & CEV per tipe RT; IRF d; IRF nd & nasional)
%   Catatan     : data provinsi dan alpha_d/alpha_nd hanya diubah di
%                 ../param_IRIO.mod (sama dengan M03a); di sini cukup daftar
%                 kode provinsi dan skenario yang mau dijalankan
%  =========================================================================

clear; close all; clc;

%  --- 0. Pengaturan ----------------------------------------------------------
provs   = [11];       % kode BPS provinsi d (34 provinsi di param_IRIO.mod)
%     untuk pilih beberapa pisahkan dengan spasi di provs []
cases   = [70];       % theta (% PDRB d); boleh lebih dari satu, mis. [50 70]
shp_pct = 78;         % porsi kerusakan privat (%)
rec_pct = 10;         % kecepatan rekonstruksi (%)
kap_pct = 0;          % kappaL x 100: 0 = batas jam konstan; > 0 = batas ikut chi_d
%   Skenario: label, XI (permil), WO (%), LAMUP, acuan, CAP, HL (%).
%     XI = 0 -> Model 04a1 (tanpa utang), XI = 26 -> Model 04a2 (xi = 0,026)
%     LAMUP = 1: pangsa HtM naik ke 0,27 saat bencana; 0: tetap 0,22
%     acuan = nomor baris skenario pembanding untuk selisih (dCEV, dC);
%             harus skenario Model 04a1 tanpa batas (CAP = 0) dengan LAMUP sama
%     CAP = 1: batas jam kerja L <= (1 + HL/100) L_ss untuk semua tipe RT;
%           CAP = 0: tanpa batas (= M04a)
%   Guncangan (zP, zG, chi0) identik di semua skenario.
%   Tambahkan mis. {'Model 04a2, WO 100%', 26, 100, 1, 1} untuk hapus buku.
scen = {
  'Model 04a1, tanpa batas',  0,  0, 1, 1, 0, 5
  'Model 04a1, batas jam 5%', 0,  0, 1, 1, 1, 5
  'Model 04a1, batas jam 3%', 0,  0, 1, 1, 1, 3};
%   Untuk 04a2 tambahkan mis. {'Model 04a2, batas jam 5%', 26, 0, 1, 1, 1, 5}.
%   catatan: jangan pakai nama parameter Dynare (shareP, phirec, theta, xi,
%   wo, ...) untuk variabel di sini, karena Dynare menimpanya di workspace.
scol   = {[0.15 0.15 0.15], [0.850 0.100 0.100], [0.55 0.55 0.55], [0.950 0.600 0.550], ...
          [0.000 0.447 0.741], [0.494 0.184 0.556]};
tsty   = {'-', '--', ':', '-.'};                % gaya garis per theta
need   = {'IRF','REC','PEAK','PEAKQ','SSV','vnames','labels','CEV','CEV_d','CEV_nd','lam_peak', ...
          'zP','zG','zbar','chi0','s_d','walras','REGNAME','alpha_d','alpha_nd','model','xi','wo','lamup', ...
          'cap','hl','kap'};
Hplot  = 200;                                   % 50 tahun pertama
nSc    = size(scen,1);
nTh    = numel(cases);
ref    = [scen{:,5}];
for s = 1:nSc
    a = ref(s);
    if scen{a,2} ~= 0 || scen{a,4} ~= scen{s,4} || scen{a,6} ~= 0
        error('Acuan skenario %d harus Model 04a1 tanpa batas (XI = 0, CAP = 0) dengan LAMUP yang sama.', s);
    end
end
if nSc > numel(scol), error('Tambahkan warna di scol (%d skenario).', nSc); end

for pv = provs

%  --- 1. Jalankan semua skenario untuk provinsi ini -------------------------
delete(sprintf('model04b_results_P%d_*.mat', pv));  % buang hasil lama
for s = 1:nSc
    for c = cases
        dynare('M04b', sprintf('-DPROV=%d', pv), sprintf('-DDCASE=%d', c), ...
               sprintf('-DXI=%d', scen{s,2}), sprintf('-DWO=%d', scen{s,3}), ...
               sprintf('-DLAMUP=%d', scen{s,4}), ...
               sprintf('-DCAP=%d', scen{s,6}), sprintf('-DHL=%d', scen{s,7}), ...
               sprintf('-DKAP=%d', kap_pct), ...
               sprintf('-DSHP=%d', shp_pct), sprintf('-DPHIREC=%d', rec_pct), ...
               'noclearall', 'nograph');
    end
end

%  --- 2. Muat hasil --------------------------------------------------------
R = cell(nSc, nTh);
for s = 1:nSc
    for j = 1:nTh
        fn = sprintf('model04b_results_P%d_D%d_S%d_R%d_X%d_W%d_L%d_C%d_H%d_K%d.mat', ...
                     pv, cases(j), shp_pct, rec_pct, scen{s,2}, scen{s,3}, scen{s,4}, ...
                     scen{s,6}, scen{s,7}, kap_pct);
        R{s,j} = load(fn);
        miss = setdiff(need, fieldnames(R{s,j}));
        if ~isempty(miss)
            error('File %s tidak lengkap (%s): periksa M04b.mod / post_M04b.m.', fn, strjoin(miss, ', '));
        end
    end
end
r0  = R{1,1};
reg = r0.REGNAME;
kv  = @(n) find(strcmp(r0.vnames, n));          % indeks variabel di IRF

%  --- 3. Tabel per skenario -----------------------------------------------
for s = 1:nSc
    for j = 1:nTh
        r = R{s,j};
        fprintf('\n=========================================================================\n');
        fprintf(' %s (xi = %.3f, wo = %d%%, lamup = %d, cap = %d, hL = %d%%, kappaL = %.2f) - d = %s, theta = %d%% PDRB d\n', ...
                scen{s,1}, r.xi, r.wo, r.lamup, r.cap, r.hl, r.kap/100, reg, cases(j));
        fprintf(' zP = %.4f, zG = %.4f, chi0 = %.4f, alpha_d = %.4f, alpha_nd = %.4f, Walras = %.2e\n', ...
                r.zP, r.zG, r.chi0, r.alpha_d, r.alpha_nd, r.walras);
        fprintf('=========================================================================\n');
        fprintf('%-38s %11s %10s %10s %6s %7s %7s\n', ...
                'Variabel', 'SS', 'Impact%', 'Peak%', 'Pk(q)', 'Rec(q)', 'Rec(y)');
        for k = 1:numel(r.vnames)
            fprintf('%-38s %11.6f %10.4f %10.4f %6d %7g %7.2f\n', r.labels{k}, ...
                    r.SSV(k), r.IRF(1,k), r.PEAK(k), r.PEAKQ(k), r.REC(k), r.REC(k)/4);
        end
        fprintf('CEV wilayah d  = %8.4f%%  (Ricardian %8.4f%%, HtM %8.4f%%)\n', r.CEV.d,  r.CEV.n_d,  r.CEV.m_d);
        fprintf('CEV wilayah nd = %8.4f%%  (Ricardian %8.4f%%, HtM %8.4f%%)\n', r.CEV.nd, r.CEV.n_nd, r.CEV.m_nd);
        fprintf('Puncak lambda_d = %.4f\n', r.lam_peak);

        Tab = table(r.labels(:), r.SSV(:), r.IRF(1,:)', r.PEAK(:), r.PEAKQ(:), ...
                    r.REC(:), r.REC(:)/4, 'VariableNames', ...
                    {'Variabel','SS','Impact_pct','Peak_pct','Peak_q','Rec_q','Rec_y'});
        writetable(Tab, sprintf('model04b_table_P%d_D%d_X%d_W%d_L%d_C%d_H%d.csv', ...
                   pv, cases(j), scen{s,2}, scen{s,3}, scen{s,4}, scen{s,6}, scen{s,7}));
    end
end

%  --- 4. Perbandingan konsumsi, jam kerja & CEV per tipe rumah tangga -------
%   dCEV = CEV skenario - CEV acuan (pp; negatif = lebih rugi)
%   L_imp = deviasi jam kerja saat dampak (%)
%   C_imp = deviasi konsumsi saat dampak (%); C_cum = rata-rata deviasi
%   konsumsi 40 kuartal pertama (%), ukuran kasar kerugian jangka menengah
nR = nSc*nTh;
Sk = cell(nR,1);  Th = zeros(nR,1);
[Dn, Dm, Dd, Ndn, Ndm, Nd, dDn, dDm, dDd, Cni, Cmi, Cnc, Cmc, Lni, Lmi, LamPk] = deal(zeros(nR,1));
kn = kv('Cn_d');  km = kv('Cm_d');  kln = kv('Ln_d');  klm = kv('Lm_d');
row = 0;
for j = 1:nTh
    for s = 1:nSc
        row = row + 1;  r = R{s,j};  b = R{ref(s),j};   % acuan, theta sama
        Sk{row} = scen{s,1};  Th(row) = cases(j);
        Dn(row)  = r.CEV.n_d;   Dm(row)  = r.CEV.m_d;   Dd(row)  = r.CEV.d;
        Ndn(row) = r.CEV.n_nd;  Ndm(row) = r.CEV.m_nd;  Nd(row)  = r.CEV.nd;
        dDn(row) = r.CEV.n_d - b.CEV.n_d;
        dDm(row) = r.CEV.m_d - b.CEV.m_d;
        dDd(row) = r.CEV.d   - b.CEV.d;
        Cni(row) = r.IRF(1,kn);           Cmi(row) = r.IRF(1,km);
        Cnc(row) = mean(r.IRF(1:40,kn));  Cmc(row) = mean(r.IRF(1:40,km));
        Lni(row) = r.IRF(1,kln);          Lmi(row) = r.IRF(1,klm);
        LamPk(row) = r.lam_peak;
    end
end
fprintf('\n=== Konsumsi, jam kerja & CEV per tipe RT - d = %s (dCEV = selisih vs acuan, pp) ===\n', reg);
fprintf('%-24s %5s | %8s %8s %8s | %8s %8s %8s | %8s %8s %8s %8s | %8s %8s\n', ...
        'Skenario', 'theta', 'CEV:Ric', 'CEV:HtM', 'CEV:d', 'dCEV:Ric', 'dCEV:HtM', 'dCEV:d', ...
        'Cn:imp', 'Cm:imp', 'Ln:imp', 'Lm:imp', 'Cn:40q', 'Cm:40q');
for i = 1:nR
    fprintf('%-24s %5d | %8.4f %8.4f %8.4f | %8.4f %8.4f %8.4f | %8.3f %8.3f %8.3f %8.3f | %8.3f %8.3f\n', ...
            Sk{i}, Th(i), Dn(i), Dm(i), Dd(i), dDn(i), dDm(i), dDd(i), ...
            Cni(i), Cmi(i), Lni(i), Lmi(i), Cnc(i), Cmc(i));
end
TabC = table(Sk, Th, Dn, Dm, Dd, dDn, dDm, dDd, Cni, Cmi, Lni, Lmi, Cnc, Cmc, Ndn, Ndm, Nd, LamPk, ...
    'VariableNames', {'Skenario','theta','CEV_d_Ric','CEV_d_HtM','CEV_d', ...
    'dCEV_d_Ric','dCEV_d_HtM','dCEV_d','Cn_d_impact','Cm_d_impact','Ln_d_impact','Lm_d_impact', ...
    'Cn_d_mean40q','Cm_d_mean40q','CEV_nd_Ric','CEV_nd_HtM','CEV_nd','lam_peak'});
writetable(TabC, sprintf('model04b_cev_P%d.csv', pv));

%  --- 5. Grafik konsumsi & CEV per tipe RT ----------------------------------
%   baris 1: konsumsi d (Ricardian, HtM, agregat), % deviasi dari SS sendiri
%   baris 2: selisih konsumsi vs acuan (pp) dan CEV wilayah d
%   baris 3: konsumsi nd dan selisih CEV d vs acuan (pp)
%   batang CEV memakai theta terakhir di 'cases'
jb  = nTh;
fig = figure('Color', 'w', 'Position', [100 100 1100 900], ...
             'Name', sprintf('Konsumsi & CEV per tipe RT (d = %s)', reg));
pan = {1, 'Cn_d', 'lvl';  2, 'Cm_d', 'lvl';  3, 'C_d', 'lvl';
       4, 'Cn_d', 'dif';  5, 'Cm_d', 'dif';
       7, 'Cn_nd', 'lvl'; 8, 'Cm_nd', 'lvl'};
hs = gobjects(1, nSc);
for p = 1:size(pan,1)
    k = kv(pan{p,2});
    subplot(3,3,pan{p,1}); hold on;
    for s = 1:nSc
        if strcmp(pan{p,3}, 'dif') && ref(s) == s, continue; end
        for j = 1:nTh
            y = R{s,j}.IRF(1:Hplot,k);
            if strcmp(pan{p,3}, 'dif'), y = y - R{ref(s),j}.IRF(1:Hplot,k); end
            h = plot(0:Hplot-1, y, 'Color', scol{s}, 'LineStyle', tsty{mod(j-1,numel(tsty))+1}, ...
                     'LineWidth', 1.4);
            if j == 1 && p == 1, hs(s) = h; end
        end
    end
    yline(0, 'k:');
    if strcmp(pan{p,3}, 'dif')
        title([r0.labels{k} ' - acuan 04a1']);  ylabel('pp');
    else
        title(r0.labels{k});  ylabel('% dev.');
    end
    xlabel('Kuartal setelah bencana'); grid on; xlim([0 Hplot-1]); box on;
    ax0 = gca; ax0.Toolbar.Visible = 'off';
end
legend(subplot(3,3,1), hs, scen(:,1)', 'Location', 'southeast', 'FontSize', 8, 'Box', 'off');
%   batang: kelompok = tipe RT, warna = skenario
%     panel 6 = CEV wilayah d (level), panel 9 = selisih CEV d vs acuan (pp)
cev3 = @(r) [r.CEV.n_d; r.CEV.m_d; r.CEV.d];
for q = 1:2
    if q == 1, sl = 1:nSc; else, sl = find(ref ~= 1:nSc); end
    Yb = zeros(3, numel(sl));
    for i = 1:numel(sl)
        s = sl(i);
        Yb(:,i) = cev3(R{s,jb});
        if q == 2, Yb(:,i) = Yb(:,i) - cev3(R{ref(s),jb}); end
    end
    if q == 1, ax = subplot(3,3,6); ttl = 'CEV wilayah d (%)';
    else,      ax = subplot(3,3,9); ttl = 'CEV d - acuan 04a1 (pp)'; end
    if size(Yb,2) == 1, Yb = [Yb, nan(3,1)]; end      % bar() butuh >= 2 kolom agar grouped
    hb = bar(ax, Yb, 'grouped');
    for i = 1:numel(sl)
        set(hb(i), 'FaceColor', scol{sl(i)}, 'EdgeColor', 'none');
    end
    set(ax, 'XTickLabel', {'Ricardian', 'HtM', 'Wilayah'});
    title(sprintf('%s, \\theta = %d%%', ttl, cases(jb)));
    grid on; box on; ax.Toolbar.Visible = 'off';
end
if nTh > 1
    sgtitle(sprintf('Konsumsi & CEV per tipe RT, d = %s (garis penuh/putus = \\theta %s%%)', ...
            reg, strjoin(arrayfun(@num2str, cases, 'UniformOutput', false), '/')));
else
    sgtitle(sprintf('Konsumsi & CEV per tipe RT, d = %s, \\theta = %d%% PDRB', reg, cases));
end
print(fig, sprintf('model04b_cons_P%d.png', pv), '-dpng', '-r150');

%  --- 6. Grafik IRF: wilayah d, serta wilayah nd & nasional -------------------
figs  = {
  {'VA_d','C_d','Cn_d','Cm_d','L_d','Ln_d','Lm_d','lam_d','IP_d','KPtil_d','w_d'}, ...
      sprintf('Model 04b (batas jam kerja) - Disaster region (d = %s)', reg), sprintf('model04b_irf_d_P%d.png', pv);
  {'VA_nd','C_nd','Cn_nd','Cm_nd','L_nd','IP_nd','T_nd','Y','C'}, ...
      sprintf('Model 04b (batas jam kerja) - Non-disaster region (nd) and national, d = %s', reg), ...
      sprintf('model04b_irf_nd_P%d.png', pv)};
for f = 1:size(figs,1)
    list = figs{f,1};
    fig  = figure('Color', 'w', 'Position', [100 100 1100 950], 'Name', figs{f,2});
    for p = 1:numel(list)
        k = kv(list{p});
        subplot(4,3,p); hold on;
        for s = 1:nSc
            for j = 1:nTh
                plot(0:Hplot-1, R{s,j}.IRF(1:Hplot,k), 'Color', scol{s}, ...
                     'LineStyle', tsty{mod(j-1,numel(tsty))+1}, 'LineWidth', 1.4);
            end
        end
        yline(0, 'k:');
        title(r0.labels{k}); xlabel('Kuartal setelah bencana'); ylabel('% dev.');
        grid on; xlim([0 Hplot-1]); box on;
        ax0 = gca; ax0.Toolbar.Visible = 'off';
    end
    ax  = subplot(4,3,12); hold(ax, 'on');
    hl  = gobjects(1, nSc*nTh);
    leg = cell(1, nSc*nTh);
    n   = 0;
    for s = 1:nSc
        for j = 1:nTh
            n = n + 1;
            hl(n)  = plot(ax, NaN, NaN, 'Color', scol{s}, ...
                          'LineStyle', tsty{mod(j-1,numel(tsty))+1}, 'LineWidth', 1.4);
            leg{n} = sprintf('%s, \\theta = %d%%', scen{s,1}, cases(j));
        end
    end
    axis(ax, 'off');
    legend(ax, hl, leg, 'Location', 'west', 'FontSize', 9, 'Box', 'off');
    sgtitle(figs{f,2});
    print(fig, figs{f,3}, '-dpng', '-r150');
end

end   % provs
