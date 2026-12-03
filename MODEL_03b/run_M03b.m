%  =========================================================================
%   File        : run_M03b.m
%   Proyek      : Tesis MSc - Regional Economic Linkages and the Macroeconomic Effects of Large Natural Disasters
%   Penulis     : Andreas Syaloom Kurniawan
%   Versi       : 0.1 (03b)
%   Dibuat      : 24 Oktober 2026 (dari run_M03a.m v0.1)
%   Diperbarui  : 24 Oktober 2026
%  =========================================================================
%   Environment : MATLAB R2025a, Dynare 7.2
%   Depends on  : M03b.mod  (dynare('M03b', ...); M03b.mod sendiri memakai post_M03b.m,
%                            ../param_common.mod, ../param_IRIO.mod)
%                 output/mat/model03b_results_P*_D*_S*_R*_E*_H*_C*.mat  (ditulis post_M03b.m)
%   Dependents  : - (skrip utama; dijalankan langsung dari MATLAB, tidak dipanggil file lain)
%   Output      : per provinsi P (kode BPS), di output/csv, output/mat, output/img:
%                 model03b_table_P<P>_E<eta>.csv, model03b_summary_P<P>.csv
%                 model03b_irf_d_P<P>.png, model03b_irf_nd_P<P>.png
%                 model03b_results_P<P>_D70_S78_R10_E<eta>_H<hm>_C1.mat  (lewat M03b.mod / post_M03b.m)
%                 tabel per skenario + ringkasan antar-etaM di command window
%  =========================================================================
%   Deskripsi   : Menjalankan Model 03b (M03b.mod, batas kapasitas impor)
%                 - loop provinsi di 'provs' dan etaM di 'etas' (theta tetap)
%                 - skenario pertama etaM = 0 dengan cadangan HM = 100% ->
%                   batas tidak mengikat -> harus sama dengan Model 03a
%                 - tabel ringkasan antar-etaM (layar + .csv)
%                 - tabel per skenario (layar + .csv)
%                 - grafik IRF wilayah d per provinsi
%                 - grafik IRF wilayah nd dan agregat nasional per provinsi
%   Catatan     : data provinsi hanya diubah di ../param_IRIO.mod; di sini cukup daftar
%                 kode provinsi yang mau dijalankan
%  =========================================================================

clear; close all; clc;

%  --- folder kerja = folder file ini; output masuk ke output/{csv,mat,img} ---
here = fileparts(mfilename('fullpath'));  if ~isempty(here), cd(here); end
for od = {'csv','mat','img'}, if ~isfolder(fullfile('output',od{1})), mkdir(fullfile('output',od{1})); end, end

%  --- 0. Pengaturan ----------------------------------------------------------
provs   = [11];            % kode BPS provinsi d (34 provinsi di ../param_IRIO.mod)
%     11 = Aceh               12 = Sumatera Utara     32 = Jawa Barat
%     33 = Jawa Tengah        35 = Jawa Timur         64 = Kalimantan Timur
%     73 = Sulawesi Selatan 
%     untuk pilih beberapa pisahkan dengan spasi di provs []

dcase   = 70;         % theta (% PDRB d), tetap
etas    = [0 25 50 75];      % etaM x 100; 0 = cek (harus = M03a)
hms     = [100 0 0 0];       % cadangan kapasitas (%) per skenario; 100 -> batas tak mengikat
capm    = 1;          % 1 = batas juga untuk input antara nd -> d; 0 = hanya barang final
cases   = etas;       % dipakai bagian grafik: satu garis per etaM
shp_pct = 78;         % porsi kerusakan privat (%)
rec_pct = 10;         % kecepatan rekonstruksi (%)
%   catatan: jangan pakai nama parameter Dynare (shareP, phirec, theta, ...)
%   untuk variabel di sini, karena Dynare menimpanya di workspace.
colors  = {[0.3 0.3 0.3], [0.000 0.447 0.741], [0.850 0.100 0.100], [0.466 0.674 0.188]};   % abu (=M03a), biru, merah, hijau
need    = {'IRF','REC','PEAK','PEAKQ','SSV','vnames','labels','CEV_d','CEV_nd', ...
          'zP','zG','zbar','chi0','s_d','walras','REGNAME','alpha_d','alpha_nd', ...
          'ETA','HM','CAPM','nbind'};
Hplot   = 200;                                  % 50 tahun pertama
pairCol = {[0.850 0.100 0.100], [0.000 0.447 0.741]};   % panel gabungan: var-1 merah, var-2 biru
lstyle  = {'-', '--', ':', '-.'};                       % panel gabungan: gaya garis per theta

for pv = provs

%  --- 1. Jalankan semua skenario untuk provinsi ini -------------------------
delete(fullfile('output','mat',sprintf('model03b_results_P%d_D*.mat', pv)));   % buang hasil lama
for j = 1:numel(etas)
    dynare('M03b', sprintf('-DPROV=%d', pv), sprintf('-DDCASE=%d', dcase), ...
           sprintf('-DSHP=%d', shp_pct), sprintf('-DPHIREC=%d', rec_pct), ...
           sprintf('-DETA=%d', etas(j)), sprintf('-DHM=%d', hms(j)), ...
           sprintf('-DCAPM=%d', capm), 'noclearall', 'nograph');
end

%  --- 2. Muat hasil --------------------------------------------------------
R = cell(1, numel(cases));
for j = 1:numel(cases)
    R{j} = load(fullfile('output','mat',sprintf('model03b_results_P%d_D%d_S%d_R%d_E%d_H%d_C%d.mat', ...
                pv, dcase, shp_pct, rec_pct, etas(j), hms(j), capm)));
    miss = setdiff(need, fieldnames(R{j}));
    if ~isempty(miss)
        error('File P%d E%d tidak lengkap (%s): periksa M03b.mod / post_M03b.m.', ...
              pv, etas(j), strjoin(miss, ', '));
    end
end
r0  = R{1};
reg = r0.REGNAME;

%  --- 3. Tabel per skenario -----------------------------------------------
for j = 1:numel(cases)
    r = R{j};
    fprintf('\n=========================================================================\n');
    fprintf(' Model 03b - d = %s, theta = %d%% PDRB d, etaM = %.2f, hM = %d%%, CAPM = %d\n', ...
            reg, dcase, etas(j)/100, hms(j), capm);
    fprintf(' zP = %.4f, zG = %.4f, chi0 = %.3f, batas mengikat %d kuartal\n', ...
            r.zP, r.zG, r.chi0, r.nbind);
    fprintf(' alpha_d = %.4f, alpha_nd = %.4f, Walras maks |resid| = %.2e\n', ...
            r.alpha_d, r.alpha_nd, r.walras);
    fprintf('=========================================================================\n');
    fprintf('%-38s %11s %10s %10s %6s %7s %7s\n', ...
            'Variabel', 'SS', 'Impact%', 'Peak%', 'Pk(q)', 'Rec(q)', 'Rec(y)');
    for k = 1:numel(r.vnames)
        fprintf('%-38s %11.6f %10.4f %10.4f %6d %7g %7.2f\n', r.labels{k}, ...
                r.SSV(k), r.IRF(1,k), r.PEAK(k), r.PEAKQ(k), r.REC(k), r.REC(k)/4);
    end
    fprintf('CEV wilayah d = %.4f%%, CEV wilayah nd = %.6f%%\n', r.CEV_d, r.CEV_nd);

    Tab = table(r.labels(:), r.SSV(:), r.IRF(1,:)', r.PEAK(:), r.PEAKQ(:), ...
                r.REC(:), r.REC(:)/4, 'VariableNames', ...
                {'Variabel','SS','Impact_pct','Peak_pct','Peak_q','Rec_q','Rec_y'});
    writetable(Tab, fullfile('output','csv',sprintf('model03b_table_P%d_E%d.csv', pv, etas(j))));
end

%  --- 3b. Ringkasan antar-etaM (bahan tabel robustness) ----------------------
%   kolom 1 (etaM = 0, hM = 100%) harus sama dengan Model 03a
rows = {'VA_d','C_d','IP_d','F_ndd','M_d','VA_nd','C_nd','Y'};
fprintf('\n%-30s', sprintf('Ringkasan %s', reg));
for j = 1:numel(etas), fprintf(' %12s', sprintf('eta=%.2f', etas(j)/100)); end
fprintf('\n');
S = [];  slab = {};
for q = 1:numel(rows)
    k = find(strcmp(r0.vnames, rows{q}));
    v1 = cellfun(@(r) r.IRF(1,k), R);   v2 = cellfun(@(r) r.REC(k)/4, R);
    S = [S; v1; v2];   slab = [slab; {[r0.labels{k} ', impact %']; [r0.labels{k} ', rec (y)']}];
end
k = find(strcmp(r0.vnames, 'mu_d'));
S = [S; cellfun(@(r) r.PEAK(k), R); cellfun(@(r) r.nbind, R); ...
     cellfun(@(r) r.CEV_d, R); cellfun(@(r) r.CEV_nd, R)];
slab = [slab; {'Scarcity premium mu_d, peak (pp)'; 'Quarters constraint binds'; ...
               'CEV d (%)'; 'CEV nd (%)'}];
for q = 1:numel(slab)
    fprintf('%-30s', slab{q});  fprintf(' %12.4f', S(q,:));  fprintf('\n');
end
Ts = array2table(S, 'VariableNames', arrayfun(@(e) sprintf('eta_%02d', e), etas, 'UniformOutput', false));
Ts = addvars(Ts, slab, 'Before', 1, 'NewVariableNames', 'Variabel');
writetable(Ts, fullfile('output','csv',sprintf('model03b_summary_P%d.csv', pv)));

%  --- 4. Grafik IRF: wilayah d, serta wilayah nd & nasional -------------------
%   entri panel: 'nama'  -> satu variabel, warna per theta
%                {var1, var2, judul, {legend1, legend2}, lokasi legenda} -> dua
%                variabel dalam satu panel (var1 merah, var2 biru; theta
%                dibedakan gaya garis); lokasi legenda opsional, default
%                'southeast' (pojok kanan bawah, kosong karena IRF sudah ~0)
%   kolom 4: posisi subplot tiap panel ([] = berurutan 1, 2, ...)
%   kolom 5: posisi panel legenda theta ([] = slot setelah panel terakhir)
figs  = {
  {'VA_d','C_d','L_d', ...
   {'KPtil_d','KGtil_d','Capital stock (d)',{'Private K^P_d','Public K^G_d'}}, ...
   'IP_d','Grec_d', ...
   {'rKc_d','wc_d','Factor prices (d)',{'Rental return r^K_d/(1+\mu_d)','Real wage w_d/(1+\mu_d)'}}, ...
   'chi_d', ...
   {'F_dnd','F_ndd','Interregional shipments',{'d \rightarrow nd','nd \rightarrow d'}}, ...
   'kap_d','mu_d','M_d'}, ...
      sprintf('Model 03b - Disaster region (d = %s)', reg),          sprintf('model03b_irf_d_P%d.png', pv), ...
      [], [];
  {'VA_nd','C_nd','L_nd','IP_nd','M_nd','T_nd','Y','C'}, ...
      sprintf('Model 03b - Non-disaster region (nd) and national, d = %s', reg), sprintf('model03b_irf_nd_P%d.png', pv), ...
      [], []};                                      % legenda theta di kanan National consumption
for f = 1:size(figs,1)
    list = figs{f,1};
    pos  = figs{f,4};  if isempty(pos), pos = 1:numel(list); end
    lpos = figs{f,5};  if isempty(lpos), lpos = max(pos) + 1; end
    nr   = ceil(max([pos lpos])/3);                % jumlah baris subplot
    fig  = figure('Color', 'w', 'Position', [100 100 1100 240*nr+30], 'Name', figs{f,2});
    for p = 1:numel(list)
        it = list{p};
        subplot(nr,3,pos(p)); hold on;
        if iscell(it)                                   % panel gabungan
            hp = gobjects(1, 2);
            for v = 1:2
                k = find(strcmp(r0.vnames, it{v}));
                for j = 1:numel(cases)
                    h = plot(0:Hplot-1, R{j}.IRF(1:Hplot,k), 'Color', pairCol{v}, ...
                             'LineStyle', lstyle{mod(j-1,numel(lstyle))+1}, 'LineWidth', 1.6);
                    if j == 1, hp(v) = h; end
                end
            end
            ttl = it{3};
        else                                            % panel tunggal
            k = find(strcmp(r0.vnames, it));
            for j = 1:numel(cases)
                plot(0:Hplot-1, R{j}.IRF(1:Hplot,k), 'Color', colors{j}, 'LineWidth', 1.6);
            end
            ttl = r0.labels{k};
        end
        yline(0, 'k:');
        if iscell(it)
            if numel(it) >= 5, loc = it{5}; else, loc = 'southeast'; end
            legend(hp, it{4}, 'Location', loc, 'FontSize', 8, 'Box', 'off', ...
                   'AutoUpdate', 'off');
        end
        title(ttl); xlabel('Kuartal setelah bencana'); ylabel('% dev.');
        grid on; xlim([0 Hplot-1]); box on;
        ax0 = gca; ax0.Toolbar.Visible = 'off';
    end
    ax = subplot(nr,3,lpos); hold(ax, 'on');
    hl = gobjects(1, numel(cases));
    for j = 1:numel(cases)
        hl(j) = plot(ax, NaN, NaN, 'Color', colors{j}, 'LineWidth', 1.6);
    end
    lab = arrayfun(@(c) sprintf('\\eta_M = %.2f', c/100), cases, 'UniformOutput', false);
    lab{1} = [lab{1} ' (= M03a)'];
    if numel(cases) > 1 && any(cellfun(@iscell, list))  % kunci gaya garis panel gabungan
        hs = gobjects(1, numel(cases));
        for j = 1:numel(cases)
            hs(j) = plot(ax, NaN, NaN, 'k', 'LineStyle', lstyle{mod(j-1,numel(lstyle))+1}, 'LineWidth', 1.6);
        end
        hl  = [hl hs];
        lab = [lab, arrayfun(@(c) sprintf('\\eta_M = %.2f (panel gabungan)', c/100), cases, 'UniformOutput', false)];
    end
    axis(ax, 'off');
    lg = legend(ax, hl, lab, 'FontSize', 11, 'Box', 'off');
    drawnow;                                        % ukuran legenda final dulu
    pa = get(ax, 'Position');  pl = get(lg, 'Position');   % normalized (figure)
    set(lg, 'Position', [pa(1) + (pa(3) - pl(3))/2, pa(2) + (pa(4) - pl(4))/2, pl(3), pl(4)]);
    sgtitle(figs{f,2});
    print(fig, fullfile('output','img',figs{f,3}), '-dpng', '-r150');
end

end   % for pv
