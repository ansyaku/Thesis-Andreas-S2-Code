%  =========================================================================
%   File        : run_M01.m
%   Proyek      : Tesis MSc - Regional Economic Linkages and the Macroeconomic Effects of Large Natural Disasters
%   Penulis     : Andreas Syaloom Kurniawan
%   Versi       : 0.1
%   Dibuat      : 21 Oktober 2026
%   Diperbarui  : 21 Oktober 2026
%  =========================================================================
%   Environment : MATLAB R2025a, Dynare 7.2
%   Depends on  : M01.mod  (dijalankan lewat perintah dynare; M01.mod meng-include ../param_common.mod)
%                 output/mat/model01_results_D*.mat  (ditulis M01.mod, dibaca kembali di sini)
%   Dependents  : - (skrip utama; dijalankan langsung dari MATLAB, tidak dipanggil file lain)
%   Output      : (di output/csv, output/mat, output/img)
%                 model01_table_D50.csv, model01_table_D70.csv
%                 model01_irf_D50_D70.png
%                 model01_results_D{29,31,50,69,70,71}.mat  (lewat M01.mod)
%                 tabel per skenario & semi-elastisitas output di command window
%  =========================================================================
%   Deskripsi   : Menjalankan Model 01 (M01.mod)
%                 - dua skenario kerusakan: theta = 50% dan 70% GRDP
%                 - tabel per skenario (layar + .csv)
%                 - satu grafik IRF gabungan kedua skenario
%                 - semi-elastisitas output terhadap theta
%  =========================================================================

clear; close all; clc;

%  --- folder kerja = folder file ini; output masuk ke output/{csv,mat,img} ---
here = fileparts(mfilename('fullpath'));  if ~isempty(here), cd(here); end
for od = {'csv','mat','img'}, if ~isfolder(fullfile('output',od{1})), mkdir(fullfile('output',od{1})); end, end

%  --- 1. Jalankan kedua skenario -------------------------------------------
%   Dynare menjalankan clear all di workspace base, jadi hasil tiap run
%   dibaca dari file .mat, bukan dari variabel di memori.
delete(fullfile('output','mat','model01_results_D*.mat'));                     % buang hasil lama
dynare M01 -DDCASE=50 noclearall nograph
dynare M01 -DDCASE=70 noclearall nograph

%  --- 2. Muat hasil --------------------------------------------------------
cases  = [50 70];
colors = {[0.000 0.447 0.741], [0.850 0.100 0.100]};   % biru, merah
need   = {'IRF','REC','SSV','vnames','labels','CEV','WA','Wss','zP','KY','chi0'};
R      = cell(1, numel(cases));
for j = 1:numel(cases)
    R{j} = load(fullfile('output','mat',sprintf('model01_results_D%d.mat', cases(j))));
    miss = setdiff(need, fieldnames(R{j}));
    if ~isempty(miss)
        error('File D%d tidak lengkap (%s): periksa M01.mod.', ...
              cases(j), strjoin(miss, ', '));
    end
end

%  --- 3. Tabel per skenario -----------------------------------------------
for j = 1:numel(cases)
    r = R{j};
    fprintf('\n=========================================================================\n');
    fprintf(' Model 01 - Skenario theta = %d%% GRDP  (zP = %.4f, chi0 = %.3f, K/Y = %.2f)\n', ...
            cases(j), r.zP, r.chi0, r.KY);
    fprintf('=========================================================================\n');
    fprintf('%-26s %10s %10s %8s %8s\n', 'Variabel', 'SS', 'Impact%', 'Rec(q)', 'Rec(y)');
    for k = 1:numel(r.vnames)
        fprintf('%-26s %10.4f %10.4f %8g %8.2f\n', r.labels{k}, ...
                r.SSV(k), r.IRF(1,k), r.REC(k), r.REC(k)/4);
    end
    fprintf('Welfare SS = %.4f, pascabencana = %.4f, CEV = %.4f%%\n', r.Wss, r.WA, r.CEV);

    Tab = table(r.labels(:), r.SSV(:), r.IRF(1,:)', r.REC(:), r.REC(:)/4, ...
          'VariableNames', {'Variabel','SS','Impact_pct','Rec_q','Rec_y'});
    writetable(Tab, fullfile('output','csv',sprintf('model01_table_D%d.csv', cases(j))));
end

%  --- 4. Grafik IRF gabungan: theta = 50% (biru) vs 70% (merah) -----------
Hplot = 800;                                   % horizon grafik (kuartal)
T     = 0:Hplot-1;
r0    = R{1};
fig   = figure('Color', 'w', 'Position', [100 100 1100 750]);
for k = 1:numel(r0.vnames)
    subplot(3,3,k); hold on;

    for j = 1:numel(cases)
        plot(T, R{j}.IRF(1:Hplot,k), 'Color', colors{j}, 'LineWidth', 1.6);
    end
    yline(0, 'k:');
    title(r0.labels{k}); xlabel('Kuartal setelah bencana'); ylabel('% dev.');
    grid on; xlim([0 Hplot-1]); box on;
end

%  legenda di panel kosong (3,3)
ax = subplot(3,3,9); hold(ax, 'on');
hl = gobjects(1, numel(cases));
for j = 1:numel(cases)                         % garis dummy khusus legenda
    hl(j) = plot(ax, NaN, NaN, 'Color', colors{j}, 'LineWidth', 1.6);
end
axis(ax, 'off');
legend(ax, hl, arrayfun(@(c) sprintf('\\theta = %d%% GRDP', c), cases, 'UniformOutput', false), ...
       'Location', 'west', 'FontSize', 11, 'Box', 'off');

print(fig, fullfile('output','img','model01_irf_D50_D70.png'), '-dpng', '-r150');

%  --- 5. Semi-elastisitas output terhadap theta (impact, % dev. dari SS) ---
%   Dijalankan terpisah dari skenario utama agar tabel & grafik tetap 50/70.
pairs = [29 31; 69 71];
for p = 1:size(pairs,1)
    for c = pairs(p,:)
        eval(sprintf('dynare M01 -DDCASE=%d noclearall nograph', c));
    end
end

fprintf('\n=========================================================================\n');
fprintf(' Semi-elastisitas output (impact) terhadap theta\n');
fprintf('=========================================================================\n');
for p = 1:size(pairs,1)
    lo = load(fullfile('output','mat',sprintf('model01_results_D%d.mat', pairs(p,1))));
    hi = load(fullfile('output','mat',sprintf('model01_results_D%d.mat', pairs(p,2))));
    iY = find(strcmp(lo.vnames, 'Y'));
    s  = (hi.IRF(1,iY) - lo.IRF(1,iY)) / (pairs(p,2) - pairs(p,1));
    fprintf('Sekitar theta = %d%%: %.4f %% SS per pp\n', mean(pairs(p,:)), s);
end
