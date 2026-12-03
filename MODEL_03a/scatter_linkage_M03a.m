%  =========================================================================
%   File        : scatter_linkage_M03a.m  (dulu scatter_linkage_m03.m)
%   Proyek      : Tesis MSc - Regional Economic Linkages and the Macroeconomic Effects of Large Natural Disasters
%   Penulis     : Andreas Syaloom Kurniawan
%   Versi       : 0.1
%   Dibuat      : 21 Oktober 2026
%   Diperbarui  : 21 Oktober 2026
%  =========================================================================
%   Environment : MATLAB R2025a, Dynare 7.2
%   Depends on  : M03a.mod            (dynare lewat evalc untuk 34 provinsi; M03a.mod sendiri memakai
%                                     post_M03a.m, ../param_common.mod, ../param_IRIO.mod)
%                 ../param_IRIO.mod  (dibaca sebagai teks: daftar provinsi + ukuran ketergantungan)
%                 output/mat/scatter_linkage_M03a.mat  (hanya bila RUN_MODELS = false)
%   Dependents  : - (skrip utama; dijalankan langsung dari MATLAB, tidak dipanggil file lain)
%   Output      : output/mat/scatter_linkage_M03a.mat    (tabel R + CFG)
%                 output/xlsx/scatter_linkage_M03a.xlsx
%                 output/img/scatter_<x>_respons.png dan scatter_<x>_pemulihan.png,
%                   x = imp_dep, exp_dep, alpha_d
%                 status per provinsi (ok/gagal, CEV d) di command window
%  =========================================================================
%   Deskripsi   : Scatter keterkaitan antarwilayah Model 03a
%                 - menjalankan Model 03a untuk seluruh 34 provinsi
%                 - ukuran ketergantungan impor/ekspor dibaca dari param_IRIO.mod
%                 - scatter ketergantungan & alpha_d terhadap respons wilayah d dan nd
%                 - scatter terhadap waktu pemulihan wilayah d
%   Catatan     : - Taruh file ini di folder yang sama dengan M03a.mod (MODEL_03a);
%                   param_IRIO.mod dibaca dari folder induk (satu tingkat di atas).
%                 - Daftar provinsi dan ukuran ketergantungan dibaca langsung dari
%                   param_IRIO.mod (tidak perlu file Excel kalibrasi).
%                 - Hasil tiap run diambil dari tabel yang dicetak post_M03a (diparse dari
%                   output command window), jadi tidak bergantung pada nama variabel
%                   internal post_M03a.
%                 - Loop dijalankan di dalam fungsi supaya variabel loop tidak tertimpa
%                   oleh driver Dynare (yang berjalan di base workspace).
%  =========================================================================

RUN_MODELS = true;                     % false = pakai hasil .mat terakhir
CFG.mod      = 'M03a';
CFG.dcase    = 70;                     % theta (% PDRB d)
CFG.shp      = 78;                     % shareP (%)
CFG.phirec   = 10;                     % phirec (%)
CFG.param    = fullfile('..','param_IRIO.mod');   % file IRIO bersama di MODEL_THESIS
CFG.out_mat  = fullfile('output','mat','scatter_linkage_M03a.mat');
CFG.out_xlsx = fullfile('output','xlsx','scatter_linkage_M03a.xlsx');

%  --- folder kerja = folder file ini; output ke output/{mat,xlsx,img} --------
here = fileparts(mfilename('fullpath'));  if ~isempty(here), cd(here); end
for od = {'mat','xlsx','img'}, if ~isfolder(fullfile('output',od{1})), mkdir(fullfile('output',od{1})); end, end

if RUN_MODELS
    R = run_all_provinces(CFG);
    save(CFG.out_mat, 'R', 'CFG');
else
    load(CFG.out_mat, 'R');
end
make_plots(R, CFG);


%% ========================================================================
%  Fungsi lokal
%  ========================================================================
%  --- run_all_provinces ---------------------------------------------------
%   Jalankan M03a untuk tiap provinsi di param_IRIO.mod (dynare lewat evalc),
%   parse tabel post_M03a dari output command window, hitung ukuran spillover
%   untuk wilayah nd, tulis xlsx. Keluaran: tabel R (satu baris per provinsi).
function R = run_all_provinces(CFG)
    D = linkage_measures(CFG.param);
    P.code = D.code; P.name = D.name;

    n = numel(P.code);
    lbl = {'VAd','Value added VA_d'; 'Cd','Consumption C_d';
           'KPd','Private capital K^P_d';
           'VAnd','Value added VA_{nd}'; 'Cnd','Consumption C_{nd}';
           'Y','National value added Y'};
    stat = {'ss','imp','pk','pkq','rec','recy'};

    R = D;                                       % tabel hasil
    for k = 1:size(lbl,1)
        for s = 1:numel(stat)
            R.([lbl{k,1} '_' stat{s}]) = nan(n,1);
        end
    end
    R.CEVd = nan(n,1); R.CEVnd = nan(n,1);
    R.maxdev_tail = nan(n,1); R.status = strings(n,1);

    for i = 1:n
        args = {CFG.mod, sprintf('-DPROV=%s', P.code(i)), ...
                sprintf('-DDCASE=%d', CFG.dcase), sprintf('-DSHP=%d', CFG.shp), ...
                sprintf('-DPHIREC=%d', CFG.phirec), 'noclearall', 'nograph'};
        fprintf('[%2d/%d] %-22s ... ', i, n, P.name(i));
        try
            txt = evalc('dynare(args{:})');
            for k = 1:size(lbl,1)
                v = parse_row(txt, lbl{k,2});
                for s = 1:numel(stat)
                    R.([lbl{k,1} '_' stat{s}])(i) = v(s);
                end
            end
            t = regexp(txt, 'CEV wilayah d = (\S+)%, CEV wilayah nd = (\S+)%', ...
                       'tokens', 'once');
            if ~isempty(t)
                R.CEVd(i) = str2double(t{1}); R.CEVnd(i) = str2double(t{2});
            end
            t = regexp(txt, 'maks\. deviasi = ([^\)\s]+)\)', 'tokens', 'once');
            if ~isempty(t), R.maxdev_tail(i) = str2double(t{1}); end
            R.status(i) = "ok";
            fprintf('ok (CEV d = %.3f%%)\n', R.CEVd(i));
        catch ME
            R.status(i) = "gagal: " + string(ME.message);
            fprintf('GAGAL: %s\n', ME.message);
        end
    end

    % --- ukuran turunan untuk wilayah nd (dinormalisasi guncangan d) ------
    % spillover = perubahan level nd (peak) / perubahan level d (impact)
    R.spill_VA = (R.VAnd_ss .* R.VAnd_pk) ./ (R.VAd_ss .* R.VAd_imp);
    R.spill_C  = (R.Cnd_ss  .* R.Cnd_pk ) ./ (R.Cd_ss  .* R.Cd_imp );
    R.CEVnd_per_s = R.CEVnd ./ R.s_d;

    writetable(R, CFG.out_xlsx);
    bad = R.status ~= "ok" | R.maxdev_tail > 1e-3;
    if any(bad)
        fprintf('\nPerlu dicek (gagal / belum konvergen di ekor horizon):\n');
        fprintf('  %s\n', R.name(bad));
    end
end


%  --- parse_row -----------------------------------------------------------
%   Ambil 6 angka (SS, Impact, Peak, Pk(q), Rec(q), Rec(y)) dari satu baris
%   tabel post_M03a yang berlabel 'label'; NaN bila baris tidak ditemukan.
function v = parse_row(txt, label)
    % Ambil 6 angka (SS, Impact, Peak, Pk, Rec q, Rec y) dari baris tabel.
    pat = ['^\s*' regexptranslate('escape', label) ...
           '\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s*$'];
    t = regexp(txt, pat, 'tokens', 'once', 'lineanchors');
    if isempty(t), v = nan(1,6); else, v = str2double(t); end
end


%  --- linkage_measures ----------------------------------------------------
%   Baca blok @#if/@#elseif PROV == xx di param_IRIO.mod (juta Rp) lalu hitung
%   per provinsi: s_d, ketergantungan impor (imp_dep) dan ekspor (exp_dep),
%   neraca VA (nx_va), alpha_d. Keluaran: tabel D (kode + nama provinsi).
function D = linkage_measures(f)
    % Ketergantungan impor/ekspor antarwilayah dan ukuran wilayah, dibaca
    % dari blok @#if/@#elseif PROV == xx di param_IRIO.mod (juta Rp).
    txt = fileread(f);
    [tok, st] = regexp(txt, '^\s*@#(?:else)?if\s+PROV\s*==\s*(\d+)', ...
                       'tokens', 'start', 'lineanchors');
    en = regexp(txt, '^\s*@#else\s', 'start', 'once', 'lineanchors');
    if isempty(st) || isempty(en)
        error('Blok provinsi tidak ditemukan di %s.', f);
    end
    st(end+1) = en;
    n = numel(tok);
    vars = {'XMdd','XMdnd','XMndd','XMndnd','FDdd','FDdnd','FDndd','FDndnd', ...
            'VAd0','VAnd0','alpha_d','alpha_nd'};

    D = table();
    D.code = strings(n,1); D.name = strings(n,1);
    V = nan(n, numel(vars));
    for i = 1:n
        blk = txt(st(i):st(i+1)-1);
        D.code(i) = string(tok{i}{1});
        nm = regexp(blk, 'REGNAME\s*=\s*"([^"]+)"', 'tokens', 'once');
        if ~isempty(nm), D.name(i) = string(nm{1}); else, D.name(i) = D.code(i); end
        for k = 1:numel(vars)
            t = regexp(blk, ['^\s*' vars{k} '\s*=\s*([-\d.eE+]+)\s*;'], ...
                       'tokens', 'once', 'lineanchors');
            if isempty(t)
                error('%s tidak ditemukan untuk PROV = %s.', vars{k}, D.code(i));
            end
            V(i,k) = str2double(t{1});
        end
    end
    g = @(name) V(:, strcmp(vars, name));

    use_d = g('XMdd') + g('XMndd') + g('FDdd') + g('FDndd');  % total penggunaan di d
    Q_d   = g('XMdd') + g('XMdnd') + g('FDdd') + g('FDdnd');  % output d
    D.s_d     = g('VAd0') ./ (g('VAd0') + g('VAnd0'));
    D.imp_dep = (g('XMndd') + g('FDndd')) ./ use_d;   % pangsa penggunaan d dari nd
    D.exp_dep = (g('XMdnd') + g('FDdnd')) ./ Q_d;     % pangsa output d ke nd
    D.nx_va   = (g('VAd0') - (g('FDdd') + g('FDndd'))) ./ g('VAd0');
    D.alpha_d = g('alpha_d');
end


%  --- make_plots ----------------------------------------------------------
%   Gambar scatter 2x3 (respons d & nd) dan 1x3 (waktu pemulihan d) terhadap
%   imp_dep, exp_dep, alpha_d; simpan PNG 300 dpi di output/img.
function make_plots(R, CFG)
    ok = R.status == "ok";
    R  = R(ok,:);
    X  = {'imp_dep', 'Ketergantungan impor (%)';
          'exp_dep', 'Ketergantungan ekspor (%)';
          'alpha_d', 'Pangsa kapital dalam VA, \alpha_d (%)'};

    % Panel 2x3: baris d (impact & CEV), baris nd (spillover & CEV)
    Y = {'VAd_imp',     'VA_d impact (%)';
         'Cd_imp',      'C_d impact (%)';
         'CEVd',        'CEV_d (%)';
         'spill_VA',    'Spillover VA (\DeltaVA_{nd}/\DeltaVA_d)';
         'spill_C',     'Spillover C (\DeltaC_{nd}/\DeltaC_d)';
         'CEVnd_per_s', 'CEV_{nd} / s_d'};
    % Panel 1x3: waktu pemulihan wilayah d
    Yrec = {'VAd_rec', 'Pemulihan VA_d (kuartal)';
            'Cd_rec',  'Pemulihan C_d (kuartal)';
            'KPd_rec', 'Pemulihan K^P_d (kuartal)'};

    for a = 1:size(X,1)
        x = 100 * R.(X{a,1});
        figure('Name', sprintf('%s - respons', X{a,1}), 'Color', 'w');
        tl = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
        for b = 1:size(Y,1)
            nexttile; scatter_panel(x, R.(Y{b,1}), R, X{a,2}, Y{b,2});
        end
        title(tl, sprintf('Model 03a, \\theta = %d%% PDRB d (34 provinsi)', CFG.dcase));
        exportgraphics(gcf, fullfile('output','img',sprintf('scatter_%s_respons.png', X{a,1})), 'Resolution', 300);

        figure('Name', sprintf('%s - pemulihan', X{a,1}), 'Color', 'w');
        tl = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
        for b = 1:size(Yrec,1)
            nexttile; scatter_panel(x, R.(Yrec{b,1}), R, X{a,2}, Yrec{b,2});
        end
        title(tl, sprintf('Waktu pemulihan wilayah d, \\theta = %d%%', CFG.dcase));
        exportgraphics(gcf, fullfile('output','img',sprintf('scatter_%s_pemulihan.png', X{a,1})), 'Resolution', 300);
    end
end


%  --- scatter_panel -------------------------------------------------------
%   Satu panel scatter: titik + label kode provinsi, garis tren OLS, dan
%   korelasi Spearman (rho_S, n) di pojok kiri atas.
function scatter_panel(x, y, R, xl, yl)
    % Titik polos, label kode provinsi, dan garis tren (regresi OLS).
    plot(x, y, 'o', 'MarkerSize', 4, 'MarkerFaceColor', [0.2 0.2 0.2], ...
         'MarkerEdgeColor', [0.2 0.2 0.2]);
    hold on; grid on; box on;
    text(x, y, "  " + R.code, 'FontSize', 7);
    ok = ~isnan(x) & ~isnan(y);
    if sum(ok) >= 3
        b  = polyfit(x(ok), y(ok), 1);
        xs = linspace(min(x(ok)), max(x(ok)), 50);
        plot(xs, polyval(b, xs), 'r-', 'LineWidth', 1);
    end
    text(0.03, 0.95, sprintf('\\rho_S = %.2f (n = %d)', spearman(x, y), sum(ok)), ...
         'Units', 'normalized', 'FontSize', 8, 'VerticalAlignment', 'top', ...
         'BackgroundColor', 'w');
    xlabel(xl); ylabel(yl, 'Interpreter', 'tex');
    hold off;
end


%  --- spearman ------------------------------------------------------------
%   Korelasi peringkat Spearman tanpa Statistics Toolbox; NaN bila n < 3.
function r = spearman(x, y)
    % Korelasi peringkat Spearman tanpa Statistics Toolbox.
    ok = ~isnan(x) & ~isnan(y);
    if sum(ok) < 3, r = NaN; return; end
    c = corrcoef(rank_avg(x(ok)), rank_avg(y(ok)));
    r = c(1,2);
end


%  --- rank_avg ------------------------------------------------------------
%   Peringkat data dengan rata-rata peringkat untuk nilai kembar (ties).
function r = rank_avg(v)
    % Peringkat dengan rata-rata untuk nilai kembar.
    [s, idx] = sort(v(:));
    r = zeros(numel(v),1); r(idx) = 1:numel(v);
    [u, ~, g] = unique(s);
    if numel(u) < numel(s)
        m = accumarray(g, (1:numel(s))', [], @mean);
        r(idx) = m(g);
    end
end