%  =========================================================================
%   File        : scatter_linkage_M03a_nolabel.m  (dulu scatter_linkage_M03_nolabel.m)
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
%                 output/xlsx/export_story_M03a.xlsx     (3 sheet: rantai per provinsi, tersil, regresi)
%                 output/xlsx/import_story_M03a.xlsx     (3 sheet: per provinsi, tersil, regresi)
%                 output/img/scatter_<x>_respons.png dan scatter_<x>_pemulihan.png,
%                   x = imp_dep, exp_dep, alpha_d
%                 status per provinsi + ringkasan narasi ekspor/impor di command window
%  =========================================================================
%   Deskripsi   : Scatter keterkaitan antarwilayah Model 03a (tanpa label)
%                 - menjalankan Model 03a untuk seluruh 34 provinsi
%                 - ukuran ketergantungan impor/ekspor dibaca dari param_IRIO.mod
%                 - scatter ketergantungan & alpha_d terhadap respons wilayah d dan nd
%                 - scatter terhadap waktu pemulihan wilayah d
%                 - export_story: rantai penularan lewat ekspor d -> nd
%                 - import_story: uji bahwa ketergantungan impor tidak menularkan guncangan
%   Catatan     : - Taruh file ini di folder yang sama dengan M03a.mod (MODEL_03a);
%                   param_IRIO.mod dibaca dari folder induk (satu tingkat di atas).
%                 - Daftar provinsi dan ukuran ketergantungan dibaca langsung dari
%                   param_IRIO.mod (tidak perlu file Excel kalibrasi).
%                 - Hasil tiap run diambil dari tabel yang dicetak post_M03a (diparse dari
%                   output command window), jadi tidak bergantung pada nama variabel
%                   internal post_M03a.
%                 - Loop dijalankan di dalam fungsi supaya variabel loop tidak tertimpa
%                   oleh driver Dynare (yang berjalan di base workspace).
%                 - Butuh post_M03a.m yang mencetak baris 'Shipments d \rightarrow nd'.
%                 - Jalankan dengan RUN_MODELS = true sekali, karena .mat lama belum
%                   memuat kolom Fdnd_*, Fndd_*, dan Mnd_*.
%  =========================================================================

RUN_MODELS = true;                     % false = pakai hasil .mat terakhir
CFG.mod      = 'M03a';
CFG.dcase    = 70;                     % theta (% PDRB d)
CFG.shp      = 78;                     % shareP (%)
CFG.phirec   = 10;                     % phirec (%)
CFG.param    = fullfile('..','param_IRIO.mod');   % file IRIO bersama di MODEL_THESIS
CFG.out_mat  = fullfile('output','mat','scatter_linkage_M03a.mat');
CFG.out_xlsx = fullfile('output','xlsx','scatter_linkage_M03a.xlsx');
CFG.out_story = fullfile('output','xlsx','export_story_M03a.xlsx');
CFG.out_imp   = fullfile('output','xlsx','import_story_M03a.xlsx');
CFG.example   = "11";                  % provinsi contoh di narasi (Aceh)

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
export_story(R, CFG);
import_story(R, CFG);


%% ========================================================================
%  Fungsi lokal
%  ========================================================================
%  --- run_all_provinces ---------------------------------------------------
%   Jalankan M03a untuk tiap provinsi di param_IRIO.mod (dynare lewat evalc),
%   parse tabel post_M03a (termasuk kiriman antarwilayah dan M_nd), hitung
%   ukuran spillover nd, tulis xlsx. Keluaran: tabel R (satu baris per provinsi).
function R = run_all_provinces(CFG)
    D = linkage_measures(CFG.param);
    P.code = D.code; P.name = D.name;

    n = numel(P.code);
    lbl = {'VAd','Value added VA_d'; 'Cd','Consumption C_d';
           'KPd','Private capital K^P_d';
           'Fdnd','Shipments d \rightarrow nd';
           'Fndd','Shipments nd \rightarrow d';
           'VAnd','Value added VA_{nd}'; 'Cnd','Consumption C_{nd}';
           'Mnd','Intermediate inputs M_{nd}';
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
            if isnan(R.Fdnd_imp(i))
                warning('Baris Shipments d->nd tidak ditemukan: pakai post_M03a.m terbaru.');
            end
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
%   per provinsi: s_d, imp_dep, exp_dep, nx_va, alpha_d, plus level VAd0 dan
%   VAnd0 (untuk ilustrasi besaran rupiah). Keluaran: tabel D.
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
    D.VAd0    = g('VAd0');                            % juta Rp, IRIO 2016
    D.VAnd0   = g('VAnd0');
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

%  --- export_story --------------------------------------------------------
%   Angka untuk narasi jalur penularan lewat ekspor d -> nd: tabel per provinsi,
%   rata-rata per tersil ketergantungan ekspor, regresi spillover (OLS HC1);
%   tulis export_story_M03a.xlsx (3 sheet) + ringkasan di command window.
function export_story(R, CFG)
    % Angka untuk narasi: ekspor d -> nd sebagai jalur penularan.
    % Rantai: VA_d turun -> kiriman d->nd turun -> M_nd turun -> VA_nd turun.
    R = R(R.status == "ok", :);
    n = height(R);

    % --- Sheet 1: rantai per provinsi, urut ketergantungan ekspor ---------
    T = table();
    T.code         = R.code;
    T.provinsi     = R.name;
    T.exp_dep_pct  = 100*R.exp_dep;          % % output d yang dikirim ke nd
    T.imp_dep_pct  = 100*R.imp_dep;
    T.s_d_pct      = 100*R.s_d;              % porsi d dalam VA nasional
    T.alpha_d_pct  = 100*R.alpha_d;
    T.VAd_imp      = R.VAd_imp;              % % dev, kuartal 0
    T.Fdnd_imp     = R.Fdnd_imp;             % % dev kiriman d->nd
    T.Mnd_imp      = R.Mnd_imp;              % % dev input antara nd
    T.VAnd_pk      = R.VAnd_pk;              % % dev puncak VA_nd
    T.VAnd_pkq     = R.VAnd_pkq;             % kuartal puncak VA_nd
    T.spill_Rp100  = 100*R.spill_VA;         % Rp VA_nd hilang per Rp100 VA_d hilang
    % level dalam miliar Rp, skala tahunan IRIO 2016 (ilustrasi besaran)
    T.dVAd_mlyRp   = R.VAd0  .* R.VAd_imp /100 /1e3;
    T.dVAnd_mlyRp  = R.VAnd0 .* R.VAnd_pk /100 /1e3;
    T = sortrows(T, 'exp_dep_pct', 'descend');
    writetable(T, CFG.out_story, 'Sheet', 'rantai_per_provinsi');

    % --- Sheet 2: rata-rata per tersil ketergantungan ekspor ---------------
    [~, ord] = sort(R.exp_dep);  rk = zeros(n,1);  rk(ord) = 1:n;
    grp = ceil(3*rk/n);  nm = ["rendah"; "sedang"; "tinggi"];
    stat = nan(3, 8);  cnt = zeros(3,1);
    for k = 1:3
        m = grp == k;  cnt(k) = sum(m);
        stat(k,:) = [100*min(R.exp_dep(m)), 100*max(R.exp_dep(m)), ...
                     mean(R.Fdnd_imp(m)), mean(R.Mnd_imp(m)), mean(R.VAnd_pk(m)), ...
                     mean(100*R.spill_VA(m)), median(100*R.spill_VA(m)), mean(100*R.s_d(m))];
    end
    G = [table(nm, cnt, 'VariableNames', {'tersil','n'}), array2table(stat, ...
         'VariableNames', {'exp_min_pct','exp_max_pct','Fdnd_imp','Mnd_imp','VAnd_pk', ...
                           'spill_Rp100_mean','spill_Rp100_median','s_d_pct_mean'})];
    writetable(G, CFG.out_story, 'Sheet', 'tersil_ekspor');

    % --- Sheet 3: regresi spillover (Rp per Rp100) -------------------------
    y  = 100*R.spill_VA;
    X1 = 100*R.exp_dep;
    Xa = [100*R.exp_dep, 100*R.imp_dep, 100*R.alpha_d, 100*R.s_d];
    names = ["konstanta"; "exp_dep_pct"; "imp_dep_pct"; "alpha_d_pct"; "s_d_pct"];
    [b1, se1] = ols_hc1(y, X1);
    [b2, se2] = ols_hc1(y, Xa);
    Reg = table([names(1:2); names], [repmat("bivariat",2,1); repmat("lengkap",5,1)], ...
                [b1; b2], [se1; se2], [b1./se1; b2./se2], ...
                'VariableNames', {'variabel','model','koef','se_HC1','t'});
    writetable(Reg, CFG.out_story, 'Sheet', 'regresi_spillover');

    % --- Ringkasan di command window --------------------------------------
    fprintf('\n================ Ekspor d -> nd sebagai jalur penularan ================\n');
    fprintf('Ketergantungan ekspor: %.1f%% s.d. %.1f%% (median %.1f%%)\n', ...
            min(T.exp_dep_pct), max(T.exp_dep_pct), median(T.exp_dep_pct));
    fprintf('Spillover VA: %.1f s.d. %.1f Rp per Rp100 VA_d (median %.1f)\n', ...
            min(T.spill_Rp100), max(T.spill_Rp100), median(T.spill_Rp100));
    fprintf('Spearman(exp_dep, spillover) = %.2f\n', spearman(X1, y));
    fprintf('\nPer tersil ketergantungan ekspor:\n'); disp(G);
    fprintf('Bivariat : +10 pp ekspor -> spillover %+.2f Rp/Rp100 (t = %.2f)\n', 10*b1(2), b1(2)/se1(2));
    fprintf('Lengkap  : +10 pp ekspor -> spillover %+.2f Rp/Rp100 (t = %.2f), kontrol impor, alpha_d, s_d\n', ...
            10*b2(2), b2(2)/se2(2));
    fprintf('\n3 provinsi ekspor tertinggi & terendah:\n');
    disp(T([1:3, end-2:end], {'provinsi','exp_dep_pct','Fdnd_imp','Mnd_imp','VAnd_pk','spill_Rp100'}));
    e = T(T.code == CFG.example, :);
    if ~isempty(e)
        fprintf(['Contoh %s: %.1f%% output dikirim ke nd. Saat VA_d turun %.2f%%, kiriman d->nd ', ...
                 'turun %.2f%%, input antara nd turun %.3f%%, VA_nd turun hingga %.4f%% (kuartal %d). ', ...
                 'Per Rp100 VA_d yang hilang, nd kehilangan Rp%.1f.\n'], e.provinsi, e.exp_dep_pct, ...
                 e.VAd_imp, e.Fdnd_imp, e.Mnd_imp, e.VAnd_pk, e.VAnd_pkq, e.spill_Rp100);
    end
    fprintf('Tabel lengkap: %s\n', CFG.out_story);
end


%  --- import_story --------------------------------------------------------
%   Uji bahwa ketergantungan impor (pasokan nd -> d) tidak menularkan guncangan:
%   tabel per provinsi, per tersil impor, regresi tiap hasil pada impor & ekspor
%   + kontrol; tulis import_story_M03a.xlsx (3 sheet) + ringkasan.
function import_story(R, CFG)
    % Bukti bahwa ketergantungan impor (pasokan nd -> d) tidak menularkan
    % guncangan: (1) kiriman nd -> d naik setelah bencana di semua provinsi,
    % (2) hasil per tersil impor tidak berubah sistematis, (3) koefisien
    % impor kecil & tidak signifikan setelah dikontrol, dibanding ekspor.
    R = R(R.status == "ok", :);
    n = height(R);

    % --- Sheet 1: per provinsi, urut ketergantungan impor ------------------
    T = table();
    T.code        = R.code;            T.provinsi    = R.name;
    T.imp_dep_pct = 100*R.imp_dep;     T.exp_dep_pct = 100*R.exp_dep;
    T.alpha_d_pct = 100*R.alpha_d;     T.s_d_pct     = 100*R.s_d;
    T.Fndd_imp    = R.Fndd_imp;        % % dev kiriman nd -> d (diharapkan > 0)
    T.VAd_imp     = R.VAd_imp;         T.Cd_imp      = R.Cd_imp;
    T.CEVd        = R.CEVd;            T.VAd_rec_y   = R.VAd_rec/4;
    T.spill_Rp100 = 100*R.spill_VA;    T.CEVnd_per_s = R.CEVnd_per_s;
    T = sortrows(T, 'imp_dep_pct', 'descend');
    writetable(T, CFG.out_imp, 'Sheet', 'per_provinsi');

    % --- Sheet 2: rata-rata per tersil ketergantungan impor ----------------
    [~, ord] = sort(R.imp_dep);  rk = zeros(n,1);  rk(ord) = 1:n;
    grp = ceil(3*rk/n);  nm = ["rendah"; "sedang"; "tinggi"];
    Y = {'Fndd_imp', R.Fndd_imp;  'VAd_imp', R.VAd_imp;  'Cd_imp', R.Cd_imp;
         'CEVd', R.CEVd;  'VAd_rec_y', R.VAd_rec/4;  'spill_Rp100', 100*R.spill_VA;
         'CEVnd_per_s', R.CEVnd_per_s;  'alpha_d_pct', 100*R.alpha_d};
    stat = nan(3, 2 + size(Y,1));  cnt = zeros(3,1);
    for k = 1:3
        m = grp == k;  cnt(k) = sum(m);
        stat(k,1:2) = 100*[min(R.imp_dep(m)), max(R.imp_dep(m))];
        for j = 1:size(Y,1), stat(k,2+j) = mean(Y{j,2}(m)); end
    end
    G = [table(nm, cnt, 'VariableNames', {'tersil','n'}), array2table(stat, ...
         'VariableNames', [{'imp_min_pct','imp_max_pct'}, Y(:,1)'])];
    writetable(G, CFG.out_imp, 'Sheet', 'tersil_impor');

    % --- Sheet 3: regresi tiap hasil pada impor & ekspor + kontrol --------
    %   hasil = b0 + b1 imp_dep + b2 exp_dep + b3 alpha_d + b4 s_d  (dalam pp)
    Xc = [100*R.imp_dep, 100*R.exp_dep, 100*R.alpha_d, 100*R.s_d];
    outc = {'VAd_imp', R.VAd_imp;  'Cd_imp', R.Cd_imp;  'CEVd', R.CEVd;
            'VAd_rec_y', R.VAd_rec/4;  'spill_Rp100', 100*R.spill_VA;
            'CEVnd_per_s', R.CEVnd_per_s};
    m = size(outc,1);
    Reg = table(strings(m,1), nan(m,1), nan(m,1), nan(m,1), nan(m,1), nan(m,1), ...
                nan(m,1), nan(m,1), nan(m,1), nan(m,1), 'VariableNames', ...
                {'hasil','rata2','sd','imp_10pp','imp_t','imp_ci_lo','imp_ci_hi', ...
                 'exp_10pp','exp_t','rho_S_imp'});
    for j = 1:m
        y = outc{j,2};
        [b, se] = ols_hc1(y, Xc);
        Reg.hasil(j)     = outc{j,1};
        Reg.rata2(j)     = mean(y, 'omitnan');   Reg.sd(j) = std(y, 'omitnan');
        Reg.imp_10pp(j)  = 10*b(2);              Reg.imp_t(j) = b(2)/se(2);
        Reg.imp_ci_lo(j) = 10*(b(2) - 2.05*se(2));   % t kritis 5%, df = 29
        Reg.imp_ci_hi(j) = 10*(b(2) + 2.05*se(2));
        Reg.exp_10pp(j)  = 10*b(3);              Reg.exp_t(j) = b(3)/se(3);
        Reg.rho_S_imp(j) = spearman(100*R.imp_dep, y);
    end
    writetable(Reg, CFG.out_imp, 'Sheet', 'regresi_impor');

    % --- Ringkasan di command window --------------------------------------
    fprintf('\n============ Impor nd -> d: apakah ikut menularkan guncangan? ============\n');
    fprintf('Ketergantungan impor: %.1f%% s.d. %.1f%% (median %.1f%%)\n', ...
            min(T.imp_dep_pct), max(T.imp_dep_pct), median(T.imp_dep_pct));
    fprintf('Kiriman nd -> d saat bencana: %+.2f%% s.d. %+.2f%% (naik di %d dari %d provinsi)\n', ...
            min(R.Fndd_imp), max(R.Fndd_imp), sum(R.Fndd_imp > 0), n);
    fprintf('\nPer tersil ketergantungan impor:\n'); disp(G);
    fprintf(['Efek +10 pp impor (kontrol ekspor, alpha_d, s_d), dibanding sebaran hasil (sd)\n', ...
             'dan efek +10 pp ekspor:\n']);
    disp(Reg);
    fprintf('Tabel lengkap: %s\n', CFG.out_imp);
end


%  --- ols_hc1 -------------------------------------------------------------
%   OLS dengan konstanta dan galat baku robust heteroskedastisitas (HC1),
%   tanpa toolbox. Keluaran: koefisien b dan galat baku se.
function [b, se] = ols_hc1(y, X)
    % OLS dengan konstanta dan galat baku robust HC1 (tanpa toolbox).
    ok = all(~isnan([y X]), 2);
    y = y(ok);  X = [ones(sum(ok),1) X(ok,:)];
    [n, k] = size(X);
    b  = X \ y;
    e  = y - X*b;
    XI = inv(X'*X);
    V  = XI * (X' * (X .* e.^2)) * XI * n/(n-k);
    se = sqrt(diag(V));
end
