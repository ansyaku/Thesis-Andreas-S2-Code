%  =========================================================================
%   File        : M04b.mod  (dulu MODEL_04c/M04c.mod)
%   Proyek      : Tesis MSc - DSGE Bencana Alam Besar di Indonesia
%   Penulis     : Andreas Syaloom Kurniawan
%   Versi       : 3.0-c1 (dari M04a.mod v3.0)
%   Dibuat      : 24 Oktober 2026
%   Diperbarui  : 24 Oktober 2026
%  =========================================================================
%   Environment : MATLAB R2025a, Dynare 7.2
%   Depends on  : ../param_IRIO.mod  (@#include; data provinsi PROV + alpha_d, alpha_nd)
%                 calib_phi_M04b.m   (di folder yang sama; M_ = calib_phi_M04b(M_))
%                 post_M04b.m        (di folder yang sama; dipanggil di baris terakhir)
%                 (TIDAK meng-include ../param_common.mod: parameter bersama dan default macro
%                  DCASE, SHP, PHIREC ditulis langsung di file ini; jaga agar tetap sama)
%   Dependents  : run_M04b.m : dynare('M04b', '-DPROV=..', '-DDCASE=..', '-DXI=..', '-DWO=..',
%                              '-DLAMUP=..', '-DCAP=..', '-DHL=..', '-DKAP=..', '-DSHP=..',
%                              '-DPHIREC=..', 'noclearall', 'nograph')
%                 verify_M04b.py mereplikasi model ini di Python (tidak memanggil file ini)
%   Output      : model04b_results_P{PROV}_D{DCASE}_S{SHP}_R{PHIREC}_X{XI}_W{WO}_L{LAMUP}_C{CAP}_H{HL}_K{KAP}.mat
%                   (lewat post_M04b.m; disimpan di folder kerja MODEL_04b, bukan output/mat)
%                 ringkasan kalibrasi phi; cek IRIO/SS/Walras, tabel per tipe RT, laporan batas
%                 jam kerja, CEV per tipe & wilayah di command window (post_M04b.m)
%                 file kerja Dynare (+M04b/, M04b/, M04b.log)
%  =========================================================================
%   Deskripsi   : Model 04b - Model 04a + batas atas jam kerja untuk SEMUA
%                 tipe rumah tangga (Ricardian dan HtM, kedua wilayah):
%                   L_x,j,t <= Lmax_x,j,t = (1 + hL) L_x,j,ss chi_j,t^kappaL
%                 - kalau batas mengikat, muncul harga bayangan muL >= 0 di
%                   FOC kerja: phi L^nu (1 + muL) = w C^(-sigma)
%                 - complementarity (muL >= 0, slack >= 0, muL*slack = 0)
%                   ditulis sebagai persamaan Fischer-Burmeister, sama dengan
%                   batas impor mu_d di M03b -> solver perfect foresight biasa
%                 - dalam praktik batas hanya mengikat untuk tipe yang ingin
%                   menambah jam paling banyak (HtM)
%                 - CAP = 0 -> muL = 0 di semua periode (harus = M04a persis)
%                 Sisanya identik dengan Model 04a:
%                 Model 04a - dua wilayah (IRIO 2016, data dari param_IRIO.mod),
%                 dua tipe rumah tangga: Ricardian (menabung lewat kapital
%                 privat) dan hand-to-mouth (HtM); perfect foresight.
%                 Dua varian lewat macro XI:
%                   Model 04a1 (XI = 0): Ricardian tanpa utang
%                   Model 04a2 (XI > 0): Ricardian wajib membiayai porsi xi
%                     dari kapital privat dengan kredit beragunan dari
%                     perantara di luar perekonomian (D = xi K^P, bunga r^L)
%   Cara jalan  : run_M04b.m  (skenario 04a1/04a2 x tanpa/dengan batas jam kerja)
%                 atau satu skenario:
%                 dynare M04b [-DPROV=12] [-DDCASE=50] [-DXI=0] [-DCAP=1] [-DHL=5] [-DKAP=0]
%   Macro       : PROV     = kode BPS provinsi wilayah bencana, default 11
%                            (34 provinsi; lihat param_IRIO.mod)
%                 DCASE    = theta (%), default 70
%                 SHP      = porsi kerusakan privat (%), default 78
%                 PHIREC   = kecepatan rekonstruksi (%), default 10
%                 XI       = porsi K^P yang dibiayai kredit, permil (1/1000);
%                            0 -> Model 04a1, 26 (default) -> Model 04a2
%                            (xi = 0,026; kredit/PDB = 10%)
%                 LAMUP    = 1 (default): pangsa HtM naik ke lampk saat
%                            bencana; 0: pangsa HtM tetap lambar
%                 WO       = porsi utang atas agunan yang hancur yang dihapus
%                            (%), default 0; tidak berpengaruh bila XI = 0
%                 CAP      = 1 (default): batas jam kerja aktif; 0: tanpa
%                            batas (identik dengan M04a)
%                 HL       = ruang kenaikan jam kerja di atas SS sendiri (%),
%                            hL = HL/100, default 5
%                 KAP      = kappaL x 100, default 0 (batas konstan). KAP > 0:
%                            batas ikut menyusut dengan chi_d (waktu kerja yang
%                            tersedia turun karena korban, pengungsian, tempat
%                            kerja hancur) lalu pulih dengan rhochi. Hati-hati:
%                            chi0 Aceh jauh di bawah 1, jadi KAP besar membuat
%                            batas mengikat juga untuk Ricardian
%                 (default semua macro di atas didefinisikan di file ini, bukan di
%                  param_common.mod)
%  -------------------------------------------------------------------------
%   Struktur:
%     - Ricardian (pangsa 1-lam): Euler, FOC kerja, memiliki K^P dan
%       perusahaan, membayar seluruh pajak wilayah (tau = T_j/(1-lam));
%       risk-sharing penuh dalam keluarga Ricardian (burden & benefit
%       sharing saat RT berpindah tipe)
%     - HtM (pangsa lam): C_m = w L_m, phi L_m^(nu+sigma) = w^(1-sigma)
%     - lam_d = lambar + (lampk - lambar)(KP_ss - KPtil_d)/(zP KP_ss);
%       lam_nd = lambar
%     - Kredit (04a2): D_j = xi K^P_j (Persamaan binding_collateral);
%       bunga S_j = r^L D_j(-1); arus bersih ke perantara NF_j = S_j - dD_j
%       dicatat sebagai penggunaan barang final di wilayah j
%     - Euler: (1-xi) C_n^-s = beta C_n(+1)^-s [r^K(+1) + 1 - delta - xi(1+r^L)]
%     - rK_ss = 1/beta - 1 + delta + xi(1 + r^L - 1/beta)  (Persamaan rk_ss)
%     - alpha per wilayah (alpha_d, alpha_nd), sama dengan M03a:
%       sPdbar/sPndbar = 1 - eG/alpha_j dan omegaK_d/omegaK_nd per wilayah
%     - Guncangan identik di 04a1 dan 04a2: fraksi K^P yang hancur dihitung
%       terhadap K^P_ss tanpa kredit (KP0dbar)
%     - phi_j dikalibrasi numerik (calib_phi_M04b.m) agar jam kerja agregat
%       steady state = Lbar di kedua wilayah
%     - Kesejahteraan & CEV per tipe dan per wilayah (Persamaan
%       welfare_type, welfare_region, cev_closed)
%   Riwayat     : menggantikan M04.mod v1.0 dan M05.mod v1.1-2.4
%  =========================================================================

@#ifndef PROV
@#define PROV = 11
@#endif
@#ifndef DCASE
@#define DCASE = 70
@#endif
@#ifndef SHP
@#define SHP = 78
@#endif
@#ifndef PHIREC
@#define PHIREC = 10
@#endif
@#ifndef XI
@#define XI = 26
@#endif
@#ifndef WO
@#define WO = 0
@#endif
@#ifndef LAMUP
@#define LAMUP = 1
@#endif
@#ifndef CAP
@#define CAP = 1
@#endif
@#ifndef HL
@#define HL = 5
@#endif
@#ifndef KAP
@#define KAP = 0
@#endif

var
  % --- wilayah bencana (d)
  C_d L_d Cn_d Ln_d Cm_d Lm_d lam_d tau_d D_d S_d NF_d
  KP_d KPtil_d KG_d KGtil_d K_d Q_d M_d VA_d w_d rK_d sP_d Pi_d
  IP_d Grec_d G_d T_d chi_d gap_d Un_d Um_d Wn_d Wm_d W_d
  % --- wilayah non-bencana (nd)
  C_nd L_nd Cn_nd Ln_nd Cm_nd Lm_nd tau_nd D_nd S_nd NF_nd
  KP_nd KPtil_nd KG_nd KGtil_nd K_nd Q_nd M_nd VA_nd w_nd rK_nd
  sP_nd Pi_nd IP_nd G_nd T_nd Un_nd Um_nd Wn_nd Wm_nd W_nd
  % --- arus barang final antarwilayah
  F_dd F_dnd F_ndd F_ndnd F_d F_nd wres
  % --- agregat nasional & pemerintah pusat
  Ttot Y C
  % --- 04b: harga bayangan & slack batas jam kerja (n = Ricardian, m = HtM)
  muLn_d muLm_d SLn_d SLm_d muLn_nd muLm_nd SLn_nd SLm_nd;

varexo e_zP e_zG e_chi;

parameters beta sigma nu deltaP deltaG alpha alpha_d alpha_nd Lbar eG rhoK xG phirec
           rhochi shareP theta lambar lampk xi rL wo
           muMdd muMdnd muMndd muMndnd muFdd muFdnd muFndd muFndnd
           Qdbar Qndbar Mdbar Mndbar aMd aMnd aKd aKnd aLd aLnd
           VAdbar VAndbar s_d s_nd rKbar sPdbar sPndbar omegaK_d omegaK_nd
           KPdbar KPndbar KGdbar KGndbar Kdbar Kndbar A_d A_nd
           Greg_d Greg_nd Gc_d TRbar Tbar Cdbar Cndbar phi_d phi_nd
           zP zG zbar chi0 KP0dbar
           hL kappaL epsFB;

%  =========================================================================
%   Kalibrasi
%  =========================================================================

%  --- preferensi & teknologi -------------------------------------------------
beta   = 0.995;     % faktor diskonto (kuartalan); r riil netral 2%/thn
sigma  = 2.0;       % kebalikan EIS
nu     = 0.508;     % kebalikan elastisitas Frisch (Sahminan dkk. 2017)
deltaP = 0.025;     % depresiasi kapital privat
deltaG = 0.015;     % depresiasi kapital publik
Lbar   = 0.37;      % jam kerja steady state, kedua wilayah (Sakernas)
eG     = 0.122;     % elastisitas VA thd kapital publik (Bom & Ligthart 2014)
rhoK   = -1;        % sigma_K = 0,5 -> komplemen (Chang dkk.)
xG     = 0.0315;    % belanja modal pemerintah / PDB, 2016
phirec = @{PHIREC}/100;  % kecepatan rekonstruksi (baseline 10% celah per kuartal)
rhochi = 0.90;      % persistensi pemulihan wedge (Marto dkk. 2018)
shareP = @{SHP}/100;     % porsi kerusakan privat (Bappenas 2005: 78%)
theta  = @{DCASE}/100;   % kerusakan / PDRB tahunan wilayah d
lambar = 0.22;      % pangsa HtM steady state, kedua wilayah (Tran dkk. 2024)
@#if LAMUP == 1
lampk  = 0.27;      % pangsa HtM di d saat bencana = lambar + 0,05 (Dartanto dkk. 2022)
@#else
lampk  = lambar;    % varian: pangsa HtM tetap lambar
@#endif
xi     = @{XI}/1000; % porsi K^P yang dibiayai kredit; 0 -> Model 04a1;
                    % 0,026 -> utang = 10% PDB tahunan
                    % (kalibrasi: D/PDB = xi*alpha*sP/(4 rK), Pers. rk_ss)
rL     = 0.0170;    % suku bunga pinjaman riil per kuartal = 0,0050 + 0,0120 (Pers. lending_rate);
                    % spread rata-rata kredit investasi - BI rate 2010-2025 = 4,79 pp/thn
wo     = @{WO}/100;  % porsi utang atas K^P yang hancur yang dihapus saat bencana
hL     = @{HL}/100;  % 04b: ruang kenaikan jam kerja di atas SS sendiri
kappaL = @{KAP}/100; % 04b: elastisitas batas jam kerja thd chi_d
epsFB  = 1e-14;      % 04b: penghalus Fischer-Burmeister (sama dengan M03b)

%  --- IRIO 2016, dua wilayah (juta Rp; param_IRIO.mod) -----------------------
%   XM = arus input antara, FD = arus barang final setelah penyesuaian
%   perdagangan luar negeri (F-hat); juga VAd0, VAnd0, alpha_d, alpha_nd, alpha
parameters XMdd XMdnd XMndd XMndnd FDdd FDdnd FDndd FDndnd VAd0 VAnd0
           Qd_raw Qnd_raw VA_raw;
@#include "../param_IRIO.mod"

%   output bruto (Q-hat) dan nilai tambah nasional
Qd_raw  = XMdd + XMdnd + FDdd + FDdnd;
Qnd_raw = XMndd + XMndnd + FDndd + FDndnd;
VA_raw  = Qd_raw + Qnd_raw - (XMdd + XMdnd + XMndd + XMndnd);

%   pangsa alokasi output (Persamaan rev_mu)
muMdd   = XMdd/Qd_raw;     muMdnd  = XMdnd/Qd_raw;
muFdd   = FDdd/Qd_raw;     muFdnd  = FDdnd/Qd_raw;
muMndd  = XMndd/Qnd_raw;   muMndnd = XMndnd/Qnd_raw;
muFndd  = FDndd/Qnd_raw;   muFndnd = FDndnd/Qnd_raw;

%   output bruto, dinormalisasi agar VA nasional = 1
Qdbar  = Qd_raw/VA_raw;
Qndbar = Qnd_raw/VA_raw;

%  --- pangsa faktor (Persamaan production) -----------------------------------
Mdbar   = muMdd*Qdbar  + muMndd*Qndbar;
Mndbar  = muMdnd*Qdbar + muMndnd*Qndbar;
aMd     = Mdbar/Qdbar;
aMnd    = Mndbar/Qndbar;
aKd     = alpha_d*(1-aMd);    aLd  = (1-alpha_d)*(1-aMd);     % pangsa kapital wilayah
aKnd    = alpha_nd*(1-aMnd);  aLnd = (1-alpha_nd)*(1-aMnd);
VAdbar  = Qdbar  - Mdbar;
VAndbar = Qndbar - Mndbar;
s_d     = VAdbar/(VAdbar + VAndbar);        % bobot d dalam VA nasional
s_nd    = 1 - s_d;

%  --- kapital (Persamaan KG_calib, KP_ss, omegaK_calib) ----------------------
rKbar    = 1/beta - 1 + deltaP + xi*(1 + rL - 1/beta);   % Persamaan rk_ss
sPdbar   = 1 - eG/alpha_d;                  % porsi privat pendapatan kapital d
sPndbar  = 1 - eG/alpha_nd;                 % idem nd
KPdbar   = aKd*sPdbar*Qdbar/rKbar;
KPndbar  = aKnd*sPndbar*Qndbar/rKbar;
KGdbar   = xG*VAdbar/deltaG;
KGndbar  = xG*VAndbar/deltaG;
%   omegaK per wilayah: dengan alpha berbeda, rasio KG/KP tidak lagi sama
omegaK_d  = (sPdbar/(1-sPdbar)*(KGdbar/KPdbar)^rhoK)
            / (1 + sPdbar/(1-sPdbar)*(KGdbar/KPdbar)^rhoK);
omegaK_nd = (sPndbar/(1-sPndbar)*(KGndbar/KPndbar)^rhoK)
            / (1 + sPndbar/(1-sPndbar)*(KGndbar/KPndbar)^rhoK);
Kdbar   = (omegaK_d*KPdbar^rhoK   + (1-omegaK_d)*KGdbar^rhoK  )^(1/rhoK);
Kndbar  = (omegaK_nd*KPndbar^rhoK + (1-omegaK_nd)*KGndbar^rhoK)^(1/rhoK);

%  --- skala produksi (Persamaan A_calib) --------------------------------------
A_d  = Qdbar /(Kdbar^aKd   * Lbar^aLd  * Mdbar^aMd);
A_nd = Qndbar/(Kndbar^aKnd * Lbar^aLnd * Mndbar^aMnd);

%  --- pemerintah (Persamaan Greg, Gc_calib, tax_ss) --------------------------
Greg_d  = xG*VAdbar;
Greg_nd = xG*VAndbar;
%   Posisi perdagangan antarwilayah d di steady state (IRIO):
%     defisit (serapan > VA) -> transfer fiskal bersih ke d lewat Gc_d
%                               (Persamaan Gc_calib; mis. Aceh, Otsus)
%     surplus (serapan < VA) -> arus pendapatan bersih keluar dari d,
%                               TRbar, dibayar RT d dan diterima RT nd
%                               (mis. DKI Jakarta, Jawa Timur, Riau)
Gc_d    = max((muFdd*Qdbar + muFndd*Qndbar) - VAdbar, 0)/(1 - s_d);
TRbar   = max(VAdbar - (muFdd*Qdbar + muFndd*Qndbar), 0);
Tbar    = Greg_d + Greg_nd + Gc_d;

%  --- konsumsi agregat wilayah (Persamaan regional_income_identity) ---------
%   C + I^P + NF + T = VA (+/- TRbar); di steady state NF = r^L xi K^P
Cdbar   = VAdbar  - deltaP*KPdbar  - rL*xi*KPdbar  - s_d*Tbar  - TRbar;
Cndbar  = VAndbar - deltaP*KPndbar - rL*xi*KPndbar - s_nd*Tbar + TRbar;

%  --- besaran guncangan (Persamaan destruction_calib, chi_impact) -----------
%   Fraksi yang hancur dihitung terhadap K^P_ss tanpa kredit (xi = 0), agar
%   guncangan (zP, zG, zbar, chi0) identik di Model 04a1 dan Model 04a2.
%   Untuk Model 04a1 KP0dbar = KPdbar.
KP0dbar = aKd*sPdbar*Qdbar/(1/beta - 1 + deltaP);   % K^P_ss bila xi = 0
zP   = shareP*theta*4*VAdbar/KP0dbar;
zG   = (1-shareP)*theta*4*VAdbar/KGdbar;
zbar = (zP*KP0dbar + zG*KGdbar)/(KP0dbar + KGdbar); % fraksi seluruh kapital d yang hancur
chi0 = 1 - zbar;

%  --- disutilitas kerja: dikalibrasi numerik ---------------------------------
%   phi_j dipilih agar (1-lambar) L_n + lambar L_m = Lbar di steady state.
%   Nilai awal di bawah hanya placeholder; calib_phi_M04b menimpanya.
phi_d  = 1;
phi_nd = 1;
M_ = calib_phi_M04b(M_);

%  =========================================================================
%   Model
%  =========================================================================
model;

  % ======================= WILAYAH BENCANA (d) ============================
  % --- Ricardian (per anggota): FOC kerja, Euler, anggaran keluarga
  phi_d*Ln_d^nu*(1 + muLn_d) = w_d*Cn_d^(-sigma);               // 04b: + harga bayangan batas jam
  (1-xi)*Cn_d^(-sigma) = beta*Cn_d(+1)^(-sigma)
                         *((1 - e_zP(+1))*(rK_d(+1) + 1 - deltaP) - xi*(1 + rL)*(1 - wo*e_zP(+1)));   // Pers. euler_collateral
  (1-lam_d)*Cn_d + KP_d + T_d + TRbar + S_d
      = (1-lam_d)*w_d*Ln_d + rK_d*KPtil_d + (1-deltaP)*KPtil_d + (D_d - D_d(-1)*(1 - wo*e_zP)) + Pi_d;
  tau_d = T_d/(1-lam_d);                                   // pajak per RT Ricardian

  % --- Kredit (Persamaan binding_collateral, debt_service, net_flow_intermediary)
  %     xi = 0 -> D = S = NF = 0 (Model 04a1)
  D_d  = xi*KP_d;
  S_d  = rL*D_d(-1)*(1 - wo*e_zP);                         // bunga atas utang pra-bencana (setelah hapus buku)
  NF_d = S_d - (D_d - D_d(-1)*(1 - wo*e_zP));

  % --- Hand-to-mouth (Persamaan htm_analytic)
  phi_d*Lm_d^(nu+sigma)*(1 + muLm_d) = w_d^(1-sigma);            // 04b: + harga bayangan batas jam
  Cm_d = w_d*Lm_d;

  % --- Pangsa HtM (Persamaan lambda_d) dan agregasi
  lam_d = lambar + (lampk - lambar)*(KPdbar - KPtil_d)/(zP*KPdbar);
  C_d   = (1-lam_d)*Cn_d + lam_d*Cm_d;
  L_d   = (1-lam_d)*Ln_d + lam_d*Lm_d;

  % --- Kapital
  KPtil_d = KP_d(-1)*(1 - e_zP);
  KGtil_d = KG_d(-1)*(1 - e_zG);
  KG_d    = (1-deltaG)*KGtil_d + Greg_d + Grec_d;
  K_d     = (omegaK_d*KPtil_d^rhoK + (1-omegaK_d)*KGtil_d^rhoK)^(1/rhoK);
  IP_d    = KP_d - (1-deltaP)*KPtil_d;

  % --- Wedge produktivitas
  chi_d = 1 - gap_d;
  gap_d = rhochi*gap_d(-1) + e_chi;

  % --- Perusahaan
  Q_d  = A_d*K_d^aKd*(chi_d*L_d)^aLd*M_d^aMd;
  M_d  = muMdd*Q_d + muMndd*Q_nd;                     // input antara dijatah
  VA_d = Q_d - M_d;
  sP_d = omegaK_d*(KPtil_d/K_d)^rhoK;
  w_d  = aLd*Q_d/L_d;
  rK_d = aKd*sP_d*Q_d/KPtil_d;
  Pi_d = Q_d - w_d*L_d - rK_d*KPtil_d - M_d;

  % --- Belanja pemerintah di d
  Grec_d = phirec*(KGdbar - KGtil_d);
  G_d    = Greg_d + Gc_d + Grec_d;
  T_d    = s_d*Ttot;

  % --- Kesejahteraan per tipe dan wilayah (Persamaan welfare_type, welfare_region)
  Un_d = Cn_d^(1-sigma)/(1-sigma) - phi_d*Ln_d^(1+nu)/(1+nu);
  Um_d = Cm_d^(1-sigma)/(1-sigma) - phi_d*Lm_d^(1+nu)/(1+nu);
  Wn_d = Un_d + beta*Wn_d(+1);
  Wm_d = Um_d + beta*Wm_d(+1);
  W_d  = lam_d*Um_d + (1-lam_d)*Un_d + beta*W_d(+1);

  % ===================== WILAYAH NON-BENCANA (nd) ==========================
  % --- Ricardian
  phi_nd*Ln_nd^nu*(1 + muLn_nd) = w_nd*Cn_nd^(-sigma);
  (1-xi)*Cn_nd^(-sigma) = beta*Cn_nd(+1)^(-sigma)*(rK_nd(+1) + 1 - deltaP - xi*(1 + rL));
  (1-lambar)*Cn_nd + KP_nd + T_nd - TRbar + S_nd
      = (1-lambar)*w_nd*Ln_nd + rK_nd*KPtil_nd + (1-deltaP)*KPtil_nd + (D_nd - D_nd(-1)) + Pi_nd;
  tau_nd = T_nd/(1-lambar);

  % --- Kredit
  D_nd  = xi*KP_nd;
  S_nd  = rL*D_nd(-1);
  NF_nd = S_nd - (D_nd - D_nd(-1));

  % --- Hand-to-mouth
  phi_nd*Lm_nd^(nu+sigma)*(1 + muLm_nd) = w_nd^(1-sigma);
  Cm_nd = w_nd*Lm_nd;

  % --- Agregasi (lam_nd = lambar, Persamaan lambda_nd)
  C_nd = (1-lambar)*Cn_nd + lambar*Cm_nd;
  L_nd = (1-lambar)*Ln_nd + lambar*Lm_nd;

  % --- Kapital (tidak terkena bencana)
  KPtil_nd = KP_nd(-1);
  KGtil_nd = KG_nd(-1);
  KG_nd    = (1-deltaG)*KGtil_nd + Greg_nd;
  K_nd     = (omegaK_nd*KPtil_nd^rhoK + (1-omegaK_nd)*KGtil_nd^rhoK)^(1/rhoK);
  IP_nd    = KP_nd - (1-deltaP)*KPtil_nd;

  % --- Perusahaan (chi_nd = 1)
  Q_nd  = A_nd*K_nd^aKnd*L_nd^aLnd*M_nd^aMnd;
  M_nd  = muMdnd*Q_d + muMndnd*Q_nd;
  VA_nd = Q_nd - M_nd;
  sP_nd = omegaK_nd*(KPtil_nd/K_nd)^rhoK;
  w_nd  = aLnd*Q_nd/L_nd;
  rK_nd = aKnd*sP_nd*Q_nd/KPtil_nd;
  Pi_nd = Q_nd - w_nd*L_nd - rK_nd*KPtil_nd - M_nd;

  % --- Belanja pemerintah di nd
  G_nd = Greg_nd;
  T_nd = s_nd*Ttot;

  % --- Kesejahteraan
  Un_nd = Cn_nd^(1-sigma)/(1-sigma) - phi_nd*Ln_nd^(1+nu)/(1+nu);
  Um_nd = Cm_nd^(1-sigma)/(1-sigma) - phi_nd*Lm_nd^(1+nu)/(1+nu);
  Wn_nd = Un_nd + beta*Wn_nd(+1);
  Wm_nd = Um_nd + beta*Wm_nd(+1);
  W_nd  = lambar*Um_nd + (1-lambar)*Un_nd + beta*W_nd(+1);

  % ================= 04b: BATAS ATAS JAM KERJA ==============================
  %   slack relatif thd SS sendiri: S = (1 + hL) chi^kappaL - L/L_ss >= 0
  %   (chi_nd = 1). Complementarity muL >= 0, S >= 0, muL*S = 0 ditulis
  %   sebagai satu persamaan Fischer-Burmeister.
  SLn_d  = (1 + hL)*chi_d^kappaL - Ln_d/STEADY_STATE(Ln_d);
  SLm_d  = (1 + hL)*chi_d^kappaL - Lm_d/STEADY_STATE(Lm_d);
  SLn_nd = (1 + hL) - Ln_nd/STEADY_STATE(Ln_nd);
  SLm_nd = (1 + hL) - Lm_nd/STEADY_STATE(Lm_nd);
@#if CAP == 1
  muLn_d  + SLn_d  - sqrt(muLn_d^2  + SLn_d^2  + epsFB) = 0;
  muLm_d  + SLm_d  - sqrt(muLm_d^2  + SLm_d^2  + epsFB) = 0;
  muLn_nd + SLn_nd - sqrt(muLn_nd^2 + SLn_nd^2 + epsFB) = 0;
  muLm_nd + SLm_nd - sqrt(muLm_nd^2 + SLm_nd^2 + epsFB) = 0;
@#else
  muLn_d  = 0;   muLm_d  = 0;                          // CAP = 0: tanpa batas (= M04a)
  muLn_nd = 0;   muLm_nd = 0;
@#endif

  % ================= ARUS BARANG FINAL ======================================
  F_dd   = muFdd*Q_d;
  F_dnd  = muFdnd*Q_d;
  F_ndd  = C_d + IP_d + G_d + NF_d - F_dd;            // impor d dari nd menutup permintaan d (Pers. 1553)
  F_ndnd = (1 - muMndd - muMndnd)*Q_nd - F_ndd;
  F_d    = F_dd + F_ndd;
  F_nd   = F_dnd + F_ndnd;
  wres   = F_nd - (C_nd + IP_nd + G_nd + NF_nd);      // cek Walras: harus = 0

  % ================= PEMERINTAH PUSAT & AGREGAT NASIONAL ===================
  Ttot = G_d + G_nd;
  Y    = VA_d + VA_nd;
  C    = C_d + C_nd;

end;

%  =========================================================================
%   Steady state (closed form, phi_j dari calib_phi_M04b)
%  =========================================================================
steady_state_model;

  % --- d: sisi produksi
  Q_d     = Qdbar;     M_d = Mdbar;     VA_d = VAdbar;
  L_d     = Lbar;      chi_d = 1;       gap_d = 0;
  KP_d    = KPdbar;    KPtil_d = KPdbar;
  KG_d    = KGdbar;    KGtil_d = KGdbar;
  K_d     = Kdbar;     sP_d = sPdbar;
  rK_d    = rKbar;     w_d = aLd*Qdbar/Lbar;
  Pi_d    = Qdbar - w_d*Lbar - rKbar*KPdbar - Mdbar;
  IP_d    = deltaP*KPdbar;
  Grec_d  = 0;         G_d = Greg_d + Gc_d;
  Ttot    = Tbar;      T_d = s_d*Tbar;
  % --- d: rumah tangga
  lam_d   = lambar;
  Lm_d    = (w_d^(1-sigma)/phi_d)^(1/(nu+sigma));
  Cm_d    = w_d*Lm_d;
  Ln_d    = (Lbar - lambar*Lm_d)/(1-lambar);
  Cn_d    = (Cdbar - lambar*Cm_d)/(1-lambar);
  C_d     = Cdbar;
  tau_d   = T_d/(1-lambar);
  D_d     = xi*KPdbar;     S_d = rL*xi*KPdbar;     NF_d = S_d;
  Un_d    = Cn_d^(1-sigma)/(1-sigma) - phi_d*Ln_d^(1+nu)/(1+nu);
  Um_d    = Cm_d^(1-sigma)/(1-sigma) - phi_d*Lm_d^(1+nu)/(1+nu);
  Wn_d    = Un_d/(1-beta);
  Wm_d    = Um_d/(1-beta);
  W_d     = (lambar*Um_d + (1-lambar)*Un_d)/(1-beta);

  % --- nd: sisi produksi
  Q_nd    = Qndbar;    M_nd = Mndbar;   VA_nd = VAndbar;
  L_nd    = Lbar;
  KP_nd   = KPndbar;   KPtil_nd = KPndbar;
  KG_nd   = KGndbar;   KGtil_nd = KGndbar;
  K_nd    = Kndbar;    sP_nd = sPndbar;
  rK_nd   = rKbar;     w_nd = aLnd*Qndbar/Lbar;
  Pi_nd   = Qndbar - w_nd*Lbar - rKbar*KPndbar - Mndbar;
  IP_nd   = deltaP*KPndbar;
  G_nd    = Greg_nd;   T_nd = s_nd*Tbar;
  % --- nd: rumah tangga
  Lm_nd   = (w_nd^(1-sigma)/phi_nd)^(1/(nu+sigma));
  Cm_nd   = w_nd*Lm_nd;
  Ln_nd   = (Lbar - lambar*Lm_nd)/(1-lambar);
  Cn_nd   = (Cndbar - lambar*Cm_nd)/(1-lambar);
  C_nd    = Cndbar;
  tau_nd  = T_nd/(1-lambar);
  D_nd    = xi*KPndbar;    S_nd = rL*xi*KPndbar;   NF_nd = S_nd;
  Un_nd   = Cn_nd^(1-sigma)/(1-sigma) - phi_nd*Ln_nd^(1+nu)/(1+nu);
  Um_nd   = Cm_nd^(1-sigma)/(1-sigma) - phi_nd*Lm_nd^(1+nu)/(1+nu);
  Wn_nd   = Un_nd/(1-beta);
  Wm_nd   = Um_nd/(1-beta);
  W_nd    = (lambar*Um_nd + (1-lambar)*Un_nd)/(1-beta);

  % --- arus barang & agregat
  F_dd    = muFdd*Qdbar;
  F_dnd   = muFdnd*Qdbar;
  F_ndd   = Cdbar + IP_d + G_d + NF_d - F_dd;
  F_ndnd  = (1 - muMndd - muMndnd)*Qndbar - F_ndd;
  F_d     = F_dd + F_ndd;
  F_nd    = F_dnd + F_ndnd;
  wres    = F_nd - (Cndbar + IP_nd + G_nd + NF_nd);
  Y       = VAdbar + VAndbar;
  C       = Cdbar + Cndbar;
  % --- 04b: batas tidak mengikat di SS
  muLn_d  = 0;   muLm_d  = 0;   SLn_d  = hL;   SLm_d  = hL;
  muLn_nd = 0;   muLm_nd = 0;   SLn_nd = hL;   SLm_nd = hL;

end;

steady;
check;

%  =========================================================================
%   Bencana di wilayah d pada t = 1 (tidak diantisipasi sebelumnya)
%  =========================================================================
shocks;
  var e_zP;  periods 1; values (zP);
  var e_zG;  periods 1; values (zG);
  var e_chi; periods 1; values (1-chi0);
end;

perfect_foresight_setup(periods=800);
perfect_foresight_solver;

%  =========================================================================
%   Pasca-pemrosesan: tabel per tipe RT, cek IRIO & Walras, CEV
%  =========================================================================
if ~oo_.deterministic_simulation.status, error('Perfect foresight solver gagal konvergen (%s, theta = %d%%, xi = %d permil, cap = %d, hL = %d%%).', '@{REGNAME}', @{DCASE}, @{XI}, @{CAP}, @{HL}); end
post_M04b(M_, oo_, @{PROV}, '@{REGNAME}', @{DCASE}, @{SHP}, @{PHIREC}, @{XI}, @{WO}, @{LAMUP}, @{CAP}, @{HL}, @{KAP});
