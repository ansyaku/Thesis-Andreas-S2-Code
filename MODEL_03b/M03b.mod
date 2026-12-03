%  =========================================================================
%   File        : M03b.mod
%   Proyek      : Tesis MSc - Regional Economic Linkages and the Macroeconomic Effects of Large Natural Disasters
%   Penulis     : Andreas Syaloom Kurniawan
%   Versi       : 0.6 (03b)
%   Dibuat      : 24 Oktober 2026 (dari M03a.mod v0.1)
%   Diperbarui  : 24 Oktober 2026
%  =========================================================================
%   Environment : MATLAB R2025a, Dynare 7.2
%   Depends on  : ../param_common.mod  (@#define KAPPUB = 1 lalu @#include; blok A + B)
%                 ../param_IRIO.mod    (@#include; data provinsi PROV + alpha_d, alpha_nd)
%                 post_M03b.m          (dipanggil di baris terakhir untuk pasca-pemrosesan)
%   Dependents  : run_M03b.m : dynare('M03b', '-DPROV=..', '-DDCASE=..', '-DSHP=..', '-DPHIREC=..',
%                              '-DETA=..', '-DHM=..', '-DCAPM=..', 'noclearall', 'nograph')
%   Output      : output/mat/model03b_results_P{PROV}_D{DCASE}_S{SHP}_R{PHIREC}_E{ETA}_H{HM}_C{CAPM}.mat
%                   (lewat post_M03b.m)
%                 cek IRIO/SS/Walras/batas kapasitas, tabel, CEV di command window (post_M03b.m)
%                 file kerja Dynare (+M03b/, M03b/, M03b.log)
%  =========================================================================
%   Deskripsi   : Model 03b - Model 03a + batas kapasitas impor wilayah d
%                 - kiriman barang final nd -> d (F_ndd) dibatasi kapasitas
%                   logistik yang ikut rusak: Fcap_d = (1+hM) F_ndd,ss kap_d,
%                   kap_d = (KGtil_d / KG_d,ss)^etaM
%                 - kalau batas mengikat, muncul harga kelangkaan mu_d >= 0
%                   pada semua barang final di d (C, I, G); sewa kelangkaan
%                   atas F_ndd mengalir ke nd, atas F_dd ke rumah tangga d
%                 - input antara dari nd juga dipotong kap_d (CAPM = 1, default);
%                   CAPM = 0 -> hanya barang final yang dibatasi
%                 - complementarity (mu_d >= 0, slack >= 0) ditulis sebagai
%                   persamaan Fischer-Burmeister -> solver perfect foresight biasa
%                 Sisanya identik dengan Model 03a:
%                 - wilayah d = provinsi bencana (macro PROV), nd = sisa Indonesia
%                 - input antara & barang final antarwilayah dengan pangsa tetap IRIO
%                 - satu rumah tangga representatif per wilayah, tenaga kerja tidak berpindah
%                 - kapital privat & publik (CES) per wilayah
%                 - pemerintah pusat dengan pajak lump-sum nasional
%                 - perfect foresight, bencana hanya di wilayah d
%                 - pasca-pemrosesan lewat post_M03b.m
%   Cara jalan  : run_M03b.m  (loop etaM, tabel + grafik)
%                 atau satu skenario: dynare M03b [-DPROV=11 -DETA=50]
%   Macro       : PROV   = kode provinsi BPS untuk wilayah d, default di
%                          param_IRIO.mod (11 = Aceh)
%                 DCASE  = theta (%), default 70  (default DCASE, SHP,
%                          PHIREC di param_common.mod)
%                 SHP    = porsi kerusakan privat (%), default 78
%                 PHIREC = kecepatan rekonstruksi (%), default 10
%                 ETA    = etaM x 100, elastisitas kapasitas thd K^G_d, default 50
%                 HM     = cadangan kapasitas di SS (%), default 0
%                          (HM besar, mis. 100, + ETA=0 -> batas tak pernah
%                          mengikat -> harus sama persis dengan M03a)
%                 CAPM   = 1: input antara nd -> d juga dikali kap_d, default 1
%                 PERIODS = panjang simulasi, default 600
%                 RENTND = 0 (default): premi atas kiriman nd -> d adalah biaya
%                          logistik riil; 1: premi jadi pendapatan RT nd (v0.4)
%   Riwayat     : v0.5: produsen d menerima harga lokal 1+mu_d atas F_dd (pd_d);
%                       premi atas F_ndd jadi biaya logistik (TC_nd), bukan transfer ke nd
%                       ETA = 0 -> mu_d = 0 dan solver biasa (cek: harus = M03a)
%  -------------------------------------------------------------------------
%   Struktur (mengikuti master_review, Bab 3, dengan lambda = 0, xi = 0):
%     - Produksi bruto  Q_j = A_j K_j^aK_j (chi_j L_j)^aL_j M_j^aM_j
%     - Input antara    M_j = sum_k muM_kj Q_k   (pangsa tetap IRIO)
%     - Barang final    F_d->j = muF_dj Q_d ; F_nd->d menutup permintaan d;
%                       F_nd->nd residual; pasar nd clear lewat Walras
%     - Rumah tangga    satu per wilayah, hanya memiliki K^P wilayahnya,
%                       tenaga kerja tidak berpindah antarwilayah
%     - Pemerintah      Greg_j = x VA_j, Gc_d (transfer fiskal bersih ke d),
%                       Grec_d = phirec (KG_d,ss - KGtil_d),
%                       T = sum G, dibayar wilayah j sebesar s_j T
%     - Bencana         theta -> zP, zG (Eq. destruction_calib, VA_d);
%                       chi0 = 1 - zbar (rata-rata zP, zG tertimbang stok)
%  =========================================================================

@#ifndef ETA
  @#define ETA = 50
@#endif
@#ifndef HM
  @#define HM = 0
@#endif
@#ifndef CAPM
  @#define CAPM = 1
@#endif
@#ifndef PERIODS
  @#define PERIODS = 600
@#endif
@#ifndef RENTND
  @#define RENTND = 0
@#endif

var
  % --- wilayah bencana (d)
  C_d L_d KP_d KPtil_d KG_d KGtil_d K_d Q_d M_d VA_d w_d rK_d sP_d Pi_d
  IP_d Grec_d G_d T_d chi_d gap_d U_d W_d
  % --- 03b: kapasitas impor, batas, harga kelangkaan, G riil
  kap_d Fcap_d mu_d Greal_d S_d pd_d TC_nd wc_d rKc_d
  % --- wilayah non-bencana (nd)
  C_nd L_nd KP_nd KPtil_nd KG_nd KGtil_nd K_nd Q_nd M_nd VA_nd w_nd rK_nd
  sP_nd Pi_nd IP_nd G_nd T_nd U_nd W_nd
  % --- arus barang final antarwilayah
  F_dd F_dnd F_ndd F_ndnd F_d F_nd wres
  % --- agregat nasional & pemerintah pusat
  Ttot Y C;

varexo e_zP e_zG e_chi;

parameters muMdd muMdnd muMndd muMndnd muFdd muFdnd muFndd muFndnd
           Qdbar Qndbar Mdbar Mndbar aMd aMnd aKd aKnd aLd aLnd
           VAdbar VAndbar s_d s_nd rKbar sPdbar sPndbar omegaK_d omegaK_nd
           KPdbar KPndbar KGdbar KGndbar Kdbar Kndbar A_d A_nd
           Greg_d Greg_nd Gc_d Tbar Cdbar Cndbar phi_d phi_nd
           zP zG zbar chi0 Wdss Wndss
           etaM hM Fnddbar epsFB;

%  =========================================================================
%   Kalibrasi
%  =========================================================================

%  --- parameter bersama (../param_common.mod) --------------------------------
%   A: beta sigma nu deltaP alpha Lbar rhochi theta
%   B: deltaG eG rhoK xG phirec shareP
%   (Lbar sama di kedua wilayah; theta = kerusakan / PDRB tahunan wilayah d)
@#define KAPPUB = 1
@#include "../param_common.mod"

%  --- IRIO 2016, dua wilayah: data per provinsi + alpha_d, alpha_nd -------
%   Semua angka IRIO (dan deklarasinya) ada di ../param_IRIO.mod;
%   JANGAN ubah angka di sini.
@#include "../param_IRIO.mod"

%   pangsa baris output bruto ke tujuan (input antara & permintaan akhir)
muMdd   = XMdd   / (XMdd + XMdnd + FDdd + FDdnd);
muMdnd  = XMdnd  / (XMdd + XMdnd + FDdd + FDdnd);
muFdd   = FDdd   / (XMdd + XMdnd + FDdd + FDdnd);
muFdnd  = FDdnd  / (XMdd + XMdnd + FDdd + FDdnd);
muMndd  = XMndd  / (XMndd + XMndnd + FDndd + FDndnd);
muMndnd = XMndnd / (XMndd + XMndnd + FDndd + FDndnd);
muFndd  = FDndd  / (XMndd + XMndnd + FDndd + FDndnd);
muFndnd = FDndnd / (XMndd + XMndnd + FDndd + FDndnd);

%   output bruto, dinormalisasi agar VA nasional = 1
Qdbar  = (XMdd  + XMdnd  + FDdd  + FDdnd)  / (VAd0 + VAnd0);
Qndbar = (XMndd + XMndnd + FDndd + FDndnd) / (VAd0 + VAnd0);

%  --- pangsa faktor (Persamaan production) -----------------------------------
Mdbar   = muMdd*Qdbar  + muMndd*Qndbar;
Mndbar  = muMdnd*Qdbar + muMndnd*Qndbar;
aMd     = Mdbar/Qdbar;
aMnd    = Mndbar/Qndbar;
aKd     = alpha_d*(1-aMd);    aLd  = (1-alpha_d)*(1-aMd);     % pangsa kapital wilayah
aKnd    = alpha_nd*(1-aMnd);  aLnd = (1-alpha_nd)*(1-aMnd);
VAdbar  = Qdbar  - Mdbar;
VAndbar = Qndbar - Mndbar;
s_d     = VAdbar/(VAdbar + VAndbar);
s_nd    = 1 - s_d;

%  --- kapital (Persamaan KG_calib, KP_ss, omegaK_calib) ----------------------
rKbar   = 1/beta - 1 + deltaP;
sPdbar  = 1 - eG/alpha_d;                   % porsi privat pendapatan kapital d
sPndbar = 1 - eG/alpha_nd;                  % idem nd
KPdbar  = aKd*sPdbar*Qdbar/rKbar;
KPndbar = aKnd*sPndbar*Qndbar/rKbar;
KGdbar  = xG*VAdbar/deltaG;
KGndbar = xG*VAndbar/deltaG;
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
Gc_d    = ((muFdd*Qdbar + muFndd*Qndbar) - VAdbar)/(1 - s_d);   % defisit dagang d / (1 - s_d)
Tbar    = Greg_d + Greg_nd + Gc_d;

%  --- konsumsi & disutilitas kerja (Persamaan regional_income_identity) ------
Cdbar   = VAdbar  - deltaP*KPdbar  - s_d*Tbar;
Cndbar  = VAndbar - deltaP*KPndbar - s_nd*Tbar;
phi_d   = (aLd*Qdbar/Lbar)   * Cdbar^(-sigma)  / Lbar^nu;
phi_nd  = (aLnd*Qndbar/Lbar) * Cndbar^(-sigma) / Lbar^nu;
Wdss    = (Cdbar^(1-sigma)/(1-sigma)  - phi_d*Lbar^(1+nu)/(1+nu))  / (1-beta);
Wndss   = (Cndbar^(1-sigma)/(1-sigma) - phi_nd*Lbar^(1+nu)/(1+nu)) / (1-beta);

%  --- besaran guncangan (Persamaan destruction_calib, chi_impact) -----------
zP   = shareP*theta*4*VAdbar/KPdbar;
zG   = (1-shareP)*theta*4*VAdbar/KGdbar;
zbar = (zP*KPdbar + zG*KGdbar)/(KPdbar + KGdbar);   % fraksi seluruh kapital d yang hancur
chi0 = 1 - zbar;

%  --- 03b: batas kapasitas impor -----------------------------------------
etaM    = @{ETA}/100;                % elastisitas kapasitas thd K^G_d
hM      = @{HM}/100;                 % cadangan kapasitas di SS
Fnddbar = muFndd*Qndbar;             % kiriman final nd -> d di SS (= F_ndd SS)
epsFB   = 1e-14;                     % penghalus Fischer-Burmeister

%  =========================================================================
%   Model
%  =========================================================================
model;

  % ======================= WILAYAH BENCANA (d) ============================
  % --- Rumah tangga
  %   harga barang final di d = 1 + mu_d (mu_d = 0 kalau batas tidak mengikat)
  phi_d*L_d^nu  = w_d*C_d^(-sigma)/(1 + mu_d);
  C_d^(-sigma)  = beta*C_d(+1)^(-sigma)/(1 + mu_d(+1))*(1 - e_zP(+1))
                  *(rK_d(+1) + (1 - deltaP)*(1 + mu_d(+1)));
  (1 + mu_d)*(C_d + KP_d - (1-deltaP)*KPtil_d)
                = w_d*L_d + rK_d*KPtil_d + Pi_d - T_d;   // premi atas F_dd sudah masuk lewat pd_d

  % --- Kapital
  KPtil_d = KP_d(-1)*(1 - e_zP);
  KGtil_d = KG_d(-1)*(1 - e_zG);
  KG_d    = (1-deltaG)*KGtil_d + (Greg_d + Grec_d)/(1 + mu_d);   // belanja nominal, barang riil
  K_d     = (omegaK_d*KPtil_d^rhoK + (1-omegaK_d)*KGtil_d^rhoK)^(1/rhoK);
  IP_d    = KP_d - (1-deltaP)*KPtil_d;

  % --- Wedge produktivitas
  chi_d = 1 - gap_d;
  gap_d = rhochi*gap_d(-1) + e_chi;

  % --- Perusahaan
  Q_d  = A_d*K_d^aKd*(chi_d*L_d)^aLd*M_d^aMd;
@#if CAPM == 1
  M_d  = muMdd*Q_d + kap_d*muMndd*Q_nd;               // input antara dari nd ikut dibatasi
@#else
  M_d  = muMdd*Q_d + muMndd*Q_nd;                     // input antara dijatah
@#endif
  VA_d = Q_d - M_d;
  sP_d = omegaK_d*(KPtil_d/K_d)^rhoK;
  %   v0.5: barang final yang dijual di d (F_dd) laku dengan harga lokal 1+mu_d,
  %   sisanya harga nasional 1 -> harga rata-rata output d
  pd_d = 1 + mu_d*F_dd/Q_d;
  w_d  = aLd*pd_d*Q_d/L_d;
  rK_d = aKd*sP_d*pd_d*Q_d/KPtil_d;
  Pi_d = pd_d*Q_d - w_d*L_d - rK_d*KPtil_d - M_d;     // sewa infrastruktur + residu penjatahan
  wc_d  = w_d/(1 + mu_d);                             // upah riil dlm barang konsumsi d (untuk laporan)
  rKc_d = rK_d/(1 + mu_d);                            // sewa modal riil dlm barang d (untuk laporan)

  % --- Belanja pemerintah di d
  Grec_d = phirec*(KGdbar - KGtil_d);
  G_d    = Greg_d + Gc_d + Grec_d;                    // nominal (dibiayai pajak)
  Greal_d = G_d/(1 + mu_d);                           // barang riil yang diterima d

  % --- 03b: kapasitas impor dan batas kiriman final nd -> d
  kap_d  = (KGtil_d/KGdbar)^etaM;
  Fcap_d = (1 + hM)*Fnddbar*kap_d;
  %   mu_d = 0 dan Fcap_d >= F_ndd, atau mu_d > 0 dan Fcap_d = F_ndd
  S_d    = (Fcap_d - F_ndd)/Fnddbar;                  // slack batas (relatif thd SS)
  %   complementarity mu_d >= 0, S_d >= 0, mu_d*S_d = 0 ditulis sebagai satu
  %   persamaan biasa (Fischer-Burmeister, sedikit dihaluskan), jadi bisa
  %   diselesaikan solver Newton biasa tanpa lmmcp
@#if ETA == 0
  mu_d = 0;                                           // eta = 0: batas tak dipakai (= M03a)
@#else
  mu_d + S_d - sqrt(mu_d^2 + S_d^2 + epsFB) = 0;
@#endif
  T_d    = s_d*Ttot;

  % --- Kesejahteraan
  U_d = C_d^(1-sigma)/(1-sigma) - phi_d*L_d^(1+nu)/(1+nu);
  W_d = U_d + beta*W_d(+1);

  % ===================== WILAYAH NON-BENCANA (nd) ==========================
  % --- Rumah tangga
  phi_nd*L_nd^nu = w_nd*C_nd^(-sigma);
  C_nd^(-sigma)  = beta*C_nd(+1)^(-sigma)*(rK_nd(+1) + 1 - deltaP);
@#if RENTND == 1
  C_nd + KP_nd   = w_nd*L_nd + rK_nd*KPtil_nd + (1-deltaP)*KPtil_nd + Pi_nd - T_nd
                   + mu_d*F_ndd;                      // (lama) premi atas F_ndd jadi pendapatan RT nd
  TC_nd = 0;
@#else
  C_nd + KP_nd   = w_nd*L_nd + rK_nd*KPtil_nd + (1-deltaP)*KPtil_nd + Pi_nd - T_nd;
  TC_nd = mu_d*F_ndd;                                 // premi atas F_ndd = biaya logistik riil (habis terpakai)
@#endif

  % --- Kapital (tidak terkena bencana)
  KPtil_nd = KP_nd(-1);
  KGtil_nd = KG_nd(-1);
  KG_nd    = (1-deltaG)*KGtil_nd + Greg_nd;
  K_nd     = (omegaK_nd*KPtil_nd^rhoK + (1-omegaK_nd)*KGtil_nd^rhoK)^(1/rhoK);
  IP_nd    = KP_nd - (1-deltaP)*KPtil_nd;

  % --- Perusahaan (chi_nd = 1)
  Q_nd  = A_nd*K_nd^aKnd*L_nd^aLnd*M_nd^aMnd;
  M_nd  = muMdnd*Q_d + muMndnd*Q_nd;                  // terdampak lewat kiriman dari d
  VA_nd = Q_nd - M_nd;
  sP_nd = omegaK_nd*(KPtil_nd/K_nd)^rhoK;
  w_nd  = aLnd*Q_nd/L_nd;
  rK_nd = aKnd*sP_nd*Q_nd/KPtil_nd;
  Pi_nd = Q_nd - w_nd*L_nd - rK_nd*KPtil_nd - M_nd;

  % --- Belanja pemerintah di nd
  G_nd = Greg_nd;
  T_nd = s_nd*Ttot;

  % --- Kesejahteraan
  U_nd = C_nd^(1-sigma)/(1-sigma) - phi_nd*L_nd^(1+nu)/(1+nu);
  W_nd = U_nd + beta*W_nd(+1);

  % ================= ARUS BARANG FINAL (Persamaan rev_qty_closure dst.) =====
  F_dd   = muFdd*Q_d;
  F_dnd  = muFdnd*Q_d;
  F_ndd  = C_d + IP_d + Greal_d - F_dd;               // impor d dari nd menutup permintaan riil d
@#if CAPM == 1
  F_ndnd = (1 - kap_d*muMndd - muMndnd)*Q_nd - F_ndd; // input antara yg tak terkirim ikut dipakai di nd
@#else
  F_ndnd = (1 - muMndd - muMndnd)*Q_nd - F_ndd;       // sisa output nd dipakai di nd
@#endif
  F_d    = F_dd + F_ndd;
  F_nd   = F_dnd + F_ndnd;
  wres  = F_nd - (C_nd + IP_nd + G_nd + TC_nd);      // cek Walras: harus = 0

  % ================= PEMERINTAH PUSAT & AGREGAT NASIONAL ===================
  Ttot = G_d + G_nd;                                  // anggaran berimbang
  Y    = VA_d + VA_nd;
  C    = C_d + C_nd;

end;

%  =========================================================================
%   Steady state
%  =========================================================================
steady_state_model;

  % --- d
  Q_d     = Qdbar;     M_d = Mdbar;     VA_d = VAdbar;
  L_d     = Lbar;      chi_d = 1;       gap_d = 0;
  KP_d    = KPdbar;    KPtil_d = KPdbar;
  KG_d    = KGdbar;    KGtil_d = KGdbar;
  K_d     = Kdbar;     sP_d = sPdbar;
  rK_d    = rKbar;     w_d = aLd*Qdbar/Lbar;
  Pi_d    = Qdbar - w_d*Lbar - rKbar*KPdbar - Mdbar;
  IP_d    = deltaP*KPdbar;
  Grec_d  = 0;         G_d = Greg_d + Gc_d;
  Greal_d = G_d;       mu_d = 0;        kap_d = 1;
  pd_d    = 1;         TC_nd = 0;
  wc_d    = aLd*Qdbar/Lbar;  rKc_d = rKbar;
  Fcap_d  = (1 + hM)*Fnddbar;  S_d = hM;
  Ttot    = Tbar;      T_d = s_d*Tbar;
  C_d     = Cdbar;
  U_d     = Cdbar^(1-sigma)/(1-sigma) - phi_d*Lbar^(1+nu)/(1+nu);
  W_d     = U_d/(1-beta);

  % --- nd
  Q_nd    = Qndbar;    M_nd = Mndbar;   VA_nd = VAndbar;
  L_nd    = Lbar;
  KP_nd   = KPndbar;   KPtil_nd = KPndbar;
  KG_nd   = KGndbar;   KGtil_nd = KGndbar;
  K_nd    = Kndbar;    sP_nd = sPndbar;
  rK_nd   = rKbar;     w_nd = aLnd*Qndbar/Lbar;
  Pi_nd   = Qndbar - w_nd*Lbar - rKbar*KPndbar - Mndbar;
  IP_nd   = deltaP*KPndbar;
  G_nd    = Greg_nd;   T_nd = s_nd*Tbar;
  C_nd    = Cndbar;
  U_nd    = Cndbar^(1-sigma)/(1-sigma) - phi_nd*Lbar^(1+nu)/(1+nu);
  W_nd    = U_nd/(1-beta);

  % --- arus barang & agregat
  F_dd    = muFdd*Qdbar;
  F_dnd   = muFdnd*Qdbar;
  F_ndd   = Cdbar + IP_d + Greal_d - F_dd;
  F_ndnd  = (1 - muMndd - muMndnd)*Qndbar - F_ndd;
  F_d     = F_dd + F_ndd;
  F_nd    = F_dnd + F_ndnd;
  wres   = F_nd - (Cndbar + IP_nd + G_nd + TC_nd);
  Y       = VAdbar + VAndbar;
  C       = Cdbar + Cndbar;

end;

steady;

%  =========================================================================
%   Bencana di wilayah d pada t = 1 (tidak diantisipasi sebelumnya)
%  =========================================================================
shocks;
  var e_zP;  periods 1; values (zP);
  var e_zG;  periods 1; values (zG);
  var e_chi; periods 1; values (1-chi0);
end;

%   PERIODS default 600 (150 tahun); naikkan kalau post_M03b memberi warning
%   belum konvergen.
perfect_foresight_setup(periods=@{PERIODS});
perfect_foresight_solver;

%  =========================================================================
%   Pasca-pemrosesan: tabel, cek Walras, CEV per wilayah, simpan .mat
%   (dipisah ke post_M03b.m agar kode MATLAB tidak diproses parser Dynare)
%  =========================================================================
if ~oo_.deterministic_simulation.status, error('Perfect foresight solver gagal konvergen (%s, theta = %d%%, eta = %d).', '@{REGNAME}', @{DCASE}, @{ETA}); end
post_M03b(M_, oo_, @{PROV}, '@{REGNAME}', @{DCASE}, @{SHP}, @{PHIREC}, @{ETA}, @{HM}, @{CAPM});
