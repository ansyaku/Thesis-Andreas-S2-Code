%  =========================================================================
%   File        : param_IRIO.mod
%   Proyek      : Tesis MSc - Regional Economic Linkages and the Macroeconomic Effects of Large Natural Disasters
%   Penulis     : Andreas Syaloom Kurniawan
%   Versi       : 0.1
%   Dibuat      : 21 Oktober 2026
%   Diperbarui  : 21 Oktober 2026
%  =========================================================================
%   Environment : MATLAB R2025a, Dynare 7.2
%   Depends on  : - (tidak membaca file lain saat dijalankan; angka disalin manual dari
%                   irio_calibration_all_provinces.xlsx, lihat Sumber di bawah)
%   Dependents  : M03a.mod, M03b.mod, M04a.mod, M04b.mod : @#include "../param_IRIO.mod"
%                 scatter_linkage_M03a.m, scatter_linkage_M03a_nolabel.m,
%                 scatter_linkage_M03a_report.m         : dibaca sebagai teks (fileread) oleh
%                   fungsi lokal linkage_measures (daftar provinsi + ukuran ketergantungan)
%   Output      : - (tidak menulis file; mendeklarasikan + mengisi 12 parameter IRIO untuk
%                   provinsi PROV dan mendefinisikan macro REGNAME = nama provinsi)
%  =========================================================================
%   Deskripsi   : Data IRIO 2016 per provinsi untuk Model 03a, 03b, 04a dan 04b
%                 - dua wilayah: d = provinsi bencana, nd = sisa Indonesia
%                 - data 34 provinsi, dipilih lewat macro PROV
%                 - mendeklarasikan sendiri parameter IRIO (XM*, FD*, VAd0, VAnd0, alpha_d, alpha_nd)
%                 - di-include oleh M03a.mod, M03b.mod, M04a.mod, dan M04b.mod
%                 - SATU-SATUNYA file yang diubah saat ganti/tambah data provinsi
%   Lokasi      : folder induk (satu tingkat di atas MODEL_0x), dipakai bersama
%                 MODEL_03a, MODEL_03b, MODEL_04a, MODEL_04b
%   Macro       : PROV    = kode provinsi BPS (mis. 11 = Aceh), default 11
%                           -> dynare M03a -DPROV=11
%                 REGNAME = nama provinsi (untuk judul tabel/grafik), didefinisikan di sini
%   Catatan     : file ini MENDEKLARASIKAN parameternya sendiri, jadi jangan dideklarasikan
%                 ulang di file .mod model (M04b.mod mendeklarasikan ulang XM*, FD*, VAd0,
%                 VAnd0, alpha_d, alpha_nd; Dynare hanya memberi warning "declared twice")
%                 alpha nasional (0,5919) ada di param_common.mod
%  -------------------------------------------------------------------------
%   Sumber      : irio_calibration_all_provinces.xlsx (folder yang sama;
%                 sheet Flows: XM_*,
%                 Fhat_* [F setelah penyesuaian perdagangan luar negeri neto];
%                 sheet Adjustment: VA_irio_d, VA_irio_nd;
%                 sheet Parameters: alpha_d, alpha_nd)
%   Tersedia    : seluruh 34 provinsi IRIO 2016 (kode BPS):
%                 11 Aceh, 12 Sumatera Utara, 13 Sumatera Barat, 14 Riau,
%                 15 Jambi, 16 Sumatera Selatan, 17 Bengkulu, 18 Lampung,
%                 19 Kep. Bangka Belitung, 21 Kep. Riau, 31 DKI Jakarta,
%                 32 Jawa Barat, 33 Jawa Tengah, 34 DI Yogyakarta,
%                 35 Jawa Timur, 36 Banten, 51 Bali,
%                 52 Nusa Tenggara Barat, 53 Nusa Tenggara Timur,
%                 61 Kalimantan Barat, 62 Kalimantan Tengah,
%                 63 Kalimantan Selatan, 64 Kalimantan Timur,
%                 65 Kalimantan Utara, 71 Sulawesi Utara,
%                 72 Sulawesi Tengah, 73 Sulawesi Selatan,
%                 74 Sulawesi Tenggara, 75 Gorontalo, 76 Sulawesi Barat,
%                 81 Maluku, 82 Maluku Utara, 91 Papua Barat, 94 Papua
%   Isi per provinsi (kolom Model, juta Rp; Lampiran IRIO):
%     XMdd   = X^M_{d->d}     input antara dari d dipakai di d
%     XMdnd  = X^M_{d->nd}    input antara dari d dipakai di nd
%     XMndd  = X^M_{nd->d}    input antara dari nd dipakai di d
%     XMndnd = X^M_{nd->nd}   input antara dari nd dipakai di nd
%     FDdd   = F_{d->d}       permintaan akhir dari d untuk d
%     FDdnd  = F_{d->nd}      permintaan akhir dari d untuk nd
%     FDndd  = F_{nd->d}      permintaan akhir dari nd untuk d
%     FDndnd = F_{nd->nd}     permintaan akhir dari nd untuk nd
%     VAd0   = nilai tambah bruto d
%     VAnd0  = nilai tambah bruto nd
%     alpha_d  = pangsa kapital dalam nilai tambah wilayah d
%     alpha_nd = pangsa kapital dalam nilai tambah wilayah nd
%   Cek konsistensi: VAd0 = (XMdd+XMdnd+FDdd+FDdnd) - (XMdd+XMndd),
%   analog untuk nd (dicetak oleh post_M03a.m sebagai Cek IRIO).
%  =========================================================================

@#ifndef PROV
@#define PROV = 11
@#endif

parameters XMdd XMdnd XMndd XMndnd FDdd FDdnd FDndd FDndnd VAd0 VAnd0
           alpha_d alpha_nd;

%  --- Data per provinsi -----------------------------------------------------
@#if PROV == 11
  @#define REGNAME = "Aceh"
  XMdd   = 67963156.26;
  XMdnd  = 20045836.13;
  XMndd  = 29089592.38;
  XMndnd = 9499745572.49;
  FDdd   = 131652601.58;
  FDdnd  = 11945684.21;
  FDndd  = 45990507.03;
  FDndnd = 12456229045.53;
  VAd0   = 134554529.48;
  VAnd0  = 12511263308.93;
  alpha_d  = 0.5632034774;
  alpha_nd = 0.5922026405;

@#elseif PROV == 12
  @#define REGNAME = "Sumatera Utara"
  XMdd   = 414681159.02;
  XMdnd  = 90100566.91;
  XMndd  = 130422860.72;
  XMndnd = 8981639570.61;
  FDdd   = 532932982.47;
  FDdnd  = 66377928.58;
  FDndd  = 76018130.54;
  FDndnd = 11970488796.77;
  VAd0   = 558988617.04;
  VAnd0  = 12086829221.37;
  alpha_d  = 0.5955225715;
  alpha_nd = 0.5917092921;

@#elseif PROV == 13
  @#define REGNAME = "Sumatera Barat"
  XMdd   = 87496793.89;
  XMdnd  = 41638684.65;
  XMndd  = 43735517.87;
  XMndnd = 9443973160.86;
  FDdd   = 158657670.45;
  FDdnd  = 28384084.89;
  FDndd  = 62030060.20;
  FDndnd = 12396746022.81;
  VAd0   = 184944922.09;
  VAnd0  = 12460872916.32;
  alpha_d  = 0.5603396412;
  alpha_nd = 0.5923600926;

@#elseif PROV == 14
  @#define REGNAME = "Riau"
  XMdd   = 344058035.94;
  XMdnd  = 117738286.49;
  XMndd  = 72479498.51;
  XMndnd = 9082568336.32;
  FDdd   = 429193707.54;
  FDdnd  = 89476366.18;
  FDndd  = 104265222.92;
  FDndnd = 12022882541.70;
  VAd0   = 563928861.62;
  VAnd0  = 12081888976.79;
  alpha_d  = 0.6333143152;
  alpha_nd = 0.5898743938;

@#elseif PROV == 15
  @#define REGNAME = "Jambi"
  XMdd   = 71146050.18;
  XMdnd  = 45235590.64;
  XMndd  = 37388719.03;
  XMndnd = 9463073797.41;
  FDdd   = 113900431.87;
  FDdnd  = 19215014.09;
  FDndd  = 44501698.49;
  FDndnd = 12468200693.89;
  VAd0   = 140962317.56;
  VAnd0  = 12504855520.85;
  alpha_d  = 0.5846676535;
  alpha_nd = 0.5919645291;

@#elseif PROV == 16
  @#define REGNAME = "Sumatera Selatan"
  XMdd   = 271292063.99;
  XMdnd  = 119880174.35;
  XMndd  = 82482598.51;
  XMndnd = 9143189320.41;
  FDdd   = 323368286.67;
  FDdnd  = 33656764.84;
  FDndd  = 78558354.80;
  FDndnd = 12210234432.05;
  VAd0   = 394422627.28;
  VAnd0  = 12251395211.13;
  alpha_d  = 0.6349374120;
  alpha_nd = 0.5904389442;

@#elseif PROV == 17
  @#define REGNAME = "Bengkulu"
  XMdd   = 23472200.06;
  XMdnd  = 11427720.31;
  XMndd  = 16596704.23;
  XMndnd = 9565347532.67;
  FDdd   = 50569222.69;
  FDdnd  = 9291655.34;
  FDndd  = 23489222.38;
  FDndnd = 12562467737.94;
  VAd0   = 54691894.11;
  VAnd0  = 12591125944.30;
  alpha_d  = 0.5729528197;
  alpha_nd = 0.5919654778;

@#elseif PROV == 18
  @#define REGNAME = "Lampung"
  XMdd   = 146951873.84;
  XMdnd  = 46452766.46;
  XMndd  = 41628887.40;
  XMndnd = 9381810629.56;
  FDdd   = 223136939.29;
  FDdnd  = 34657929.77;
  FDndd  = 46933732.24;
  FDndnd = 12341089237.05;
  VAd0   = 262618748.08;
  VAnd0  = 12383199090.32;
  alpha_d  = 0.6073430292;
  alpha_nd = 0.5915416710;

@#elseif PROV == 19
  @#define REGNAME = "Kep. Bangka Belitung"
  XMdd   = 32383775.65;
  XMdnd  = 10471544.09;
  XMndd  = 10439213.32;
  XMndnd = 9563549624.20;
  FDdd   = 60890980.37;
  FDdnd  = 4518455.16;
  FDndd  = 14050241.79;
  FDndnd = 12566358161.04;
  VAd0   = 65441766.29;
  VAnd0  = 12580376072.12;
  alpha_d  = 0.5346848890;
  alpha_nd = 0.5921793279;

@#elseif PROV == 21
  @#define REGNAME = "Kep. Riau"
  XMdd   = 61702471.99;
  XMdnd  = 23976167.89;
  XMndd  = 46588039.50;
  XMndnd = 9484577477.89;
  FDdd   = 189095709.32;
  FDdnd  = 36242377.70;
  FDndd  = 35312862.61;
  FDndnd = 12385166888.72;
  VAd0   = 202726215.40;
  VAnd0  = 12443091623.01;
  alpha_d  = 0.4852671118;
  alpha_nd = 0.5936845673;

@#elseif PROV == 31
  @#define REGNAME = "DKI Jakarta"
  XMdd   = 1179881040.71;
  XMdnd  = 364632566.82;
  XMndd  = 236780795.71;
  XMndnd = 7835549754.02;
  FDdd   = 1572109885.57;
  FDdnd  = 450079049.25;
  FDndd  = 234951868.37;
  FDndnd = 10388677035.17;
  VAd0   = 2150040705.76;
  VAnd0  = 10495777132.65;
  alpha_d  = 0.5504432612;
  alpha_nd = 0.6002847349;

@#elseif PROV == 32
  @#define REGNAME = "Jawa Barat"
  XMdd   = 1307235159.70;
  XMdnd  = 202034246.13;
  XMndd  = 277450970.88;
  XMndnd = 7830123780.55;
  FDdd   = 1659468768.28;
  FDdnd  = 285503129.88;
  FDndd  = 339346508.06;
  FDndnd = 10361499432.14;
  VAd0   = 1869555173.20;
  VAnd0  = 10776262665.20;
  alpha_d  = 0.5806670496;
  alpha_nd = 0.5937640703;

@#elseif PROV == 33
  @#define REGNAME = "Jawa Tengah"
  XMdd   = 713448669.05;
  XMdnd  = 150551490.06;
  XMndd  = 212693058.13;
  XMndnd = 8540150940.02;
  FDdd   = 905300370.13;
  FDdnd  = 205755980.00;
  FDndd  = 149290275.89;
  FDndnd = 11385471212.32;
  VAd0   = 1048914781.97;
  VAnd0  = 11596903056.44;
  alpha_d  = 0.5985270648;
  alpha_nd = 0.5912788224;

@#elseif PROV == 34
  @#define REGNAME = "DI Yogyakarta"
  XMdd   = 60698971.19;
  XMdnd  = 21145018.44;
  XMndd  = 38826885.60;
  XMndnd = 9496173282.03;
  FDdd   = 109285827.46;
  FDdnd  = 28698534.77;
  FDndd  = 36413446.52;
  FDndnd = 12471420029.60;
  VAd0   = 120302495.06;
  VAnd0  = 12525515343.34;
  alpha_d  = 0.5551772706;
  alpha_nd = 0.5922339808;

@#elseif PROV == 35
  @#define REGNAME = "Jawa Timur"
  XMdd   = 1064062128.37;
  XMdnd  = 324384604.14;
  XMndd  = 284165307.75;
  XMndnd = 7944232117.00;
  FDdd   = 1430512983.14;
  FDdnd  = 413375121.92;
  FDndd  = 225625817.89;
  FDndnd = 10576303915.40;
  VAd0   = 1884107401.35;
  VAnd0  = 10761710437.06;
  alpha_d  = 0.5374895272;
  alpha_nd = 0.6009459618;

@#elseif PROV == 36
  @#define REGNAME = "Banten"
  XMdd   = 308522052.65;
  XMdnd  = 181454714.51;
  XMndd  = 132280876.47;
  XMndnd = 8994586513.64;
  FDdd   = 356994576.07;
  FDdnd  = 197066363.93;
  FDndd  = 122737372.36;
  FDndnd = 11969019525.98;
  VAd0   = 603234778.01;
  VAnd0  = 12042583060.40;
  alpha_d  = 0.7125225616;
  alpha_nd = 0.5857345960;

@#elseif PROV == 51
  @#define REGNAME = "Bali"
  XMdd   = 93821174.76;
  XMdnd  = 19630937.74;
  XMndd  = 57892510.50;
  XMndnd = 9445499534.26;
  FDdd   = 200645402.97;
  FDdnd  = 30442679.39;
  FDndd  = 54680196.88;
  FDndnd = 12360049559.11;
  VAd0   = 192826509.59;
  VAnd0  = 12452991328.82;
  alpha_d  = 0.5752761848;
  alpha_nd = 0.5921489283;

@#elseif PROV == 52
  @#define REGNAME = "Nusa Tenggara Barat"
  XMdd   = 58812089.80;
  XMdnd  = 13254799.65;
  XMndd  = 27222060.22;
  XMndnd = 9517555207.60;
  FDdd   = 120415793.76;
  FDdnd  = 14857355.89;
  FDndd  = 30027808.61;
  FDndnd = 12480516880.09;
  VAd0   = 121305889.08;
  VAnd0  = 12524511949.33;
  alpha_d  = 0.5116200317;
  alpha_nd = 0.5926797833;

@#elseif PROV == 53
  @#define REGNAME = "Nusa Tenggara Timur"
  XMdd   = 35817998.37;
  XMdnd  = 9959468.89;
  XMndd  = 25569498.54;
  XMndnd = 9545497191.46;
  FDdd   = 90371166.35;
  FDdnd  = 11868689.63;
  FDndd  = 34074907.38;
  FDndnd = 12509503074.99;
  VAd0   = 86629826.33;
  VAnd0  = 12559188012.08;
  alpha_d  = 0.5840312362;
  alpha_nd = 0.5919365670;

@#elseif PROV == 61
  @#define REGNAME = "Kalimantan Barat"
  XMdd   = 78929597.14;
  XMdnd  = 19611079.00;
  XMndd  = 32941174.45;
  XMndnd = 9485362306.68;
  FDdd   = 126894064.12;
  FDdnd  = 17537242.73;
  FDndd  = 48922182.21;
  FDndnd = 12452464349.28;
  VAd0   = 131101211.39;
  VAnd0  = 12514716627.02;
  alpha_d  = 0.6508941210;
  alpha_nd = 0.5912485740;

@#elseif PROV == 62
  @#define REGNAME = "Kalimantan Tengah"
  XMdd   = 72197998.77;
  XMdnd  = 35523891.68;
  XMndd  = 41715817.83;
  XMndnd = 9467406448.99;
  FDdd   = 96026033.14;
  FDdnd  = 26546248.81;
  FDndd  = 43204182.93;
  FDndnd = 12480041373.46;
  VAd0   = 116380355.80;
  VAnd0  = 12529437482.61;
  alpha_d  = 0.6332868364;
  alpha_nd = 0.5914832231;

@#elseif PROV == 63
  @#define REGNAME = "Kalimantan Selatan"
  XMdd   = 83910615.20;
  XMdnd  = 12327046.16;
  XMndd  = 33713395.59;
  XMndnd = 9486893100.31;
  FDdd   = 179238769.79;
  FDdnd  = 5418712.89;
  FDndd  = 35065747.96;
  FDndnd = 12426094607.71;
  VAd0   = 163271133.24;
  VAnd0  = 12482546705.17;
  alpha_d  = 0.7583978170;
  alpha_nd = 0.5896159069;

@#elseif PROV == 64
  @#define REGNAME = "Kalimantan Timur"
  XMdd   = 305520124.71;
  XMdnd  = 124095807.73;
  XMndd  = 67696009.74;
  XMndnd = 9119532215.08;
  FDdd   = 402236355.96;
  FDdnd  = 33397044.91;
  FDndd  = 60934907.26;
  FDndnd = 12149249530.22;
  VAd0   = 492033198.86;
  VAnd0  = 12153784639.55;
  alpha_d  = 0.7122885103;
  alpha_nd = 0.5870329000;

@#elseif PROV == 65
  @#define REGNAME = "Kalimantan Utara"
  XMdd   = 23238995.34;
  XMdnd  = 19222901.18;
  XMndd  = 16080468.45;
  XMndnd = 9558301792.29;
  FDdd   = 51197189.58;
  FDdnd  = 9787049.50;
  FDndd  = 16538945.20;
  FDndnd = 12568294654.07;
  VAd0   = 64126671.80;
  VAnd0  = 12581691166.61;
  alpha_d  = 0.5216891543;
  alpha_nd = 0.5922432217;

@#elseif PROV == 71
  @#define REGNAME = "Sulawesi Utara"
  XMdd   = 57683808.23;
  XMdnd  = 16750939.83;
  XMndd  = 20033284.37;
  XMndnd = 9522376124.83;
  FDdd   = 96610489.48;
  FDdnd  = 15934948.69;
  FDndd  = 21629265.70;
  FDndnd = 12511643134.47;
  VAd0   = 109263093.63;
  VAnd0  = 12536554744.77;
  alpha_d  = 0.4730329620;
  alpha_nd = 0.5929229308;

@#elseif PROV == 72
  @#define REGNAME = "Sulawesi Tengah"
  XMdd   = 46163343.79;
  XMdnd  = 35706277.33;
  XMndd  = 34607401.77;
  XMndnd = 9500367134.37;
  FDdd   = 94452294.26;
  FDdnd  = 18467486.63;
  FDndd  = 36384708.49;
  FDndnd = 12496513348.98;
  VAd0   = 114018656.44;
  VAnd0  = 12531799181.97;
  alpha_d  = 0.6467237747;
  alpha_nd = 0.5913616141;

@#elseif PROV == 73
  @#define REGNAME = "Sulawesi Selatan"
  XMdd   = 205780162.35;
  XMdnd  = 55944218.02;
  XMndd  = 67491986.07;
  XMndnd = 9287627790.82;
  FDdd   = 323257861.33;
  FDdnd  = 62306504.91;
  FDndd  = 60773919.67;
  FDndnd = 12199479552.44;
  VAd0   = 374016598.19;
  VAnd0  = 12271801240.22;
  alpha_d  = 0.6386557072;
  alpha_nd = 0.5904198722;

@#elseif PROV == 74
  @#define REGNAME = "Sulawesi Tenggara"
  XMdd   = 32480473.78;
  XMdnd  = 16830238.15;
  XMndd  = 16277177.09;
  XMndnd = 9551256268.24;
  FDdd   = 72586969.25;
  FDdnd  = 14378051.86;
  FDndd  = 26597259.35;
  FDndnd = 12532255557.88;
  VAd0   = 87518082.17;
  VAnd0  = 12558299756.24;
  alpha_d  = 0.6051737213;
  alpha_nd = 0.5917864216;

@#elseif PROV == 75
  @#define REGNAME = "Gorontalo"
  XMdd   = 14168371.52;
  XMdnd  = 2062650.16;
  XMndd  = 5797049.44;
  XMndnd = 9594816086.15;
  FDdd   = 31270292.46;
  FDdnd  = 2358967.14;
  FDndd  = 7377420.04;
  FDndnd = 12604811158.70;
  VAd0   = 29894860.32;
  VAnd0  = 12615922978.09;
  alpha_d  = 0.5272882701;
  alpha_nd = 0.5920384628;

@#elseif PROV == 76
  @#define REGNAME = "Sulawesi Barat"
  XMdd   = 14026463.83;
  XMdnd  = 4430934.40;
  XMndd  = 7739721.04;
  XMndnd = 9590647037.99;
  FDdd   = 29994500.32;
  FDdnd  = 5910944.17;
  FDndd  = 9679164.13;
  FDndnd = 12600233229.72;
  VAd0   = 32596657.85;
  VAnd0  = 12613221180.56;
  alpha_d  = 0.6079274329;
  alpha_nd = 0.5918376117;

@#elseif PROV == 81
  @#define REGNAME = "Maluku"
  XMdd   = 14952120.77;
  XMdnd  = 9076958.61;
  XMndd  = 12191754.81;
  XMndnd = 9580623323.08;
  FDdd   = 38347491.27;
  FDdnd  = 9108126.40;
  FDndd  = 22285519.99;
  FDndnd = 12576076700.69;
  VAd0   = 44340821.48;
  VAnd0  = 12601477016.93;
  alpha_d  = 0.6674563831;
  alpha_nd = 0.5916049030;

@#elseif PROV == 82
  @#define REGNAME = "Maluku Utara"
  XMdd   = 12690490.67;
  XMdnd  = 7242333.20;
  XMndd  = 7141641.69;
  XMndnd = 9589769691.70;
  FDdd   = 29134864.28;
  FDdnd  = 3596337.53;
  FDndd  = 10702364.84;
  FDndnd = 12602384271.69;
  VAd0   = 32831893.33;
  VAnd0  = 12612985945.08;
  alpha_d  = 0.6163448420;
  alpha_nd = 0.5918147239;

@#elseif PROV == 91
  @#define REGNAME = "Papua Barat"
  XMdd   = 40184236.15;
  XMdnd  = 14772515.98;
  XMndd  = 14528903.54;
  XMndnd = 9547358501.60;
  FDdd   = 63738788.91;
  FDdnd  = 3880063.36;
  FDndd  = 10110527.85;
  FDndnd = 12568088458.23;
  VAd0   = 67862465.15;
  VAnd0  = 12577955373.25;
  alpha_d  = 0.6755054950;
  alpha_nd = 0.5913964938;

@#elseif PROV == 94
  @#define REGNAME = "Papua"
  XMdd   = 60323735.30;
  XMdnd  = 23533778.51;
  XMndd  = 29457373.09;
  XMndnd = 9503529270.36;
  FDdd   = 146739598.11;
  FDdnd  = 5548075.14;
  FDndd  = 37084619.50;
  FDndnd = 12456445545.60;
  VAd0   = 146364079.46;
  VAnd0  = 12499453758.95;
  alpha_d  = 0.7082596489;
  alpha_nd = 0.5904615980;

%  --- Template provinsi berikutnya: hapus tanda %, ganti kode & isi angka ---
% @#elseif PROV == 99
%   @#define REGNAME = "Nama Provinsi"
%   XMdd   = ;
%   XMdnd  = ;
%   XMndd  = ;
%   XMndnd = ;
%   FDdd   = ;
%   FDdnd  = ;
%   FDndd  = ;
%   FDndnd = ;
%   VAd0   = ;
%   VAnd0  = ;
%   alpha_d  = ;
%   alpha_nd = ;

@#else
  @#error "Kode PROV belum ada di param_IRIO.mod"
@#endif
