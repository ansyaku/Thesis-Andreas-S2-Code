%  =========================================================================
%   File        : param_common.mod
%   Proyek      : Tesis MSc - Regional Economic Linkages and the Macroeconomic Effects of Large Natural Disasters
%   Penulis     : Andreas Syaloom Kurniawan
%   Versi       : 0.1
%   Dibuat      : 21 Oktober 2026
%   Diperbarui  : 21 Oktober 2026
%  =========================================================================
%   Environment : MATLAB R2025a, Dynare 7.2
%   Depends on  : - (tidak membaca atau meng-include file lain)
%   Dependents  : M01.mod                              : @#include "../param_common.mod"  (blok A)
%                 M02.mod, M03a.mod, M03b.mod, M04a.mod  : @#define KAPPUB = 1
%                                                        @#include "../param_common.mod"  (blok A + B)
%                 (dynare dijalankan dari folder MODEL_0x masing-masing; M04b.mod TIDAK
%                  meng-include file ini: nilai yang sama ditulis ulang langsung di M04b.mod)
%   Output      : - (tidak menulis file; hanya mendeklarasikan + mengisi parameter bersama
%                   dan default macro DCASE, SHP, PHIREC di sesi Dynare yang meng-include-nya)
%  =========================================================================
%   Deskripsi   : Parameter non-IRIO yang dipakai bersama oleh Model 01-04
%                 - deklarasi + nilai parameter bersama
%                 - blok A: dipakai keempat model
%                 - blok B: dipakai Model 02-04 (aktif lewat macro KAPPUB)
%                 - default macro DCASE, SHP, PHIREC
%                 - SATU-SATUNYA tempat mengubah angka parameter bersama
%   Cara pakai  : di-include di file .mod model SEBELUM persamaan kalibrasi lain
%   Macro       : DCASE  = theta (%), default 70             (semua model)
%                 SHP    = porsi kerusakan privat (%), default 78  (KAPPUB)
%                 PHIREC = kecepatan rekonstruksi (%), default 10  (KAPPUB)
%                 KAPPUB = 1 -> aktifkan blok B (kapital publik, pemerintah,
%                          pembagian kerusakan); tidak didefinisikan di M01
%  -------------------------------------------------------------------------
%   Isi         : A. dipakai keempat model : beta sigma nu deltaP alpha
%                                            Lbar rhochi theta
%                 B. dipakai Model 02-04   : deltaG eG rhoK xG phirec shareP
%   Tidak di sini (spesifik model):
%                 M01  : -
%                 M02  : gcY
%                 M04a, M04b : lambar lampk xi rL wo
%                 IRIO : alpha_d alpha_nd dan arus IRIO -> param_IRIO.mod
%  =========================================================================

@#ifndef DCASE
@#define DCASE = 70
@#endif

%  --- A. Parameter bersama Model 01-04 -------------------------------------
parameters beta sigma nu deltaP alpha Lbar rhochi theta;

beta   = 0.995;     % faktor diskonto (kuartalan); r riil netral 2%/thn
sigma  = 2.0;       % kebalikan EIS
nu     = 0.508;     % kebalikan elastisitas Frisch (Sahminan dkk. 2017)
deltaP = 0.025;     % depresiasi kapital privat
alpha  = 0.5919;    % pangsa kapital dalam nilai tambah (IRIO 2016, nasional);
                    % M03a, M03b, M04a, M04b memakai alpha_d, alpha_nd (param_IRIO.mod),
                    % alpha hanya untuk referensi/pelaporan
Lbar   = 0.37;      % jam kerja steady state (Sakernas)
rhochi = 0.90;      % persistensi pemulihan wedge (Marto dkk. 2018)
theta  = @{DCASE}/100;   % kerusakan aset / PDRB tahunan wilayah terdampak

%  --- B. Kapital publik, pemerintah, pembagian kerusakan (Model 02-04) -----
@#ifdef KAPPUB
@#ifndef SHP
@#define SHP = 78
@#endif
@#ifndef PHIREC
@#define PHIREC = 10
@#endif

parameters deltaG eG rhoK xG phirec shareP;

deltaG = 0.015;     % depresiasi kapital publik
eG     = 0.122;     % elastisitas output/VA thd kapital publik (Bom & Ligthart 2014)
rhoK   = -1;        % sigma_K = 0,5 -> komplemen (Chang dkk.)
xG     = 0.0315;    % belanja modal pemerintah / PDB, 2016
phirec = @{PHIREC}/100;  % kecepatan rekonstruksi (baseline 10% celah per kuartal)
shareP = @{SHP}/100;     % porsi kerusakan privat (Bappenas 2005: 78%)
@#endif
