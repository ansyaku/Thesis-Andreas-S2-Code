#  =========================================================================
#   File        : verify_M04b.py  (dulu MODEL_04c/verify_M04c.py)
#   Proyek      : Tesis MSc - DSGE Bencana Alam Besar di Indonesia
#   Penulis     : Andreas Syaloom Kurniawan
#   Versi       : - (belum diberi nomor versi)
#   Dibuat      : - (tidak tercatat di file asli)
#   Diperbarui  : - (tidak tercatat di file asli)
#  =========================================================================
#   Environment : Python 3, numpy, scipy
#   Depends on  : numpy, scipy (sparse, sparse.linalg, optimize.brentq)
#                 - (tidak membaca file: parameter bersama dan data IRIO Aceh (PROV = 11) disalin
#                   langsung di fungsi params; samakan manual dengan M04b.mod / param_IRIO.mod)
#   Dependents  : - (dijalankan manual: python verify_M04b.py; tidak dipanggil file lain)
#   Output      : satu baris ringkasan per skenario di stdout: impact Cn, Cm, Ln, Lm, L, w, VA (%),
#                 CEV Ricardian & HtM wilayah d, jumlah kuartal batas mengikat, L_m 8 kuartal pertama
#                 - (tidak menulis file)
#  =========================================================================
#   Deskripsi   : Replika Python Model 04a/04b (perfect foresight) untuk verifikasi hasil Dynare
#                 - kalibrasi + steady state closed form mengikuti M04b.mod (Aceh)
#                 - sistem persamaan identik dengan blok model; di M04b.mod
#                 - solver Newton dengan Jacobian sparse (beda hingga, pewarnaan t mod 3)
#                 - skenario: 04a1 tanpa batas, batas jam 5%, batas jam 3%, batas 5% + kappaL = 0,05
#   Cara jalan  : python verify_M04b.py   (dari folder MODEL_04b)
#  =========================================================================

import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
from scipy.optimize import brentq
import sys

# --- params: kalibrasi lengkap seperti M04b.mod untuk Aceh (PROV = 11): parameter
#     bersama, pangsa IRIO, kapital, pemerintah, guncangan, dan phi_j numerik
def params(XI=0, LAMUP=1, DCASE=70, SHP=78, PHIREC=10, WO=0, HL=5, KAP=0, CAP=1, nu=0.508):
    p=dict(beta=0.995,sigma=2.0,nu=nu,deltaP=0.025,deltaG=0.015,Lbar=0.37,eG=0.122,rhoK=-1.0,
           xG=0.0315,phirec=PHIREC/100,rhochi=0.90,shareP=SHP/100,theta=DCASE/100,lambar=0.22,
           lampk=0.27 if LAMUP==1 else 0.22,xi=XI/1000,rL=0.0170,wo=WO/100,hL=HL/100,kappaL=KAP/100,
           epsFB=1e-14,CAP=CAP)
    # Aceh
    XMdd=67963156.26;XMdnd=20045836.13;XMndd=29089592.38;XMndnd=9499745572.49
    FDdd=131652601.58;FDdnd=11945684.21;FDndd=45990507.03;FDndnd=12456229045.53
    alpha_d=0.5632034774;alpha_nd=0.5922026405
    Qd_raw=XMdd+XMdnd+FDdd+FDdnd; Qnd_raw=XMndd+XMndnd+FDndd+FDndnd
    VA_raw=Qd_raw+Qnd_raw-(XMdd+XMdnd+XMndd+XMndnd)
    g=p
    g.update(muMdd=XMdd/Qd_raw,muMdnd=XMdnd/Qd_raw,muFdd=FDdd/Qd_raw,muFdnd=FDdnd/Qd_raw,
             muMndd=XMndd/Qnd_raw,muMndnd=XMndnd/Qnd_raw,muFndd=FDndd/Qnd_raw,muFndnd=FDndnd/Qnd_raw)
    g['Qdbar']=Qd_raw/VA_raw; g['Qndbar']=Qnd_raw/VA_raw
    Mdbar=g['muMdd']*g['Qdbar']+g['muMndd']*g['Qndbar']; Mndbar=g['muMdnd']*g['Qdbar']+g['muMndnd']*g['Qndbar']
    aMd=Mdbar/g['Qdbar']; aMnd=Mndbar/g['Qndbar']
    g.update(Mdbar=Mdbar,Mndbar=Mndbar,aMd=aMd,aMnd=aMnd,aKd=alpha_d*(1-aMd),aLd=(1-alpha_d)*(1-aMd),
             aKnd=alpha_nd*(1-aMnd),aLnd=(1-alpha_nd)*(1-aMnd))
    g['VAdbar']=g['Qdbar']-Mdbar; g['VAndbar']=g['Qndbar']-Mndbar
    g['s_d']=g['VAdbar']/(g['VAdbar']+g['VAndbar']); g['s_nd']=1-g['s_d']
    b=g['beta']; xi=g['xi']
    g['rKbar']=1/b-1+g['deltaP']+xi*(1+g['rL']-1/b)
    g['sPdbar']=1-g['eG']/alpha_d; g['sPndbar']=1-g['eG']/alpha_nd
    g['KPdbar']=g['aKd']*g['sPdbar']*g['Qdbar']/g['rKbar']; g['KPndbar']=g['aKnd']*g['sPndbar']*g['Qndbar']/g['rKbar']
    g['KGdbar']=g['xG']*g['VAdbar']/g['deltaG']; g['KGndbar']=g['xG']*g['VAndbar']/g['deltaG']
    rk=g['rhoK']
    # --- om: bobot CES omegaK dari pangsa privat sP dan rasio KG/KP (Persamaan omegaK_calib)
    def om(sP,KG,KP):
        a=sP/(1-sP)*(KG/KP)**rk; return a/(1+a)
    g['omegaK_d']=om(g['sPdbar'],g['KGdbar'],g['KPdbar']); g['omegaK_nd']=om(g['sPndbar'],g['KGndbar'],g['KPndbar'])
    g['Kdbar']=(g['omegaK_d']*g['KPdbar']**rk+(1-g['omegaK_d'])*g['KGdbar']**rk)**(1/rk)
    g['Kndbar']=(g['omegaK_nd']*g['KPndbar']**rk+(1-g['omegaK_nd'])*g['KGndbar']**rk)**(1/rk)
    g['A_d']=g['Qdbar']/(g['Kdbar']**g['aKd']*g['Lbar']**g['aLd']*Mdbar**aMd)
    g['A_nd']=g['Qndbar']/(g['Kndbar']**g['aKnd']*g['Lbar']**g['aLnd']*Mndbar**aMnd)
    g['Greg_d']=g['xG']*g['VAdbar']; g['Greg_nd']=g['xG']*g['VAndbar']
    absd=g['muFdd']*g['Qdbar']+g['muFndd']*g['Qndbar']
    g['Gc_d']=max(absd-g['VAdbar'],0)/(1-g['s_d']); g['TRbar']=max(g['VAdbar']-absd,0)
    g['Tbar']=g['Greg_d']+g['Greg_nd']+g['Gc_d']
    g['Cdbar']=g['VAdbar']-g['deltaP']*g['KPdbar']-g['rL']*xi*g['KPdbar']-g['s_d']*g['Tbar']-g['TRbar']
    g['Cndbar']=g['VAndbar']-g['deltaP']*g['KPndbar']-g['rL']*xi*g['KPndbar']-g['s_nd']*g['Tbar']+g['TRbar']
    KP0=g['aKd']*g['sPdbar']*g['Qdbar']/(1/b-1+g['deltaP'])
    g['zP']=g['shareP']*g['theta']*4*g['VAdbar']/KP0; g['zG']=(1-g['shareP'])*g['theta']*4*g['VAdbar']/g['KGdbar']
    g['zbar']=(g['zP']*KP0+g['zG']*g['KGdbar'])/(KP0+g['KGdbar']); g['chi0']=1-g['zbar']
    # calib phi
    s=g['sigma'];n=g['nu'];L=g['Lbar'];lam=g['lambar']
    for r,w,C in (('d',g['aLd']*g['Qdbar']/L,g['Cdbar']),('nd',g['aLnd']*g['Qndbar']/L,g['Cndbar'])):
        # --- res: residual FOC kerja Ricardian dalam x = log(L_m); akarnya memberi phi_j
        def res(x):
            Lm=np.exp(x); phi=w**(1-s)/Lm**(n+s); Ln=(L-lam*Lm)/(1-lam); Cn=(C-lam*w*Lm)/(1-lam)
            if Ln<=0 or Cn<=0: return -1e3
            return np.log(phi)+n*np.log(Ln)-np.log(w)+s*np.log(Cn)
        x=brentq(res,np.log(1e-6*L),np.log((1-1e-9)*L/lam),xtol=1e-14)
        g['phi_'+r]=w**(1-s)/np.exp(x)**(n+s)
    return g

V=('C_d L_d Cn_d Ln_d Cm_d Lm_d lam_d tau_d D_d S_d NF_d KP_d KPtil_d KG_d KGtil_d K_d Q_d M_d VA_d w_d rK_d sP_d Pi_d '
   'IP_d Grec_d G_d T_d chi_d gap_d Un_d Um_d Wn_d Wm_d W_d '
   'C_nd L_nd Cn_nd Ln_nd Cm_nd Lm_nd tau_nd D_nd S_nd NF_nd KP_nd KPtil_nd KG_nd KGtil_nd K_nd Q_nd M_nd VA_nd w_nd rK_nd '
   'sP_nd Pi_nd IP_nd G_nd T_nd Un_nd Um_nd Wn_nd Wm_nd W_nd F_dd F_dnd F_ndd F_ndnd F_d F_nd wres Ttot Y C '
   'muLn_d muLm_d SLn_d SLm_d muLn_nd muLm_nd SLn_nd SLm_nd').split()
IX={v:i for i,v in enumerate(V)}
N=len(V)

# --- steady: steady state closed form semua variabel (urutan V); batas jam tidak mengikat
def steady(g):
    x={}
    L=g['Lbar'];s=g['sigma'];n=g['nu'];lam=g['lambar'];b=g['beta'];xi=g['xi'];rL=g['rL']
    x.update(Q_d=g['Qdbar'],M_d=g['Mdbar'],VA_d=g['VAdbar'],L_d=L,chi_d=1,gap_d=0,KP_d=g['KPdbar'],KPtil_d=g['KPdbar'],
             KG_d=g['KGdbar'],KGtil_d=g['KGdbar'],K_d=g['Kdbar'],sP_d=g['sPdbar'],rK_d=g['rKbar'],w_d=g['aLd']*g['Qdbar']/L)
    x['Pi_d']=g['Qdbar']-x['w_d']*L-g['rKbar']*g['KPdbar']-g['Mdbar']; x['IP_d']=g['deltaP']*g['KPdbar']
    x['Grec_d']=0; x['G_d']=g['Greg_d']+g['Gc_d']; x['Ttot']=g['Tbar']; x['T_d']=g['s_d']*g['Tbar']; x['lam_d']=lam
    for r,cap in (('d','d'),('nd','nd')):
        w=x['w_'+r] if r=='d' else None
    x.update(Q_nd=g['Qndbar'],M_nd=g['Mndbar'],VA_nd=g['VAndbar'],L_nd=L,KP_nd=g['KPndbar'],KPtil_nd=g['KPndbar'],
             KG_nd=g['KGndbar'],KGtil_nd=g['KGndbar'],K_nd=g['Kndbar'],sP_nd=g['sPndbar'],rK_nd=g['rKbar'],w_nd=g['aLnd']*g['Qndbar']/L)
    x['Pi_nd']=g['Qndbar']-x['w_nd']*L-g['rKbar']*g['KPndbar']-g['Mndbar']; x['IP_nd']=g['deltaP']*g['KPndbar']
    x['G_nd']=g['Greg_nd']; x['T_nd']=g['s_nd']*g['Tbar']
    for r in ('d','nd'):
        w=x['w_'+r]; phi=g['phi_'+r]; Cb=g['C%sbar'%r]
        Lm=(w**(1-s)/phi)**(1/(n+s)); Cm=w*Lm; Ln=(L-lam*Lm)/(1-lam); Cn=(Cb-lam*Cm)/(1-lam)
        x.update({'Lm_'+r:Lm,'Cm_'+r:Cm,'Ln_'+r:Ln,'Cn_'+r:Cn,'C_'+r:Cb,'tau_'+r:x['T_'+r]/(1-lam),
                  'D_'+r:xi*g['KP%sbar'%r],'S_'+r:rL*xi*g['KP%sbar'%r]})
        x['NF_'+r]=x['S_'+r]
        Un=Cn**(1-s)/(1-s)-phi*Ln**(1+n)/(1+n); Um=Cm**(1-s)/(1-s)-phi*Lm**(1+n)/(1+n)
        x.update({'Un_'+r:Un,'Um_'+r:Um,'Wn_'+r:Un/(1-b),'Wm_'+r:Um/(1-b),'W_'+r:(lam*Um+(1-lam)*Un)/(1-b)})
    x['F_dd']=g['muFdd']*g['Qdbar']; x['F_dnd']=g['muFdnd']*g['Qdbar']
    x['F_ndd']=g['Cdbar']+x['IP_d']+x['G_d']+x['NF_d']-x['F_dd']
    x['F_ndnd']=(1-g['muMndd']-g['muMndnd'])*g['Qndbar']-x['F_ndd']
    x['F_d']=x['F_dd']+x['F_ndd']; x['F_nd']=x['F_dnd']+x['F_ndnd']
    x['wres']=x['F_nd']-(g['Cndbar']+x['IP_nd']+x['G_nd']+x['NF_nd'])
    x['Y']=g['VAdbar']+g['VAndbar']; x['C']=g['Cdbar']+g['Cndbar']
    for k in ('muLn_d','muLm_d','muLn_nd','muLm_nd'): x[k]=0.0
    for k in ('SLn_d','SLm_d','SLn_nd','SLm_nd'): x[k]=g['hL']
    return np.array([x[v] for v in V])

# --- resid: residual seluruh persamaan model pada satu periode (Xl = t-1, X = t, Xp = t+1);
#     urutan sama dengan blok model; di M04b.mod, termasuk 4 persamaan Fischer-Burmeister
def resid(g, ss, Xl, X, Xp, ezP, ezG, echi, ezPp):
    # Xl, X, Xp: arrays (N, T)
    v=lambda A,n: A[IX[n]]
    lag=lambda n: v(Xl,n); cur=lambda n: v(X,n); lead=lambda n: v(Xp,n)
    s=g['sigma'];nu=g['nu'];b=g['beta'];xi=g['xi'];rL=g['rL'];wo=g['wo'];dP=g['deltaP'];dG=g['deltaG'];rk=g['rhoK']
    c=cur; R=[]
    lam_nd=g['lambar']
    # d
    R.append(g['phi_d']*c('Ln_d')**nu*(1+c('muLn_d'))-c('w_d')*c('Cn_d')**(-s))
    R.append((1-xi)*c('Cn_d')**(-s)-b*lead('Cn_d')**(-s)*((1-ezPp)*(lead('rK_d')+1-dP)-xi*(1+rL)*(1-wo*ezPp)))
    R.append((1-c('lam_d'))*c('Cn_d')+c('KP_d')+c('T_d')+g['TRbar']+c('S_d')
             -((1-c('lam_d'))*c('w_d')*c('Ln_d')+c('rK_d')*c('KPtil_d')+(1-dP)*c('KPtil_d')+(c('D_d')-lag('D_d')*(1-wo*ezP))+c('Pi_d')))
    R.append(c('tau_d')-c('T_d')/(1-c('lam_d')))
    R.append(c('D_d')-xi*c('KP_d'))
    R.append(c('S_d')-rL*lag('D_d')*(1-wo*ezP))
    R.append(c('NF_d')-(c('S_d')-(c('D_d')-lag('D_d')*(1-wo*ezP))))
    R.append(g['phi_d']*c('Lm_d')**(nu+s)*(1+c('muLm_d'))-c('w_d')**(1-s))
    R.append(c('Cm_d')-c('w_d')*c('Lm_d'))
    R.append(c('lam_d')-(g['lambar']+(g['lampk']-g['lambar'])*(g['KPdbar']-c('KPtil_d'))/(g['zP']*g['KPdbar'])))
    R.append(c('C_d')-((1-c('lam_d'))*c('Cn_d')+c('lam_d')*c('Cm_d')))
    R.append(c('L_d')-((1-c('lam_d'))*c('Ln_d')+c('lam_d')*c('Lm_d')))
    R.append(c('KPtil_d')-lag('KP_d')*(1-ezP))
    R.append(c('KGtil_d')-lag('KG_d')*(1-ezG))
    R.append(c('KG_d')-((1-dG)*c('KGtil_d')+g['Greg_d']+c('Grec_d')))
    R.append(c('K_d')-(g['omegaK_d']*c('KPtil_d')**rk+(1-g['omegaK_d'])*c('KGtil_d')**rk)**(1/rk))
    R.append(c('IP_d')-(c('KP_d')-(1-dP)*c('KPtil_d')))
    R.append(c('chi_d')-(1-c('gap_d')))
    R.append(c('gap_d')-(g['rhochi']*lag('gap_d')+echi))
    R.append(c('Q_d')-g['A_d']*c('K_d')**g['aKd']*(c('chi_d')*c('L_d'))**g['aLd']*c('M_d')**g['aMd'])
    R.append(c('M_d')-(g['muMdd']*c('Q_d')+g['muMndd']*c('Q_nd')))
    R.append(c('VA_d')-(c('Q_d')-c('M_d')))
    R.append(c('sP_d')-g['omegaK_d']*(c('KPtil_d')/c('K_d'))**rk)
    R.append(c('w_d')-g['aLd']*c('Q_d')/c('L_d'))
    R.append(c('rK_d')-g['aKd']*c('sP_d')*c('Q_d')/c('KPtil_d'))
    R.append(c('Pi_d')-(c('Q_d')-c('w_d')*c('L_d')-c('rK_d')*c('KPtil_d')-c('M_d')))
    R.append(c('Grec_d')-g['phirec']*(g['KGdbar']-c('KGtil_d')))
    R.append(c('G_d')-(g['Greg_d']+g['Gc_d']+c('Grec_d')))
    R.append(c('T_d')-g['s_d']*c('Ttot'))
    ph=g['phi_d']
    R.append(c('Un_d')-(c('Cn_d')**(1-s)/(1-s)-ph*c('Ln_d')**(1+nu)/(1+nu)))
    R.append(c('Um_d')-(c('Cm_d')**(1-s)/(1-s)-ph*c('Lm_d')**(1+nu)/(1+nu)))
    R.append(c('Wn_d')-(c('Un_d')+b*lead('Wn_d')))
    R.append(c('Wm_d')-(c('Um_d')+b*lead('Wm_d')))
    R.append(c('W_d')-(c('lam_d')*c('Um_d')+(1-c('lam_d'))*c('Un_d')+b*lead('W_d')))
    # nd
    R.append(g['phi_nd']*c('Ln_nd')**nu*(1+c('muLn_nd'))-c('w_nd')*c('Cn_nd')**(-s))
    R.append((1-xi)*c('Cn_nd')**(-s)-b*lead('Cn_nd')**(-s)*(lead('rK_nd')+1-dP-xi*(1+rL)))
    R.append((1-lam_nd)*c('Cn_nd')+c('KP_nd')+c('T_nd')-g['TRbar']+c('S_nd')
             -((1-lam_nd)*c('w_nd')*c('Ln_nd')+c('rK_nd')*c('KPtil_nd')+(1-dP)*c('KPtil_nd')+(c('D_nd')-lag('D_nd'))+c('Pi_nd')))
    R.append(c('tau_nd')-c('T_nd')/(1-lam_nd))
    R.append(c('D_nd')-xi*c('KP_nd'))
    R.append(c('S_nd')-rL*lag('D_nd'))
    R.append(c('NF_nd')-(c('S_nd')-(c('D_nd')-lag('D_nd'))))
    R.append(g['phi_nd']*c('Lm_nd')**(nu+s)*(1+c('muLm_nd'))-c('w_nd')**(1-s))
    R.append(c('Cm_nd')-c('w_nd')*c('Lm_nd'))
    R.append(c('C_nd')-((1-lam_nd)*c('Cn_nd')+lam_nd*c('Cm_nd')))
    R.append(c('L_nd')-((1-lam_nd)*c('Ln_nd')+lam_nd*c('Lm_nd')))
    R.append(c('KPtil_nd')-lag('KP_nd'))
    R.append(c('KGtil_nd')-lag('KG_nd'))
    R.append(c('KG_nd')-((1-dG)*c('KGtil_nd')+g['Greg_nd']))
    R.append(c('K_nd')-(g['omegaK_nd']*c('KPtil_nd')**rk+(1-g['omegaK_nd'])*c('KGtil_nd')**rk)**(1/rk))
    R.append(c('IP_nd')-(c('KP_nd')-(1-dP)*c('KPtil_nd')))
    R.append(c('Q_nd')-g['A_nd']*c('K_nd')**g['aKnd']*c('L_nd')**g['aLnd']*c('M_nd')**g['aMnd'])
    R.append(c('M_nd')-(g['muMdnd']*c('Q_d')+g['muMndnd']*c('Q_nd')))
    R.append(c('VA_nd')-(c('Q_nd')-c('M_nd')))
    R.append(c('sP_nd')-g['omegaK_nd']*(c('KPtil_nd')/c('K_nd'))**rk)
    R.append(c('w_nd')-g['aLnd']*c('Q_nd')/c('L_nd'))
    R.append(c('rK_nd')-g['aKnd']*c('sP_nd')*c('Q_nd')/c('KPtil_nd'))
    R.append(c('Pi_nd')-(c('Q_nd')-c('w_nd')*c('L_nd')-c('rK_nd')*c('KPtil_nd')-c('M_nd')))
    R.append(c('G_nd')-g['Greg_nd'])
    R.append(c('T_nd')-g['s_nd']*c('Ttot'))
    ph=g['phi_nd']
    R.append(c('Un_nd')-(c('Cn_nd')**(1-s)/(1-s)-ph*c('Ln_nd')**(1+nu)/(1+nu)))
    R.append(c('Um_nd')-(c('Cm_nd')**(1-s)/(1-s)-ph*c('Lm_nd')**(1+nu)/(1+nu)))
    R.append(c('Wn_nd')-(c('Un_nd')+b*lead('Wn_nd')))
    R.append(c('Wm_nd')-(c('Um_nd')+b*lead('Wm_nd')))
    R.append(c('W_nd')-(lam_nd*c('Um_nd')+(1-lam_nd)*c('Un_nd')+b*lead('W_nd')))
    # flows
    R.append(c('F_dd')-g['muFdd']*c('Q_d'))
    R.append(c('F_dnd')-g['muFdnd']*c('Q_d'))
    R.append(c('F_ndd')-(c('C_d')+c('IP_d')+c('G_d')+c('NF_d')-c('F_dd')))
    R.append(c('F_ndnd')-((1-g['muMndd']-g['muMndnd'])*c('Q_nd')-c('F_ndd')))
    R.append(c('F_d')-(c('F_dd')+c('F_ndd')))
    R.append(c('F_nd')-(c('F_dnd')+c('F_ndnd')))
    R.append(c('wres')-(c('F_nd')-(c('C_nd')+c('IP_nd')+c('G_nd')+c('NF_nd'))))
    R.append(c('Ttot')-(c('G_d')+c('G_nd')))
    R.append(c('Y')-(c('VA_d')+c('VA_nd')))
    R.append(c('C')-(c('C_d')+c('C_nd')))
    # cap
    hL=g['hL'];kL=g['kappaL'];e=g['epsFB']
    R.append(c('SLn_d')-((1+hL)*c('chi_d')**kL-c('Ln_d')/ss[IX['Ln_d']]))
    R.append(c('SLm_d')-((1+hL)*c('chi_d')**kL-c('Lm_d')/ss[IX['Lm_d']]))
    R.append(c('SLn_nd')-((1+hL)-c('Ln_nd')/ss[IX['Ln_nd']]))
    R.append(c('SLm_nd')-((1+hL)-c('Lm_nd')/ss[IX['Lm_nd']]))
    for m,S in (('muLn_d','SLn_d'),('muLm_d','SLm_d'),('muLn_nd','SLn_nd'),('muLm_nd','SLm_nd')):
        if g['CAP']==1: R.append(c(m)+c(S)-np.sqrt(c(m)**2+c(S)**2+e))
        else: R.append(c(m)+0*c(S))
    R=np.array(R)
    assert R.shape[0]==N, R.shape
    return R

# --- solve: perfect foresight T periode dengan Newton; Jacobian sparse lewat beda hingga
#     (pewarnaan kolom t mod 3). Keluaran: ss, jalur X (N x T+2), galat akhir
def solve(g, T=800, tol=1e-10, verbose=False):
    ss=steady(g)
    # check steady state
    one=ss[:,None]
    r0=resid(g,ss,one,one,one,np.zeros(1),np.zeros(1),np.zeros(1),np.zeros(1))
    assert np.max(np.abs(r0))<1e-9, (np.max(np.abs(r0)), V[np.argmax(np.abs(r0[:,0]))])
    ezP=np.zeros(T+2); ezG=np.zeros(T+2); ech=np.zeros(T+2)
    ezP[1]=g['zP']; ezG[1]=g['zG']; ech[1]=1-g['chi0']
    X=np.tile(ss[:,None],(1,T+2))  # col 0 = initial, T+1 = terminal
    # --- F: residual seluruh jalur: susun Xl, X, Xp dan guncangan dari matriks Xin
    def F(Xin):
        return resid(g,ss,Xin[:,0:T],Xin[:,1:T+1],Xin[:,2:T+2],ezP[1:T+1],ezG[1:T+1],ech[1:T+1],ezP[2:T+2])
    for it in range(50):
        Rv=F(X); err=np.max(np.abs(Rv))
        if verbose: print(it,err)
        if err<tol: break
        # sparse jacobian via coloring (t mod 3), per variable
        rows=[];cols=[];vals=[]
        h=1e-7
        for k in range(N):
            for c0 in range(3):
                Xp=X.copy()
                ts=np.arange(1+c0,T+1,3)
                hk=h*np.maximum(1,np.abs(X[k,ts]))
                Xp[k,ts]+=hk
                dR=(F(Xp)-Rv)
                # column var k at time ts affects equations at times ts-2.. ; t index in R: tt = time-1
                for dt in (-1,0,1):
                    tt=ts-1+dt
                    ok=(tt>=0)&(tt<T)
                    tt=tt[ok]; src=ts[ok]
                    blk=dR[:,tt]/hk[ok]
                    nz=np.nonzero(np.abs(blk)>1e-14)
                    rows.append(nz[1]*N+nz[0]+0); 
                    rows[-1]=tt[nz[1]]*N+nz[0]
                    cols.append((src[nz[1]]-1)*N+k); vals.append(blk[nz])
        J=sp.csc_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(N*T,N*T))
        dx=spl.spsolve(J,-Rv.T.reshape(-1))
        X[:,1:T+1]+=dx.reshape(T,N).T
    else:
        raise RuntimeError('no convergence %g'%err)
    return ss,X,err

# --- report: cetak satu baris ringkasan skenario: impact variabel d, CEV Ricardian & HtM,
#     jumlah kuartal batas mengikat, L_m 8 kuartal pertama
def report(g,ss,X,label):
    d=lambda n: 100*(X[IX[n],1]/ss[IX[n]]-1)
    s=g['sigma'];b=g['beta'];nu=g['nu']
    # --- cev: CEV (%) dari welfare W, konsumsi & jam kerja SS, dan phi (Persamaan cev_closed)
    def cev(W,Cs,Ls,ph):
        vc=Cs**(1-s)/(1-s)/(1-b); vl=ph*Ls**(1+nu)/(1+nu)/(1-b); return 100*(((W+vl)/vc)**(1/(1-s))-1)
    ph=g['phi_d']
    cn=cev(X[IX['Wn_d'],1],ss[IX['Cn_d']],ss[IX['Ln_d']],ph); cm=cev(X[IX['Wm_d'],1],ss[IX['Cm_d']],ss[IX['Lm_d']],ph)
    Lm=100*(X[IX['Lm_d'],1:]/ss[IX['Lm_d']]-1)
    binds=np.sum(X[IX['muLm_d'],1:-1]>1e-6); bindn=np.sum(X[IX['muLn_d'],1:-1]>1e-6)
    print(f"{label:28s} Cn {d('Cn_d'):7.2f} Cm {d('Cm_d'):7.2f} Ln {d('Ln_d'):6.2f} Lm {d('Lm_d'):6.2f} L {d('L_d'):6.2f} w {d('w_d'):7.2f} VA {d('VA_d'):7.2f} | CEV n {cn:6.3f} m {cm:6.3f} | bind m {binds} n {bindn} | Lm q1..8 "+' '.join(f'{x:.2f}' for x in Lm[:8]))

if __name__=='__main__':
    for kw,lab in [(dict(CAP=0),'04a1 no cap'),(dict(CAP=1,HL=5),'04a1 cap 5%'),(dict(CAP=1,HL=3),'04a1 cap 3%'),
                   (dict(CAP=1,HL=5,KAP=5),'04a1 cap 5%, kap .05')]:
        g=params(**kw); ss,X,err=solve(g); report(g,ss,X,lab)
