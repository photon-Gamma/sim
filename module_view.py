"""モジュールレベル評価の追加計算（発表用）
 図12: デバイス単体 / 回路単体 / モジュールで見た S/N の違い
 図13: LTspice の雑音注入（B ソース・G ソース）で、光量の与え方を誤ったときの S/N
 図14: TIA 回路ゲイン（C_f 別、発表用の簡略図）
 前提・部品値は noise_calc.py と同じ（出典は APD_TIA_ノイズ解析.md）"""
import numpy as np, json, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import font_manager
_av={ft.name for ft in font_manager.fontManager.ttflist}
for fn in ["Noto Sans JP","Noto Sans CJK JP","Hiragino Sans","Meiryo"]:
    if fn in _av: plt.rcParams["font.family"]=fn; break
plt.rcParams.update({"axes.unicode_minus":False,"font.size":16,"axes.titlesize":17,"axes.labelsize":17,
                     "xtick.labelsize":15,"ytick.labelsize":15,"legend.fontsize":14})
NAVY="#241F45"; BLUE="#2F6DB5"; ORANGE="#D9661F"; GRAY="#8C8C99"; LBLUE="#8FB3DE"
q=1.602176634e-19; kB=1.380649e-23; T=300.15
R0=0.24; X=0.2; MS=50; Ids=2.5e-9; Idg=50e-12
k=(MS**X-(2-1/MS))/(MS-(2-1/MS)); F=lambda M: k*M+(1-k)*(2-1/M)
A0=10**(113/20); GBW=145e6; Cin=6.6e-12; en=7e-9; fce=1e3; inn=0.6e-15
Rf=100e3; Cs=0.5e-12; Rb=10e3; Cbyp=10e-9; vhv=1e-6
f=np.logspace(0,9,20000); w=2*np.pi*f
def model(Cd=80e-12,Cf=2e-12,lt=False):
    fc_=0 if lt else fce; vh=0 if lt else vhv
    Zcd=1/(1j*w*Cd); Zk=1/(1/Rb+1j*w*Cbyp); ZG=1/(1/(Zcd+Zk)+1j*w*(Cin+Cs)); Hk=Zcd/(Zcd+Zk)
    Zf=Rf/(1+1j*w*Rf*Cf); NG=1+Zf/ZG; A=A0/(1+1j*f*A0/GBW); L=1/(1+NG/A)
    ZTn=Zf*L; ZT=ZTn*Hk; Zp=1/(1j*w*Cbyp+1/Zcd)
    amp=(4*kB*T/Rf+inn**2)*abs(ZTn)**2+en**2*(1+fc_/f)*abs(NG*L)**2 \
        +(4*kB*T/Rb*abs(1/(1/Rb+1j*w*Cbyp+1/Zcd))**2+vh**2*abs(Zp/(Rb+Zp))**2)/abs(Zcd)**2*abs(ZTn)**2
    return dict(ZT=ZT,amp=amp,NG=NG,L=L)
m=model(); mag=abs(m["ZT"]); f3=f[np.argmax(mag<mag[0]/np.sqrt(2))]
s=1j*f/f3; H2=abs(1/(s**2+np.sqrt(2)*s+1))**2          # 後段 2 次 LPF（fc = TIA の -3 dB）
I=lambda d: np.sqrt(np.trapezoid(d,f))
def apd(M,P,PDC=None,ZT=None):
    PDC=P if PDC is None else PDC; ZT=m["ZT"] if ZT is None else ZT
    return (2*q*(R0*PDC+Idg)*M**2*F(M)+2*q*Ids)*abs(ZT)**2
P=10e-9
# ---- 確認: M=50 で 292 µV / 32.3 dB（noise_calc.py と同じ） ----
vt=I((apd(50,P)+m["amp"])*H2); print(f"check M=50: {vt*1e6:.1f} uV, S/N {20*np.log10(R0*P*50*Rf/vt):.2f} dB, f3={f3/1e6:.2f} MHz")

# ===== 図12: 単体評価とモジュール評価 =====
Ms=np.logspace(0,np.log10(500),200)
m0=model(Cd=1e-15)                      # 回路単体: APD 容量なし（理想電流源）
amp0=I(m0["amp"]*H2); amp80=I(m["amp"]*H2)
dev=[]; cir=[]; mod=[]
for M in Ms:
    sig=R0*P*M*Rf
    dev.append(sig/I(apd(M,P)*H2))                      # デバイス単体: APD の雑音だけ（理想アンプ）
    cir.append(sig/amp0)                                # 回路単体: アンプ雑音だけ（C_d なし、APD 雑音なし）
    mod.append(sig/I((apd(M,P)+m["amp"])*H2))           # モジュール
dev,cir,mod=[20*np.log10(np.array(v)) for v in (dev,cir,mod)]
io=mod.argmax(); Mopt=Ms[io]
print(f"amp noise (LPF): Cd=0 {amp0*1e6:.1f} uV, Cd=80p {amp80*1e6:.1f} uV, ratio {amp80/amp0:.2f}")
print(f"module Mopt={Mopt:.0f} S/N={mod[io]:.2f} dB; at M=50 dev={np.interp(50,Ms,dev):.1f} cir={np.interp(50,Ms,cir):.1f} mod={np.interp(50,Ms,mod):.1f}")
print(f"at Mopt: dev={dev[io]:.1f} cir={cir[io]:.1f}; module at M=500 {mod[-1]:.1f}; cir at 500 {cir[-1]:.1f}")
fig,ax=plt.subplots(figsize=(7.1,4.3),dpi=150)
ax.semilogx(Ms,dev,color=GRAY,lw=3,ls="--",label="デバイス単体")
ax.semilogx(Ms,cir,color=LBLUE,lw=3,ls="--",label="回路単体")
ax.semilogx(Ms,mod,color=BLUE,lw=4,label="モジュール")
ax.plot(Mopt,mod[io],"o",color=ORANGE,ms=12,zorder=5)
ax.annotate(f"最適 M ≈ {Mopt:.0f}\n{mod[io]:.1f} dB",(Mopt,mod[io]),xytext=(1.6,50),fontsize=16,color=ORANGE,
            arrowprops=dict(arrowstyle="->",color=ORANGE,lw=2))
ax.set_xlim(1,500); ax.set_ylim(0,70); ax.grid(True,which="both",alpha=.3)
ax.set_xlabel("APD 増倍率 M"); ax.set_ylabel("S/N [dB]")
ax.legend(loc="lower right",frameon=True)
fig.tight_layout(); fig.savefig("images/fig12_module_vs_single.png"); plt.close()

# ===== 図13: 雑音注入で光量の与え方を誤ったとき =====
Ps=np.logspace(-10,-6,60); M=50; mlt=model(lt=True)   # LTspice と同じ条件（1/f 雑音・HV リップルなし）
tru=[];gfix=[];bdc0=[]
for p in Ps:
    sig=R0*p*M*Rf
    tru.append(sig/I(apd(M,p)+mlt["amp"]))                 # 正しい（B: V(OPT) に追従、G: PDC=P）
    gfix.append(sig/I(apd(M,p,PDC=10e-9)+mlt["amp"]))     # G ソースで PDC = 10 nW のまま
    bdc0.append(sig/I(apd(M,p,PDC=0.0)+mlt["amp"]))       # B ソースで V(OPT) の DC 値 = 0
tru,gfix,bdc0=[20*np.log10(np.array(v)) for v in (tru,gfix,bdc0)]
for p in [1e-9,1e-8,1e-7,1e-6]:
    j=np.argmin(abs(Ps-p)); print(f"P={p*1e9:g} nW: true {tru[j]:.2f}, G(PDC=10n) {gfix[j]:.2f} ({gfix[j]-tru[j]:+.2f}), B(DC=0) {bdc0[j]:.2f} ({bdc0[j]-tru[j]:+.2f})")
fig,ax=plt.subplots(figsize=(7.1,4.3),dpi=150)
ax.semilogx(Ps*1e9,tru,color=BLUE,lw=4,label="正しい設定")
ax.semilogx(Ps*1e9,gfix,color=GRAY,lw=3,ls="--",label="G：PDC = 10 nW のまま")
ax.semilogx(Ps*1e9,bdc0,color=ORANGE,lw=3,ls="-.",label="B：V(OPT) の DC 値 = 0")
ax.axvline(10,color=GRAY,lw=1,ls=":"); ax.text(12,-12,"10 nW",fontsize=14,color=GRAY)
ax.set_xlim(0.1,1000); ax.grid(True,which="both",alpha=.3)
ax.set_xlabel("光パワー P [nW]"); ax.set_ylabel("S/N [dB]"); ax.legend(loc="upper left")
fig.tight_layout(); fig.savefig("images/fig13_injection_pitfall.png"); plt.close()

# ===== 図14: TIA 回路ゲイン（C_f 別、発表用） =====
fig,ax=plt.subplots(figsize=(7.1,4.3),dpi=150)
for cf,c,lw,ls in [(0.5e-12,ORANGE,3,"--"),(1e-12,LBLUE,3,"-"),(2e-12,BLUE,4,"-")]:
    zt=abs(model(Cf=cf)["ZT"]); ax.semilogx(f,20*np.log10(zt/Rf),color=c,lw=lw,ls=ls,label=f"C_f = {cf*1e12:g} pF"+("（採用）" if cf==2e-12 else "（旧）" if cf==0.5e-12 else ""))
ax.set_xlim(1e4,3e7); ax.set_ylim(-20,10); ax.grid(True,which="both",alpha=.3)
ax.set_xlabel("周波数 [Hz]"); ax.set_ylabel("|Z_T| / R_f [dB]"); ax.legend(loc="lower left")
fig.tight_layout(); fig.savefig("images/fig14_tia_gain_slide.png"); plt.close()
json.dump(dict(amp0=amp0,amp80=amp80,Mopt=float(Mopt),Sopt=float(mod[io])),open("module_view.json","w"))

# ===== 図18: ノイズゲインと APD 容量（C_f = 2 pF、発表用） =====
fig,ax=plt.subplots(figsize=(7.1,4.3),dpi=150)
A_ol=abs(A0/(1+1j*f*A0/GBW))
ax.loglog(f,A_ol,color=GRAY,lw=2.5,ls="--",label="オペアンプ開ループ |A|")
for cd,c,lab in [(80e-12,BLUE,"C_d = 80 pF"),(5e-12,ORANGE,"C_d = 5 pF")]:
    mm=model(Cd=cd); ng=abs(mm["NG"]); ax.loglog(f,ng,color=c,lw=4,label=f"ノイズゲイン（{lab}）")
    CT=cd+Cin+Cs; hi=1+CT/2e-12; fz=1/(2*np.pi*Rf*(CT+2e-12))
    print(f"Cd={cd*1e12:g}pF CT={CT*1e12:.1f}pF NG_hi={hi:.1f} fz={fz/1e3:.0f}kHz NG@1MHz={ng[np.argmin(abs(f-1e6))]:.1f}")
    ax.text(2e7 if cd>1e-11 else 2e7,hi*1.25,f"1 + C_T/C_f = {hi:.0f}",fontsize=15,color=c,ha="center")
ax.set_xlim(1e3,1e9); ax.set_ylim(0.5,3e3); ax.grid(True,which="both",alpha=.3)
ax.set_xlabel("周波数 [Hz]"); ax.set_ylabel("ゲイン [倍]"); ax.legend(loc="upper right",fontsize=13)
fig.tight_layout(); fig.savefig("images/fig18_noise_gain_cd.png"); plt.close()
