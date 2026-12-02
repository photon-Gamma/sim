"""APD + TIA (AD8065) ノイズ / ゲイン / S/N 計算"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib import font_manager
_avail={ft.name for ft in font_manager.fontManager.ttflist}
for _fn in ["Noto Sans JP","Hiragino Sans","Noto Sans CJK JP","Yu Gothic","Meiryo"]:
    if _fn in _avail: plt.rcParams["font.family"]=_fn; break
plt.rcParams["axes.unicode_minus"]=False
import os; os.makedirs("images",exist_ok=True)

# ===== パラメータ =====  [n] は APD_TIA_ノイズ解析.md の参考文献番号
# 物理定数（CODATA 2018 定義値）[14]
q=1.602176634e-19; kB=1.380649e-23
T=300.15                            # 27 ℃（LTspice の既定温度に合わせる）
# APD: 浜松ホトニクス S8664-55 [9]（Typ., Ta=25 ℃, λ=420 nm）
R0=0.24                             # 受光感度 0.24 A/W（M=1, λ=420 nm）[9]
Cd=80e-12                           # 端子間容量 80 pF（表記の増倍率 M=50 での値）[9]
ID_total=5e-9; M_spec=50            # 暗電流 5 nA（M=50）[9]
x_ex=0.2                            # 過剰雑音指数 x（λ=420 nm, M=50）[9]
# F=M^x [10] と McIntyre 式 [1] を M=50 で一致させて k を求める
k=(M_spec**x_ex-(2-1/M_spec))/(M_spec-(2-1/M_spec))
# 暗電流 ID = Ids + Idg·M [10][11] の内訳はデータシートに記載がないため仮定（半分ずつ）
Ids=ID_total/2; Idg=ID_total/2/M_spec
# 増倍率の電圧依存: Musienko の実験式 [18]  M(V) = b / (a·(exp(b·(VB−V)) − 1))
# パラメータは同じ浜松 5×5 mm APD である S8148（CMS ECAL 用）[20] のフィット値 [18] を流用（仮定）
VB25=433.26; a_m=3.07e-4; b_m=1.69e-2
dVB_dT=0.78                         # 降伏電圧の温度係数 0.78 V/℃ [9]
def M_of_V(V,Ta=25.0):
    VB=VB25+dVB_dT*(Ta-25.0)
    return b_m/(a_m*(np.exp(b_m*(VB-V))-1))
def V_of_M(M,Ta=25.0):
    VB=VB25+dVB_dT*(Ta-25.0)
    return VB-np.log(1+b_m/(a_m*M))/b_m
# 使用条件（仮定）
P=10e-9; Ip=R0*P                    # 入射光 10 nW（λ=420 nm）→ 一次光電流 2.4 nA
Ibg=0.0                             # 背景光：完全遮光（0）
# TIA: AD8065 [12]
GBW=145e6        # G=+1 の -3 dB 帯域 145 MHz を単一極モデルの GBW とみなす（ユーザー指定）
A0=10**(113/20)  # 開ループゲイン 113 dB
Cin=6.6e-12      # 入力容量 6.6 pF
en=7e-9; fce=1e3 # 7 nV/√Hz @10 kHz、1/f コーナー 1 kHz は仮定
inn=0.6e-15      # 0.6 fA/√Hz @10 kHz
Rf=100e3; Cf=2.0e-12                # 設計値（C_T≈87 pF に合わせて再設計）
Cstray=0.5e-12                      # 基板浮遊容量（仮定）
Rb=10e3; Cbyp=10e-9; vhv=1e-6       # HV バイアス系（仮定）
f_lo, f_hi = 1, 1e9                 # 積分範囲
M_ref=50
CT=Cd+Cin+Cstray

f=np.logspace(np.log10(f_lo),np.log10(f_hi),20000); w=2*np.pi*f
def A_of(f): return A0/(1+1j*f*A0/GBW)
# 入力側のインピーダンス（APD のカソードは R_b ∥ C_bypass を通して AC 接地される）
Zcd=1/(1j*w*Cd)                        # APD の端子間容量
Zk=1/(1/Rb+1j*w*Cbyp)                  # カソードから AC グランドを見たインピーダンス
ZG=1/(1/(Zcd+Zk)+1j*w*(Cin+Cstray))   # 反転入力から GND を見たインピーダンス Z_G [6]
Hk=Zcd/(Zcd+Zk)                        # APD の電流源のうち TIA 入力に届く割合（C_bypass 経由の分流）
def tia(Cf_):
    Zf=Rf/(1+1j*w*Rf*Cf_)
    NG=1+Zf/ZG                         # ノイズゲイン 1 + Z_F/Z_G [6]
    A=A_of(f); loop=1/(1+NG/A)
    return Zf,NG,A,loop,Zf*loop*Hk     # APD 電流 → 出力の伝達インピーダンス
Zf,NG,A,loop,ZT=tia(Cf)
ZTn=Zf*loop                            # 反転入力に直接入る電流（i_n, R_f）→ 出力
NGc=NG*loop                            # e_n に対する実効ノイズゲイン
def F(M): return k*M+(1-k)*(2-1/M)
Zp=1/(1j*w*Cbyp+1/Zcd)               # カソード節点の対地インピーダンス（R_b を除く）
def comps(M,H=1.0):
    h2=abs(H)**2; zt2=abs(ZT)**2*h2; ztn2=abs(ZTn)**2*h2
    d={
     "① 信号光ショット":2*q*Ip*M**2*F(M)*zt2,
     "② 背景光ショット":2*q*Ibg*M**2*F(M)*zt2,
     "③ バルク暗電流":2*q*Idg*M**2*F(M)*zt2,
     "④ 表面暗電流":2*q*Ids*zt2,
     "⑤ R_f 熱雑音":4*kB*T/Rf*ztn2,
     "⑥ オペアンプ i_n":inn**2*ztn2,
     "⑦ オペアンプ e_n":en**2*(1+fce/f)*abs(NGc)**2*h2,
     # R_b の熱雑音電流と HV リップルがカソード電圧を揺らし、C_d を通って TIA 入力に入る
     "⑧ HV/R_b":(4*kB*T/Rb*abs(1/(1/Rb+1j*w*Cbyp+1/Zcd))**2
                 +vhv**2*abs(Zp/(Rb+Zp))**2)/abs(Zcd)**2*ztn2}
    if Ibg==0: d.pop("② 背景光ショット")
    return d
def cumrms(d): 
    c=np.concatenate([[0],np.cumsum(0.5*(d[1:]+d[:-1])*np.diff(f))]); return np.sqrt(c)
_names=["① 信号光ショット","② 背景光ショット","③ バルク暗電流","④ 表面暗電流","⑤ R_f 熱雑音","⑥ オペアンプ i_n","⑦ オペアンプ e_n","⑧ HV/R_b"]
_cm=dict(zip(_names,["#d62728","#ff7f0e","#bcbd22","#8c564b","#1f77b4","#17becf","#9467bd","#7f7f7f"]))
class _C:
    def __iter__(self): return iter([_cm[n] for n in comps(1)])
cols=_C()

# --- 特性値 ---
mag=abs(ZT); f3=f[np.argmax(mag<mag[0]/np.sqrt(2))]
Tl=A/NG; ic=np.argmin(abs(abs(Tl)-1)); fc_loop=f[ic]; PM=180+np.degrees(np.angle(Tl[ic]))
peak=20*np.log10(mag.max()/mag[0])
Cf45=np.sqrt(CT/(2*np.pi*Rf*GBW))
# 後段 LPF: 2次バタワース, fc = TIA の -3dB
s=1j*f/f3; Hlpf=1/(s**2+np.sqrt(2)*s+1)

# ===== 図4: TIA ゲイン =====
fig,(a1,a2)=plt.subplots(2,1,figsize=(9,8),dpi=150,sharex=True,gridspec_kw={"height_ratios":[3,2]})
for cf,c,ls in [(0.5e-12,"#bbbbbb","--"),(Cf45,"#ff7f0e","-"),(Cf,"#1f77b4","-"),(3.0e-12,"#2ca02c","-")]:
    *_,zt=tia(cf); lab=f"C_f = {cf*1e12:.2f} pF"+("（目安式 √(C_T/2πR_f·GBW)）" if cf==Cf45 else "（採用）" if cf==Cf else "")
    a1.semilogx(f,20*np.log10(abs(zt)),color=c,ls=ls,lw=2.2 if cf==Cf else 1.5,label=lab)
    a2.semilogx(f,np.degrees(np.unwrap(np.angle(zt))),color=c,ls=ls,lw=2.2 if cf==Cf else 1.5)
a1.axhline(20*np.log10(Rf),color="k",ls=":",lw=1); a1.text(2e3,20*np.log10(Rf)+2,"R_f = 100 kΩ (100 dBΩ)",fontsize=9)
a1.axvline(f3,color="#1f77b4",ls=":"); a1.text(f3*1.15,62,f"f_-3dB ≈ {f3/1e6:.2f} MHz",color="#1f77b4",fontsize=9)
a1.set_ylabel("トランスインピーダンス |Z_T| [dBΩ]"); a1.set_ylim(30,115); a1.grid(True,which="both",alpha=.3); a1.legend(fontsize=9,loc="lower left")
a1.set_title("TIA 回路ゲイン（AD8065, R_f = 100 kΩ, C_T = %.1f pF）"%(CT*1e12))
a2.set_ylabel("位相 [deg]"); a2.set_xlabel("周波数 [Hz]"); a2.grid(True,which="both",alpha=.3); a2.set_xlim(1e3,1e9)
fig.tight_layout(); fig.savefig("images/fig4_tia_gain.png"); plt.close()

# ===== 図5: ループ (A, 1/β=NG) と e_n ノイズゲイン =====
fig,ax=plt.subplots(figsize=(9,5.5),dpi=150)
ax.loglog(f,abs(A),"k",lw=2,label="AD8065 開ループゲイン |A|  (A0=113 dB, GBW=145 MHz)")
ax.loglog(f,abs(NG),"#9467bd",lw=2,label="ノイズゲイン |NG| = |1/β|（e_n にかかる理想値）")
ax.loglog(f,abs(NGc),"#9467bd",ls="--",lw=1.6,label="実効ノイズゲイン |NG/(1+NG/A)|")
ax.loglog(f,abs(ZT)/Rf,"#1f77b4",lw=1.6,label="|Z_T| / R_f（信号ゲインの正規化）")
fz=1/(2*np.pi*Rf*(CT+Cf)); fp=1/(2*np.pi*Rf*Cf)
ax.axhline(1+CT/Cf,color="#9467bd",ls=":",lw=1); ax.text(2e3,(1+CT/Cf)*1.15,f"1 + C_T/C_f = {1+CT/Cf:.1f}",color="#9467bd",fontsize=9)
for x,t,yy in [(fz,"f_z=1/(2πR_f(C_T+C_f))",3e-2),(fp,"f_p=1/(2πR_fC_f)",1.2e-1),(fc_loop,f"ループ交差 {fc_loop/1e6:.1f} MHz\n位相余裕 {PM:.0f}°",3e-2)]:
    ax.axvline(x,color="gray",ls=":"); ax.text(x*1.1,yy,t,fontsize=8,color="dimgray")
ax.set_xlim(1e3,1e9); ax.set_ylim(1e-2,1e6); ax.grid(True,which="both",alpha=.3)
ax.set_xlabel("周波数 [Hz]"); ax.set_ylabel("ゲイン [V/V]"); ax.legend(fontsize=8.5,loc="upper right")
ax.set_title(f"ループゲインとノイズゲイン（C_f = {Cf*1e12:.1f} pF, C_T = {CT*1e12:.1f} pF）")
fig.tight_layout(); fig.savefig("images/fig5_noise_gain.png"); plt.close()

# ===== 図3: 出力雑音スペクトル (M_ref) =====
c=comps(M_ref); tot=sum(c.values())
fig,ax=plt.subplots(figsize=(9,5.5),dpi=150)
for (n,d),col in zip(c.items(),cols): ax.loglog(f,np.sqrt(d)*1e9,color=col,lw=1.5,label=n)
ax.loglog(f,np.sqrt(tot)*1e9,"k",lw=2.6,label="合計（TIA 出力）")
ax.loglog(f,np.sqrt(tot)*abs(Hlpf)*1e9,"k--",lw=1.8,label=f"合計（後段 2次LPF {f3/1e6:.1f} MHz 後）")
for x,t in [(fz,"f_z → e_n·C 上昇"),(f3,"TIA 帯域")]:
    ax.axvline(x,color="gray",ls=":"); ax.text(x*1.1,2e-3,t,fontsize=8,color="dimgray")
ax.set_xlim(1,1e9); ax.set_ylim(1e-3,3e3); ax.grid(True,which="both",alpha=.3)
ax.set_xlabel("周波数 [Hz]"); ax.set_ylabel("出力雑音密度 [nV/√Hz]"); ax.legend(fontsize=8,ncol=2,loc="lower left")
ax.set_title(f"出力雑音スペクトルの内訳（S8664-55, M = {M_ref}, AD8065）")
fig.tight_layout(); fig.savefig("images/fig3_spectrum.png"); plt.close()

# ===== 図6: 累積 RMS（最終ノイズ） =====
fig,ax=plt.subplots(figsize=(9,5.5),dpi=150)
for (n,d),col in zip(c.items(),cols): ax.semilogx(f,cumrms(d)*1e6,color=col,lw=1.3,label=n)
cr=cumrms(tot); crl=cumrms(tot*abs(Hlpf)**2)
ax.semilogx(f,cr*1e6,"k",lw=2.6,label=f"合計 TIA 出力 → {cr[-1]*1e6:.0f} µV rms")
ax.semilogx(f,crl*1e6,"k--",lw=2,label=f"合計 後段LPF後 → {crl[-1]*1e6:.0f} µV rms")
ax.set_xlim(1,1e9); ax.grid(True,which="both",alpha=.3)
ax.set_xlabel("積分上限周波数 [Hz]"); ax.set_ylabel("累積出力雑音 [µV rms]")
ax.legend(fontsize=8,ncol=2,loc="upper left"); ax.set_title(f"出力雑音の累積 RMS（1 Hz から積分, M = {M_ref}）")
fig.tight_layout(); fig.savefig("images/fig6_cumulative.png"); plt.close()

# ===== 図2: M vs S/N =====
Ms=np.logspace(0,np.log10(500),150)
def snr_curve(H):
    out=[];per={n:[] for n in comps(1)}
    for M in Ms:
        cc=comps(M,H); t=0
        for n,d in cc.items():
            r=cumrms(d)[-1]; per[n].append(r); t+=r**2
        out.append(Rf*Ip*M/np.sqrt(t))
    return np.array(out),per
snr_raw,_=snr_curve(1.0); snr_lpf,per=snr_curve(Hlpf)
iopt=snr_lpf.argmax(); Mopt=Ms[iopt]
fig,ax=plt.subplots(figsize=(9,5.5),dpi=150)
for (n,v),cc in zip(per.items(),cols): ax.loglog(Ms,np.array(v)*1e6,color=cc,lw=1.6,label=n)
ax.loglog(Ms,Rf*Ip*Ms*1e6,"k--",lw=2,label="信号 (DC出力)")
ax.set_xlabel("APD 増倍率 M"); ax.set_ylabel("出力 RMS [µV]（後段LPF後）"); ax.grid(True,which="both",alpha=.3)
ax2=ax.twinx(); ax2.semilogx(Ms,20*np.log10(snr_lpf),"g-",lw=3); ax2.semilogx(Ms,20*np.log10(snr_raw),"g:",lw=2)
ax2.set_ylabel("S/N [dB]（実線: LPF後, 点線: TIA出力そのまま）",color="g"); ax2.tick_params(axis="y",colors="g")
ax2.axvline(Mopt,color="g",ls=":"); ax2.annotate(f"M_opt ≈ {Mopt:.0f}\nS/N = {20*np.log10(snr_lpf[iopt]):.1f} dB",
  (Mopt,20*np.log10(snr_lpf[iopt])),xytext=(Mopt/9,20*np.log10(snr_lpf[iopt])-4),arrowprops=dict(arrowstyle="->",color="g"),color="g")
ax.legend(loc="upper left",fontsize=8,ncol=2); ax.set_title("増倍率 M と各ノイズ・S/N（S8664-55 ＋ AD8065）")
fig.tight_layout(); fig.savefig("images/fig2_M_vs_SNR.png"); plt.close()


# ===== 図1: ブロック図 =====
fig,ax=plt.subplots(figsize=(12,7.2),dpi=150); ax.set_xlim(0,12); ax.set_ylim(0,8); ax.axis("off")
def box(x,y,w_,h,t,fc,fs=10,ec="k"):
    ax.add_patch(FancyBboxPatch((x,y),w_,h,boxstyle="round,pad=0.05",fc=fc,ec=ec,lw=1.3))
    ax.text(x+w_/2,y+h/2,t,ha="center",va="center",fontsize=fs)
def arr(x1,y1,x2,y2,c="k"):
    ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle="-|>",mutation_scale=14,color=c,lw=1.4))
src=[("信号光 2qI_p",7.0,"#fde0dc"),("背景光 2qI_bg（本検討: 遮光で 0）",6.3,"#fde0dc"),("バルク暗電流 2qI_db",5.6,"#fde0dc"),
     ("表面暗電流 2qI_ds",4.6,"#fff2cc"),("R_f 熱雑音 4kT/R_f",3.9,"#fff2cc"),("オペアンプ i_n²",3.2,"#fff2cc"),
     ("HV リップル / R_b 熱雑音",2.0,"#eeeeee"),("オペアンプ e_n²",0.9,"#e4dcf5")]
for t,y,cfc in src: box(0.2,y-0.25,2.6,0.5,t,cfc,9)
box(3.6,5.35,1.8,1.9,"APD 増倍\n× M²·F\n\nF=kM+(1−k)(2−1/M)","#f8b8ae",9)
for t,y,_ in src[:3]: arr(2.85,y,3.6,y)
ax.add_patch(plt.Circle((6.3,4.6),0.32,fc="white",ec="k",lw=1.5)); ax.text(6.3,4.6,"Σ",ha="center",va="center",fontsize=14)
ax.text(6.3,5.1,"TIA入力ノード\n（電流の和）",ha="center",fontsize=8)
arr(5.45,6.3,6.1,4.85,"#c0392b")
for t,y,_ in src[3:6]: arr(2.85,y,5.98,4.55)
box(3.6,1.75,1.8,0.5,"× |jωC_d|²","#eeeeee",9); arr(2.85,2.0,3.6,2.0); arr(5.45,2.05,6.15,4.3,"gray")
box(7.0,4.0,2.2,1.2,"× |Z_T(f)|²\nZ_T = Z_f / (1 + NG/A)\nZ_f = R_f ∥ C_f","#cfe2f3",9); arr(6.63,4.6,7.0,4.6)
box(4.2,0.65,3.2,0.55,"× |NG/(1+NG/A)|²   NG = 1 + Z_f·jωC_T","#d9cdf2",9); arr(2.85,0.9,4.2,0.9)
ax.add_patch(plt.Circle((9.9,3.3),0.32,fc="white",ec="k",lw=1.5)); ax.text(9.9,3.3,"Σ",ha="center",va="center",fontsize=14)
arr(9.25,4.3,9.75,3.6); arr(7.45,0.95,9.65,3.05)
box(10.6,3.0,1.25,0.6,"v_on²\n(出力)","#d9ead3",10); arr(10.25,3.3,10.6,3.3)
ax.text(9.9,2.1,"後段 LPF |H|² → ∫ df で RMS 化\n→ ADC 量子化雑音 Δ²/12 も加算",ha="center",fontsize=8)
ax.text(9.9,1.5,"A(f): AD8065 開ループゲイン\n(A0 = 113 dB, GBW ≈ 145 MHz)",ha="center",fontsize=8,color="dimgray")
box(7.6,6.4,4.2,1.3,"","white",9,ec="gray")
ax.text(7.8,7.45,"■ 赤: M²F で増倍される（M を上げると S/N 悪化方向）",color="#c0392b",fontsize=8.5)
ax.text(7.8,7.05,"■ 黄: 増倍されない（M を上げると相対的に小さくなる）",color="#b7950b",fontsize=8.5)
ax.text(7.8,6.65,"■ 紫: e_n は C_T とともに高域で増加（e_n·C 雑音）",color="#7d3c98",fontsize=8.5)
ax.text(6,0.05,"信号:  V_sig = Z_T · R0·P·M        S/N = V_sig / √(∫ v_on² df)",ha="center",fontsize=11,weight="bold")
ax.set_title("APD + TIA  ノイズ源とゲインの関係",fontsize=15,weight="bold")
fig.tight_layout(); fig.savefig("images/fig1_noise_block.png"); plt.close()


# ===== 図7: 増倍率 M と逆バイアス電圧（Musienko 式 [18]、温度は VB の温度係数 [9] で補正）=====
fig,ax=plt.subplots(figsize=(9,5.5),dpi=150)
Vv=np.linspace(250,480,2000)
for Ta,cc in [(-20,"#1f77b4"),(0,"#17becf"),(25,"#2ca02c"),(40,"#ff7f0e"),(60,"#d62728")]:
    VB=VB25+dVB_dT*(Ta-25); mv=Vv<VB-0.5
    ax.semilogy(Vv[mv],M_of_V(Vv[mv],Ta),color=cc,lw=2,label=f"{Ta} ℃（V_B = {VB:.1f} V）")
ax.axhspan(20,300,color="gray",alpha=.08); ax.text(255,120,"実験式の適用範囲の目安 M≈20〜300 [18]",fontsize=8,color="dimgray")
for Mm,lab in [(M_ref,"M=50（データシートの Typ.）"),(Mopt,f"M_opt≈{Mopt:.0f}")]:
    v=V_of_M(Mm); ax.plot(v,Mm,"ko"); ax.annotate(f"{lab}\n{v:.1f} V",(v,Mm),xytext=(v-75,Mm*2.2),arrowprops=dict(arrowstyle="->"),fontsize=9)
ax.set_xlim(250,480); ax.set_ylim(1,1000); ax.grid(True,which="both",alpha=.3)
ax.set_xlabel("逆バイアス電圧 V_R [V]"); ax.set_ylabel("増倍率 M"); ax.legend(fontsize=8,loc="upper left")
ax.set_title("S8664-55 の増倍率−逆電圧（Musienko 式、S8148 のフィット値を使用）")
fig.tight_layout(); fig.savefig("images/fig7_gain_vs_voltage.png"); plt.close()

# ===== 数値出力 =====
print(f"CT={CT*1e12:.2f}pF Cf45={Cf45*1e12:.3f}pF f3={f3/1e6:.3f}MHz peak={peak:.2f}dB fz={fz/1e3:.1f}kHz fp={fp/1e6:.2f}MHz fc_loop={fc_loop/1e6:.2f}MHz PM={PM:.1f} NGhf={1+CT/Cf:.2f}")
ENBW_raw=np.trapezoid(abs(ZT)**2,f)/Rf**2; ENBW_lpf=np.trapezoid(abs(ZT*Hlpf)**2,f)/Rf**2
print(f"ENBW raw={ENBW_raw/1e6:.3f}MHz lpf={ENBW_lpf/1e6:.3f}MHz")
for M in [M_ref, round(Mopt)]:
    for lab,H in [("raw",1.0),("lpf",Hlpf)]:
        cc=comps(M,H); r={n:cumrms(d)[-1] for n,d in cc.items()}; t=np.sqrt(sum(v**2 for v in r.values()))
        sig=Rf*Ip*M
        print(f"--- M={M} {lab}: total {t*1e6:.1f}uV  sig {sig*1e3:.2f}mV  SNR {20*np.log10(sig/t):.2f}dB ({sig/t:.1f})  in_ref {t/Rf*1e12:.2f}pA  in_ref_primary {t/Rf/M*1e12:.4f}pA")
        for n,v in sorted(r.items(),key=lambda x:-x[1]): print(f"   {n}: {v*1e6:.2f} uV ({100*v**2/t**2:.1f}%)")
print(f"k={k:.4f} Ids={Ids*1e12:.1f}pA Idg={Idg*1e12:.2f}pA F(100)={F(100):.3f}")
print(f"V(M=50)={V_of_M(50):.2f}V V(Mopt)={V_of_M(Mopt):.2f}V F(50)={F(50):.4f} 1/M dM/dV@50={(a_m*50+b_m)*100:.2f}%/V M(389.3)={M_of_V(389.3):.2f}")
print("Mopt lpf",Mopt,20*np.log10(snr_lpf[iopt]),"Mopt raw",Ms[snr_raw.argmax()],20*np.log10(snr_raw.max()))
