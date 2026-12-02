"""単一光子（デルタ関数入力）に対する APD + TIA 出力パルスの S/N 計算（TIA のみ、LPF なし）
   S/N = 出力パルスの波高値 / 出力雑音の RMS 値
   - 入力: 光子 1 個 → 一次光電子 1 個（量子効率 100 % と仮定）→ APD 出力電荷 M·q
   - トータルゲイン G = M × A_post を固定（A_post は雑音のない後段アンプ）
   - 出力波形の面積 = G·q·R_f（電荷換算で G 個）で一定 → 帯域が広いほど波高値が高い
   - 雑音: 光がないときの定常雑音（暗電流ショット、R_f、e_n、i_n、R_b/HV）
"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
_avail={ft.name for ft in font_manager.fontManager.ttflist}
for _fn in ["Noto Sans JP","Hiragino Sans","Noto Sans CJK JP","Yu Gothic","Meiryo"]:
    if _fn in _avail: plt.rcParams["font.family"]=_fn; break
plt.rcParams["axes.unicode_minus"]=False
import os; os.makedirs("images",exist_ok=True)

# ===== パラメータ（APD_TIA_ノイズ解析.md と同じ、[n] は参考文献番号）=====
q=1.602176634e-19; kB=1.380649e-23; T=300.15            # [14]
Cd=80e-12; ID_total=5e-9; M_spec=50; x_ex=0.2             # S8664-55 [9]
k=(M_spec**x_ex-(2-1/M_spec))/(M_spec-(2-1/M_spec))       # §3.3
Ids=ID_total/2; Idg=ID_total/2/M_spec                     # 仮定
VB25=433.26; a_m=3.07e-4; b_m=1.69e-2                     # [18]
def V_of_M(M): return VB25-np.log(1+b_m/(a_m*M))/b_m
def F(M): return k*M+(1-k)*(2-1/M)                        # [1][10]
GBW=145e6; A0=10**(113/20); Cin=6.6e-12; en=7e-9; fce=1e3; inn=0.6e-15   # AD8065 [12]
Rf=100e3; Cf0=2.0e-12; Cstray=0.5e-12
Rb=10e3; Cbyp=10e-9; vhv=1e-6
G_TOTAL=1.0e4        # トータルゲイン（出力電荷換算の電子数）。S/N はこの値によらない

# ===== 周波数領域モデル =====
def model(f, Cf, GBW=GBW):
    s=2j*np.pi*f
    Zcd=1/(s*Cd); Zk=1/(1/Rb+s*Cbyp)
    ZG=1/(1/(Zcd+Zk)+s*(Cin+Cstray)); Hk=Zcd/(Zcd+Zk)
    Zf=Rf/(1+s*Rf*Cf); NG=1+Zf/ZG
    A=A0/(1+1j*f*A0/GBW); L=1/(1+NG/A)
    ZTn=Zf*L                 # 反転入力の電流 → TIA 出力
    ZT=ZTn*Hk                # APD 電流 → TIA 出力（DC で R_f）
    Zp=1/(s*Cbyp+1/Zcd)
    return dict(ZT=ZT,ZTn=ZTn,NGL=NG*L,Zcd=Zcd,Zp=Zp,s=s)
def lpf2(f,fc):              # 2 次バタワース LPF（DC ゲイン 1）
    if fc is None: return np.ones_like(f,dtype=complex)
    s=1j*f/fc; return 1/(s**2+np.sqrt(2)*s+1)

fn=np.logspace(0,9,60000)    # 雑音積分用 1 Hz〜1 GHz
def noise_psd(M,Cf,GBW=GBW):          # TIA 出力の雑音 PSD [V^2/Hz]（光なし）
    m=model(fn,Cf,GBW); zt2=abs(m["ZT"])**2; ztn2=abs(m["ZTn"])**2
    return {
     "③ バルク暗電流（増倍）":2*q*Idg*M**2*F(M)*zt2,
     "④ 表面暗電流":2*q*Ids*zt2,
     "⑤ R_f 熱雑音":4*kB*T/Rf*ztn2,
     "⑥ オペアンプ i_n":inn**2*ztn2,
     "⑦ オペアンプ e_n":en**2*(1+fce/fn)*abs(m["NGL"])**2,
     "⑧ HV/R_b":(4*kB*T/Rb*abs(1/(1/Rb+m["s"]*Cbyp+1/m["Zcd"]))**2+vhv**2*abs(m["Zp"]/(Rb+m["Zp"]))**2)/abs(m["Zcd"])**2*ztn2}
def rms(psd,H): return np.sqrt(np.trapezoid(psd*abs(H)**2,fn))

# 時間波形：単位面積の応答 h(t)（TIA+LPF、DC で 1 に正規化）
FS=1e9; NT=2**21                         # 1 ns 刻み、2.1 ms
ft=np.fft.rfftfreq(NT,1/FS); ft[0]=1e-3
def pulse(Cf,fc=None,GBW=GBW):
    m=model(ft,Cf,GBW); H=m["ZT"]/Rf*lpf2(ft,fc); H[0]=1.0
    h=np.fft.irfft(H,NT)*FS               # [1/s]、∫h dt = 1
    return h
t=np.arange(NT)/FS

def snr(M,Cf=Cf0,fc=None,GBW=GBW):
    A_post=G_TOTAL/M
    h=pulse(Cf,fc,GBW); hpk=h.max(); area=h.sum()/FS
    Vpk=A_post*M*q*Rf*hpk                  # = G·q·R_f·h_peak
    psd=noise_psd(M,Cf,GBW); Hn=lpf2(fn,fc)
    comps={n:A_post*rms(p,Hn) for n,p in psd.items()}
    vn=np.sqrt(sum(v**2 for v in comps.values()))
    out=dict(M=M,Vpk=Vpk,vn=vn,snr=Vpk/vn,area=area,hpk=hpk,comps=comps,A_post=A_post,
             tpk=t[h.argmax()])
    return out


cols={"③ バルク暗電流（増倍）":"#bcbd22","④ 表面暗電流":"#8c564b","⑤ R_f 熱雑音":"#1f77b4",
      "⑥ オペアンプ i_n":"#17becf","⑦ オペアンプ e_n":"#9467bd","⑧ HV/R_b":"#7f7f7f"}


def tia_char(Cf,GBW=GBW):
    """−3 dB 帯域、ゲインピーキング、位相余裕"""
    f=np.logspace(2,10,40000); m=model(f,Cf,GBW); H=abs(m["ZT"]/Rf)
    s_=2j*np.pi*f; Zcd=1/(s_*Cd); Zk=1/(1/Rb+s_*Cbyp); ZG=1/(1/(Zcd+Zk)+s_*(Cin+Cstray))
    NG=1+Rf/(1+s_*Rf*Cf)/ZG; A=A0/(1+1j*f*A0/GBW); Tl=A/NG
    ic=np.argmin(abs(abs(Tl)-1))
    return dict(bw=f[np.argmax(H<1/np.sqrt(2))], peak=20*np.log10(H.max()), pm=180+np.degrees(np.angle(Tl[ic])))
cols={"③ バルク暗電流（増倍）":"#bcbd22","④ 表面暗電流":"#8c564b","⑤ R_f 熱雑音":"#1f77b4",
      "⑥ オペアンプ i_n":"#17becf","⑦ オペアンプ e_n":"#9467bd","⑧ HV/R_b":"#7f7f7f"}

if __name__=="__main__":
    ch0=tia_char(Cf0)
    # ---------- 計算 1: M ごとの S/N（TIA のみ、C_f=2 pF, GBW=145 MHz）----------
    Ms=np.logspace(np.log10(5),3,80)
    r1=[snr(M) for M in Ms]; s1=np.array([r["snr"] for r in r1]); i1=s1.argmax()
    fig,(a1,a2)=plt.subplots(2,1,figsize=(9,8.5),dpi=150,sharex=True,gridspec_kw={"height_ratios":[1.2,1]})
    a1.loglog(Ms,s1,"g-",lw=2.6,label=f"TIA のみ（C_f = 2 pF、GBW = 145 MHz、帯域 {ch0['bw']/1e3:.0f} kHz）")
    a1.axvspan(20,300,color="gray",alpha=.08); a1.text(22,s1.min()*1.1,"ゲイン式の適用範囲 M≈20〜300 [18]",fontsize=8,color="dimgray")
    a1.annotate(f"最大 S/N = {s1[i1]:.3f}\nM ≈ {Ms[i1]:.0f}（{V_of_M(Ms[i1]):.0f} V、式の適用範囲外）",(Ms[i1],s1[i1]),
                xytext=(Ms[i1]/12,s1[i1]*0.3),arrowprops=dict(arrowstyle="->",color="g"),color="g")
    a1.set_ylabel("S/N（波高値 / 雑音 RMS）"); a1.grid(True,which="both",alpha=.3); a1.legend(fontsize=9,loc="upper left")
    a1.set_title(f"光子 1 個（デルタ入力）の S/N と APD 増倍率 M（TIA のみ、トータルゲイン {G_TOTAL:.0e} 固定）")
    for n,c in cols.items(): a2.loglog(Ms,[r["comps"][n]*1e3 for r in r1],color=c,lw=1.6,label=n)
    a2.loglog(Ms,[r["vn"]*1e3 for r in r1],"k-",lw=2.4,label="雑音 合計")
    a2.loglog(Ms,[r["Vpk"]*1e3 for r in r1],"r--",lw=2.4,label="信号 波高値（一定）")
    a2.set_xlabel("APD 増倍率 M"); a2.set_ylabel("出力 [mV]"); a2.grid(True,which="both",alpha=.3); a2.legend(fontsize=8,ncol=2,loc="upper right")
    fig.tight_layout(); fig.savefig("images/fig8_pulse_snr_vs_M.png"); plt.close()

    # ---------- 計算 2: 帯域を変える（(a) C_f のみ、(b) GBW のみ）----------
    Cfs=np.array([0.5,0.7,1.0,1.5,2.0,3,4,6,8,12,16,24,32,48,64,100])*1e-12
    GBWs=np.array([5,10,20,30,50,70,100,145,200,300,500,700,1000,2000])*1e6
    Mlist=[50,300]
    resA={M:[(tia_char(Cf),snr(M,Cf=Cf)) for Cf in Cfs] for M in Mlist}
    resB={M:[(tia_char(Cf0,G),snr(M,GBW=G)) for G in GBWs] for M in Mlist}
    fig,axs=plt.subplots(3,2,figsize=(13,11),dpi=150,sharex="col")
    for col,(res,xs,sc,xl,ttl,mk) in enumerate([(resA,Cfs,1e12,"帰還容量 C_f [pF]","(a) C_f のみ変更（GBW = 145 MHz）","o"),
                                               (resB,GBWs,1e-6,"オペアンプの GBW [MHz]","(b) GBW のみ変更（C_f = 2 pF）","s")]):
        x=xs*sc
        for M,c in [(50,"#1f77b4"),(300,"#d62728")]:
            sn=np.array([b_["snr"] for _,b_ in res[M]]); pm=np.array([a_["pm"] for a_,_ in res[M]])
            axs[0,col].loglog(x,sn,mk+"-",color=c,ms=5,lw=1.8,label=f"M = {M}")
            axs[0,col].loglog(x[pm<45],sn[pm<45],"o",color="none",mec="k",ms=10,mew=1.2)
            j=sn.argmax(); axs[0,col].plot(x[j],sn[j],"k*",ms=13)
            axs[1,col].loglog(x,[b_["vn"]*1e3 for _,b_ in res[M]],mk+"--",color=c,ms=4,lw=1.4,label=f"雑音 RMS（M = {M}）")
        axs[1,col].loglog(x,[b_["Vpk"]*1e3 for _,b_ in res[50]],"k-",lw=2.2,label="波高値（M によらず同じ）")
        axs[2,col].loglog(x,[a_["bw"]/1e3 for a_,_ in res[50]],mk+"-",color="#2ca02c",lw=1.8,label="TIA の −3 dB 帯域")
        ax2=axs[2,col].twinx(); ax2.semilogx(x,[a_["pm"] for a_,_ in res[50]],"k:",lw=1.6); ax2.set_ylabel("位相余裕 [°]（点線）"); ax2.set_ylim(0,95)
        ax2.axhline(45,color="gray",lw=0.8)
        axs[0,col].plot([],[],"o",color="none",mec="k",ms=10,label="位相余裕 < 45°"); axs[0,col].plot([],[],"k*",ms=11,label="S/N 最大")
        axs[0,col].set_title(ttl); axs[0,col].set_ylabel("S/N"); axs[0,col].legend(fontsize=8)
        axs[1,col].set_ylabel("出力 [mV]"); axs[1,col].legend(fontsize=8)
        axs[2,col].set_ylabel("帯域 [kHz]"); axs[2,col].set_xlabel(xl); axs[2,col].legend(fontsize=8,loc="upper center")
        for r in range(3): axs[r,col].grid(True,which="both",alpha=.3)
    fig.suptitle(f"光子 1 個の S/N と TIA の帯域（TIA のみ、LPF なし、トータルゲイン {G_TOTAL:.0e} 固定）",fontsize=13)
    fig.tight_layout(); fig.savefig("images/fig9_pulse_snr_vs_bw.png"); plt.close()

    # ---------- 波形 ----------
    fig,(b1,b2)=plt.subplots(2,1,figsize=(9,8.5),dpi=150)
    for Cf,c in [(32e-12,"#8c564b"),(8e-12,"#ff7f0e"),(2e-12,"#1f77b4"),(1e-12,"#2ca02c"),(0.5e-12,"#d62728")]:
        ch=tia_char(Cf)
        if ch["pm"]<45: continue                     # 位相余裕 45° 未満は表示しない
        h=pulse(Cf); v=G_TOTAL*q*Rf*h; n=int(20e-6*FS)
        b1.plot(t[:n]*1e6,v[:n]*1e3,color=c,lw=1.7,label=f"C_f = {Cf*1e12:g} pF：帯域 {ch['bw']/1e3:.0f} kHz、位相余裕 {ch['pm']:.0f}°、波高 {v.max()*1e3:.3f} mV")
    b1.set_xlim(0,10); b1.set_title(f"(a) C_f を変更（GBW = 145 MHz）：光子 1 個の出力（面積 {G_TOTAL*q*Rf*1e12:.0f} pV·s で一定、位相余裕 45° 未満は非表示）")
    for G,c in [(10e6,"#8c564b"),(30e6,"#ff7f0e"),(50e6,"#9467bd"),(145e6,"#1f77b4"),(500e6,"#2ca02c"),(2000e6,"#d62728")]:
        ch=tia_char(Cf0,G)
        if ch["pm"]<45: continue                     # 位相余裕 45° 未満は表示しない
        h=pulse(Cf0,None,G); v=G_TOTAL*q*Rf*h; n=int(20e-6*FS)
        b2.plot(t[:n]*1e6,v[:n]*1e3,color=c,lw=1.7,label=f"GBW = {G/1e6:g} MHz：帯域 {ch['bw']/1e3:.0f} kHz、位相余裕 {ch['pm']:.0f}°、波高 {v.max()*1e3:.3f} mV")
    b2.set_xlim(0,3); b2.set_title("(b) GBW を変更（C_f = 2 pF、位相余裕 45° 未満は非表示）")
    for b in (b1,b2): b.grid(True,alpha=.3); b.legend(fontsize=7.5); b.set_ylabel("出力電圧 [mV]")
    b2.set_xlabel("時間 [µs]")
    fig.tight_layout(); fig.savefig("images/fig10_pulse_waveforms.png"); plt.close()

    # ---------- 数値 ----------
    print(f"base: BW={ch0['bw']/1e3:.1f}kHz PM={ch0['pm']:.1f} peak={ch0['peak']:.2f}dB  area[pVs]={G_TOTAL*q*Rf*1e12:.2f}")
    print(f"[calc1] max SNR={s1[i1]:.5f} at M={Ms[i1]:.0f}")
    for M in [10,20,50,100,156,200,300,500]:
        r=snr(M); print(f"  M={M:4d} V={V_of_M(M):6.1f} Vpk={r['Vpk']*1e3:.4f} vn={r['vn']*1e3:.3f} SNR={r['snr']:.5f} 1/SNR={1/r['snr']:.0f} | "+" ".join(f"{n[:1]}{v*1e3:.2f}" for n,v in r['comps'].items()))
    for name,res,xs,unit,sc in [("Cf",resA,Cfs,"pF",1e12),("GBW",resB,GBWs,"MHz",1e-6)]:
        for M in Mlist:
            sn=np.array([b["snr"] for _,b in res[M]]); j=sn.argmax()
            print(f"[calc2-{name}] M={M} best {name}={xs[j]*sc:g}{unit} BW={res[M][j][0]['bw']/1e3:.0f}kHz SNR={sn[j]:.5f}")
            for x,(a,b) in zip(xs,res[M]):
                print(f"    {name}={x*sc:7g}{unit} BW={a['bw']/1e3:8.1f}kHz PM={a['pm']:5.1f} pk={a['peak']:5.2f}dB Vpk={b['Vpk']*1e3:.4f} vn={b['vn']*1e3:8.3f} SNR={b['snr']:.5f} tpk={b['tpk']*1e9:.0f}ns")
