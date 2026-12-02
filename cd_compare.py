"""APD 端子間容量 C_d = 80 pF（S8664-55）と 5 pF の比較（TIA のみ、LPF なし）
   pulse_snr.py のモデルを使い、C_d だけを変える。その他の APD パラメータは同じ。"""
import numpy as np
src=open("pulse_snr.py",encoding="utf-8").read().split('if __name__=="__main__":')[0]
exec(src)
import matplotlib.pyplot as plt

CDS=[80e-12,5e-12]; CLR={80e-12:"#1f77b4",5e-12:"#d62728"}
Ms=np.logspace(np.log10(5),3,60)
Cfs=np.array([0.1,0.15,0.2,0.3,0.5,0.7,1.0,1.5,2.0,3,4,6,8,12,16,24,32,48,64,100])*1e-12
GBWs=np.array([5,10,20,30,50,70,100,145,200,300,500,700,1000,2000])*1e6
R={}
for cd in CDS:
    Cd=cd                                   # モデルのグローバル変数を書き換える
    R[cd]=dict(
        base=tia_char(Cf0),
        m=[snr(M) for M in Ms],
        cf={M:[(tia_char(c),snr(M,Cf=c)) for c in Cfs] for M in [50,300]},
        gbw={M:[(tia_char(Cf0,g),snr(M,GBW=g)) for g in GBWs] for M in [50,300]},
        # 位相余裕 45° 以上の条件だけ波形を計算・表示する
        pulse_cf=[(c,tia_char(c),G_TOTAL*q*Rf*pulse(c)) for c in [0.3e-12,0.5e-12,1e-12,2e-12,8e-12] if tia_char(c)["pm"]>=45],
    )
Cd=80e-12

# ---------- 図 11: 比較 ----------
fig,axs=plt.subplots(2,2,figsize=(13,10),dpi=150)
ax=axs[0,0]
for cd in CDS:
    s=np.array([r["snr"] for r in R[cd]["m"]])
    ax.loglog(Ms,s,"-",color=CLR[cd],lw=2.4,label=f"C_d = {cd*1e12:g} pF（C_f = 2 pF、GBW = 145 MHz）")
ax.axvspan(20,300,color="gray",alpha=.08)
ax.set_xlabel("APD 増倍率 M"); ax.set_ylabel("S/N"); ax.set_title("計算 1：増倍率 M と S/N"); ax.grid(True,which="both",alpha=.3); ax.legend(fontsize=8)
for col,(key,xs,sc,xl,ttl) in enumerate([("cf",Cfs,1e12,"帰還容量 C_f [pF]","計算 2(a)：C_f のみ変更（GBW = 145 MHz）"),
                                       ("gbw",GBWs,1e-6,"オペアンプの GBW [MHz]","計算 2(b)：GBW のみ変更（C_f = 2 pF）")]):
    ax=axs[0,1] if col==0 else axs[1,0]
    for cd in CDS:
        for M,ls in [(50,"o-"),(300,"s--")]:
            sn=np.array([b["snr"] for _,b in R[cd][key][M]]); pm=np.array([a["pm"] for a,_ in R[cd][key][M]]); x=xs*sc
            ax.loglog(x,sn,ls,color=CLR[cd],ms=4,lw=1.7,label=f"C_d = {cd*1e12:g} pF、M = {M}")
            ax.loglog(x[pm<45],sn[pm<45],"o",color="none",mec="k",ms=9,mew=1)
            ok=pm>=45; j=np.where(ok)[0][sn[ok].argmax()]; ax.plot(x[j],sn[j],"k*",ms=12)
    ax.plot([],[],"o",color="none",mec="k",ms=9,label="位相余裕 < 45°"); ax.plot([],[],"k*",ms=10,label="位相余裕 ≥ 45° での最大")
    ax.set_xlabel(xl); ax.set_ylabel("S/N"); ax.set_title(ttl); ax.grid(True,which="both",alpha=.3); ax.legend(fontsize=7,ncol=2)
ax=axs[1,1]
for cd in CDS:
    for c,ch,v in R[cd]["pulse_cf"]:
        n=int(3e-6*FS); ls="-" if cd==5e-12 else ":"
        ax.plot(t[:n]*1e6,v[:n]*1e3,ls,lw=1.6,label=f"C_d={cd*1e12:g} pF, C_f={c*1e12:g} pF（位相余裕 {ch['pm']:.0f}°）")
ax.set_xlim(0,2); ax.set_xlabel("時間 [µs]"); ax.set_ylabel("出力 [mV]"); ax.set_title("光子 1 個の出力波形（GBW = 145 MHz、G = 1e4、位相余裕 45° 未満は非表示）")
ax.grid(True,alpha=.3); ax.legend(fontsize=7)
fig.suptitle("APD 端子間容量 C_d = 80 pF と 5 pF の比較（TIA のみ、トータルゲイン 1e4 固定）",fontsize=13)
fig.tight_layout(); fig.savefig("images/fig11_cd_compare.png"); plt.close()

# ---------- 数値 ----------
for cd in CDS:
    b=R[cd]["base"]; print(f"===== Cd={cd*1e12:g}pF  base(Cf=2p,GBW=145M): BW={b['bw']/1e3:.0f}kHz PM={b['pm']:.1f} peak={b['peak']:.2f}dB CT={(cd+6.6e-12+0.5e-12)*1e12:.1f}pF")
    for M in [10,20,50,100,156,200,300,500]:
        r=snr(M) if False else None
    Cd=cd
    for M in [10,20,50,100,156,200,300,500]:
        r=snr(M); print(f"  M={M:4d} Vpk={r['Vpk']*1e3:.4f} vn={r['vn']*1e3:8.3f} SNR={r['snr']:.5f} 1/SNR={1/r['snr']:6.0f} | "+" ".join(f"{n[:1]}{v*1e3:.2f}" for n,v in r['comps'].items()))
    s=np.array([r["snr"] for r in R[cd]["m"]]); print(f"  max over M: {s.max():.4f} at M={Ms[s.argmax()]:.0f}")
    for key,xs,sc,u in [("cf",Cfs,1e12,"pF"),("gbw",GBWs,1e-6,"MHz")]:
        for M in [50,300]:
            print(f"  [{key}] M={M}")
            for x,(a,b2) in zip(xs,R[cd][key][M]):
                print(f"     {x*sc:7g}{u} BW={a['bw']/1e3:8.1f}kHz PM={a['pm']:5.1f} pk={a['peak']:5.2f} Vpk={b2['Vpk']*1e3:.4f} vn={b2['vn']*1e3:8.3f} SNR={b2['snr']:.5f}")
    Cd=80e-12
