"""TIA の回路ゲインとノイズゲインを C_d・C_f ごとに描く（GBW = 145 MHz、AD8065 単一極モデル）
   出力先: images/tia_gain/
   - 回路ゲイン  : APD 電流 → TIA 出力のトランスインピーダンス |Z_T|（バイアス回路での分流を含む）
   - ノイズゲイン: 理想値 |NG| = |1 + Z_f/Z_G|（e_n にかかるゲイン [6][7]）と、実効値 |NG/(1+NG/A)|
   - 開ループゲイン |A|。|A| と |NG| の交点がループの交差周波数で、そこで位相余裕を求める
"""
import numpy as np, os
src=open("pulse_snr.py",encoding="utf-8").read().split('if __name__=="__main__":')[0]
exec(src)
import matplotlib.pyplot as plt
OUT="images/tia_gain"; os.makedirs(OUT,exist_ok=True)

CASES={80e-12:[0.5,0.7,1.0,1.5,2.0,4.0,8.0], 5e-12:[0.2,0.3,0.5,1.0,2.0,4.0,8.0]}   # C_f [pF]
f=np.logspace(2,9,4000)

def curves(Cf):
    m=model(f,Cf); s_=2j*np.pi*f
    Zcd=1/(s_*Cd); Zk=1/(1/Rb+s_*Cbyp); ZG=1/(1/(Zcd+Zk)+s_*(Cin+Cstray))
    Zf=Rf/(1+s_*Rf*Cf); NG=1+Zf/ZG; A=A0/(1+1j*f*A0/GBW)
    return m["ZT"], NG, m["NGL"], A

summary=[]
for cd,cfl in CASES.items():
    Cd=cd
    # ---- 個別の図（C_d, C_f ごと）----
    for cfp in cfl:
        Cf=cfp*1e-12; ZT,NG,NGL,A=curves(Cf); ch=tia_char(Cf)
        CT=Cd+Cin+Cstray; fz=1/(2*np.pi*Rf*(CT+Cf)); fp=1/(2*np.pi*Rf*Cf)
        fig,(a1,a2,a3)=plt.subplots(3,1,figsize=(9,10),dpi=130,sharex=True,gridspec_kw={"height_ratios":[3,1.6,3]})
        a1.semilogx(f,20*np.log10(abs(ZT)),"#1f77b4",lw=2.2,label="|Z_T|（APD 電流 → 出力）")
        a1.axhline(20*np.log10(Rf),color="k",ls=":",lw=1); a1.text(150,20*np.log10(Rf)+1.5,"R_f = 100 kΩ（100 dBΩ）",fontsize=8)
        a1.axvline(ch["bw"],color="#1f77b4",ls=":"); a1.text(ch["bw"]*1.1,60,f"−3 dB：{ch['bw']/1e3:.0f} kHz",color="#1f77b4",fontsize=9)
        a1.set_ylim(30,max(115,20*np.log10(abs(ZT).max())+5)); a1.set_ylabel("回路ゲイン [dBΩ]"); a1.grid(True,which="both",alpha=.3); a1.legend(fontsize=8,loc="lower left")
        a2.semilogx(f,np.degrees(np.unwrap(np.angle(ZT))),"#1f77b4",lw=1.8)   # 反転増幅の 180° を除いた位相（DC で 0°）
        a2.set_ylabel("位相 [°]\n（反転の 180° を除く）"); a2.grid(True,which="both",alpha=.3)
        a3.loglog(f,abs(A),"k",lw=2,label="開ループゲイン |A|（GBW 145 MHz、A0 113 dB）")
        a3.loglog(f,abs(NG),"#9467bd",lw=2.2,label="ノイズゲイン |NG| = |1 + Z_f/Z_G|")
        a3.loglog(f,abs(NGL),"#9467bd",ls="--",lw=1.6,label="実効ノイズゲイン |NG/(1+NG/A)|（e_n → 出力）")
        a3.axhline(1+CT/Cf,color="#9467bd",ls=":",lw=1); a3.text(150,(1+CT/Cf)*1.2,f"1 + C_T/C_f = {1+CT/Cf:.1f}",color="#9467bd",fontsize=8)
        for x,t_,yy in [(fz,"f_z",0.03),(fp,"f_p",0.1)]:
            a3.axvline(x,color="gray",ls=":"); a3.text(x*1.1,yy,f"{t_} = {x/1e3:.0f} kHz",fontsize=8,color="dimgray")
        a3.set_ylim(1e-2,1e6); a3.set_ylabel("ゲイン [V/V]"); a3.set_xlabel("周波数 [Hz]"); a3.grid(True,which="both",alpha=.3); a3.legend(fontsize=8,loc="upper right")
        warn="" if ch["pm"]>=45 else "　※位相余裕 45° 未満"
        fig.suptitle(f"TIA 回路ゲインとノイズゲイン：C_d = {cd*1e12:g} pF、C_f = {cfp:g} pF（C_T = {CT*1e12:.1f} pF）\n"
                     f"帯域 {ch['bw']/1e3:.0f} kHz、ピーキング {max(ch['peak'],0):.1f} dB、位相余裕 {ch['pm']:.0f}°{warn}",fontsize=11,color="k" if not warn else "#c0392b")
        fig.tight_layout(); name=f"{OUT}/tia_gain_Cd{cd*1e12:g}pF_Cf{cfp:g}pF.png".replace(".","p",0)
        fig.savefig(f"{OUT}/tia_gain_Cd{cd*1e12:g}pF_Cf{str(cfp).replace('.','p')}pF.png"); plt.close()
        summary.append((cd*1e12,cfp,CT*1e12,ch["bw"]/1e3,max(ch["peak"],0),ch["pm"],1+CT/Cf,fz/1e3,fp/1e3))
    # ---- まとめの図（C_d ごとに C_f を重ねる）----
    fig,(a1,a2)=plt.subplots(2,1,figsize=(9,9),dpi=140,sharex=True)
    cmap=plt.get_cmap("viridis")
    for i,cfp in enumerate(cfl):
        Cf=cfp*1e-12; ZT,NG,NGL,A=curves(Cf); ch=tia_char(Cf); c=cmap(i/(len(cfl)-1))
        ls="-" if ch["pm"]>=45 else ":"
        a1.semilogx(f,20*np.log10(abs(ZT)),ls,color=c,lw=1.9,label=f"C_f = {cfp:g} pF（{ch['bw']/1e3:.0f} kHz、位相余裕 {ch['pm']:.0f}°）")
        a2.loglog(f,abs(NGL),ls,color=c,lw=1.9,label=f"C_f = {cfp:g} pF")
    a2.loglog(f,abs(A),"k",lw=2,label="|A|")
    a1.set_ylim(30,125); a1.set_ylabel("回路ゲイン |Z_T| [dBΩ]"); a1.grid(True,which="both",alpha=.3); a1.legend(fontsize=7.5,loc="lower left")
    a1.set_title(f"C_d = {cd*1e12:g} pF：TIA 回路ゲイン（点線は位相余裕 45° 未満）")
    a2.set_ylim(1e-1,1e4); a2.set_ylabel("実効ノイズゲイン |NG/(1+NG/A)|"); a2.set_xlabel("周波数 [Hz]"); a2.grid(True,which="both",alpha=.3); a2.legend(fontsize=7.5,ncol=2,loc="upper left")
    a2.set_title(f"C_d = {cd*1e12:g} pF：ノイズゲイン（e_n → 出力）と開ループゲイン")
    fig.tight_layout(); fig.savefig(f"{OUT}/overview_Cd{cd*1e12:g}pF.png"); plt.close()
Cd=80e-12
print("Cd[pF] Cf[pF] CT[pF] BW[kHz] peak[dB] PM[deg] NGhf fz[kHz] fp[kHz]")
for r in summary: print("%5g %5g %6.1f %8.0f %6.2f %6.1f %6.1f %7.1f %7.0f"%r)
