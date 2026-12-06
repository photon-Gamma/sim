"""信号ゲイン |Z_T| の周波数特性：R_f = 100 kΩ、GBW = 10 MHz、C_f は位相余裕 60°（C_d 80 pF / 5 pF）"""
import numpy as np, json
src=open("pulse_snr.py",encoding="utf-8").read().split('if __name__=="__main__":')[0]
exec(src)
import matplotlib.pyplot as plt
from matplotlib import font_manager
_av={ft.name for ft in font_manager.fontManager.ttflist}
for _fnt in ["Noto Sans JP","Noto Sans CJK JP"]:
    if _fnt in _av: plt.rcParams["font.family"]=_fnt; break
plt.rcParams.update({"axes.unicode_minus":False,"font.size":14,"axes.labelsize":15,"xtick.labelsize":13,"ytick.labelsize":13,"legend.fontsize":12})
G=10e6
def cf_for_pm(G,target=60.0):
    lo,hi=0.01e-12,60e-12
    for _ in range(45):
        mid=np.sqrt(lo*hi)
        if tia_char(mid,G)["pm"]<target: lo=mid
        else: hi=mid
    return hi
f=np.logspace(2,9,4000)
fig,(a1,a3,a2)=plt.subplots(3,1,figsize=(9,9.2),dpi=150,sharex=True,gridspec_kw={"height_ratios":[1.5,1.3,1]})
A_ol=A0/(1+1j*f*A0/G)
a3.semilogx(f,20*np.log10(abs(A_ol)),color="black",lw=2.6,label="オペアンプの開ループゲイン |A|（GBW 10 MHz）")
for cd,c in [(80e-12,"#B22222"),(5e-12,"#2F6DB5")]:
    Cd=cd; cf=cf_for_pm(G); ch=tia_char(cf,G); ZT=model(f,cf,G)["ZT"]
    lab=f"C_d = {cd*1e12:.0f} pF（C_f = {cf*1e12:.2f} pF、帯域 {ch['bw']/1e6:.2f} MHz、位相余裕 {ch['pm']:.0f}°）"
    print(lab, "peak",round(ch["peak"],2),"dB  RfCf fc",1/(2*np.pi*Rf*cf)/1e6)
    a1.semilogx(f,20*np.log10(abs(ZT)),color=c,lw=2.8,label=lab)
    a1.axvline(ch["bw"],color=c,ls=":",lw=1.6)
    s_=2j*np.pi*f; Zcd=1/(s_*Cd); Zk=1/(1/Rb+s_*Cbyp); ZG=1/(1/(Zcd+Zk)+s_*(Cin+Cstray)); NG=1+Rf/(1+s_*Rf*cf)/ZG
    ic=np.argmin(abs(abs(A_ol)-abs(NG)))
    a3.semilogx(f,20*np.log10(abs(NG)),color=c,lw=2.4,ls="--",label=f"ノイズゲイン |NG|（C_d = {cd*1e12:.0f} pF）")
    a3.plot(f[ic],20*np.log10(abs(NG[ic])),"o",color=c,ms=8); a3.annotate(f"交点 {f[ic]/1e6:.1f} MHz",(f[ic],20*np.log10(abs(NG[ic]))),xytext=((8,8) if cd>10e-12 else (2e7,4)),textcoords=("offset points" if cd>10e-12 else "data"),color=c,fontsize=12,arrowprops=(None if cd>10e-12 else dict(arrowstyle="-",color=c,lw=1)))
    print("cross",f[ic]/1e6)
    ph=np.unwrap(np.angle(ZT)); a2.semilogx(f,np.degrees(ph),color=c,lw=2.6)
a1.axhline(100-3,color="gray",ls="--",lw=1.2); a1.text(1.3e2,100-3-4.5,"−3 dB（97 dBΩ）",color="gray",fontsize=12)
a1.set_ylim(20,105); a1.set_ylabel("信号ゲイン |Z_T| [dBΩ]")
a1.set_title("信号ゲインの周波数特性（R_f = 100 kΩ、GBW = 10 MHz、C_f は位相余裕 60°）",fontsize=14)
a1.legend(loc="lower left",fontsize=11.5); a1.grid(True,which="both",alpha=.3)
a3.set_ylim(-10,120); a3.set_ylabel("ゲイン [dB]"); a3.legend(loc="upper right",fontsize=11); a3.grid(True,which="both",alpha=.3)
a3.text(1.3e2,12,"交点（ループゲイン 1）で位相余裕 60°",fontsize=11.5,color="#555555")
a2.set_ylabel("|Z_T| の位相 [°]"); a2.set_xlabel("周波数 [Hz]"); a2.set_ylim(-200,10); a2.set_yticks([-180,-135,-90,-45,0]); a2.grid(True,which="both",alpha=.3)
a2.text(1.3e2,-190,"反転（180°）を除いた位相。点線は −3 dB 帯域",fontsize=11.5,color="#555555")
fig.tight_layout(); fig.savefig("images/fig22_zt_gbw10.png"); plt.close()
