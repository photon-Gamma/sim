"""発表用：帯域を伸ばしたときの光子 1 個の S/N（TIA のみ、後段フィルタなし、C_d = 80 pF、M = 50）
 (1) C_f だけを変える（GBW 145 MHz 固定）
 (2) GBW を変え、各 GBW で C_f を位相余裕 60° に合わせる
 横軸は TIA の信号帯域（−3 dB）。pulse_snr.py のモデルを使う"""
import numpy as np, json
src=open("pulse_snr.py",encoding="utf-8").read().split('if __name__=="__main__":')[0]
exec(src)
import matplotlib.pyplot as plt
from matplotlib import font_manager
_av={ft.name for ft in font_manager.fontManager.ttflist}
for _fnt in ["Noto Sans JP","Noto Sans CJK JP"]:
    if _fnt in _av: plt.rcParams["font.family"]=_fnt; break
plt.rcParams.update({"axes.unicode_minus":False,"font.size":14,"axes.labelsize":15,"xtick.labelsize":13,"ytick.labelsize":13,"legend.fontsize":12})
M=50
def cf_for_pm(G,target=60.0):
    lo,hi=0.03e-12,60e-12
    for _ in range(45):
        mid=np.sqrt(lo*hi)
        if tia_char(mid,G)["pm"]<target: lo=mid
        else: hi=mid
    return hi
def row(Cf,G):
    c=tia_char(Cf,G); r=snr(M,Cf=Cf,GBW=G)
    return dict(Cf=Cf,GBW=G,bw=c["bw"],pm=c["pm"],peak=c["peak"],snr=r["snr"],vpk=r["Vpk"]/r["A_post"],vn=r["vn"]/r["A_post"])
Cfs=np.array([0.3,0.5,0.7,1.0,1.5,2.0,3,4,6,8,12,16])*1e-12
GBWs=np.array([5,10,20,30,50,70,100,145,200,300,500,1000,2000])*1e6
import os
if os.path.exists("bw_gbw_tied.json"):
    _d=json.load(open("bw_gbw_tied.json")); A=_d["Cf_only"]; B=_d["GBW_pm60"]
else:
    A=[row(c,145e6) for c in Cfs]
    B=[row(cf_for_pm(g),g) for g in GBWs]
print("== Cf only (GBW 145 MHz)")
for r in A: print(f"  Cf={r['Cf']*1e12:5.2f}pF BW={r['bw']/1e6:5.2f}MHz PM={r['pm']:5.1f} Vpk={r['vpk']*1e6:6.2f}uV vn={r['vn']*1e6:7.1f}uV S/N={r['snr']*1e3:.2f}e-3")
print("== GBW with Cf at PM 60")
for r in B: print(f"  GBW={r['GBW']/1e6:6g}MHz Cf={r['Cf']*1e12:5.2f}pF BW={r['bw']/1e6:5.2f}MHz PM={r['pm']:5.1f} pk={r['peak']:.2f}dB Vpk={r['vpk']*1e6:6.2f}uV vn={r['vn']*1e6:7.1f}uV S/N={r['snr']*1e3:.2f}e-3")
bw=np.array([r["bw"] for r in B]); sn=np.array([r["snr"] for r in B])
p=np.polyfit(np.log(bw),np.log(sn),1); q_=np.polyfit(np.log([r["GBW"] for r in B]),np.log(sn),1)
print(f"slope: S/N ∝ BW^{p[0]:.2f}, ∝ GBW^{q_[0]:.2f}")
json.dump(dict(Cf_only=A,GBW_pm60=B),open("bw_gbw_tied.json","w"),indent=1)

BLUE="#2F6DB5"; RED="#B22222"; NAVY="#241F45"
fig=plt.figure(figsize=(12.1,4.6),dpi=150)
gs=fig.add_gridspec(2,2,width_ratios=[1.25,1],height_ratios=[1,1.15],hspace=0.12,wspace=0.28)
a1=fig.add_subplot(gs[0,0]); a2=fig.add_subplot(gs[1,0],sharex=a1); a3=fig.add_subplot(gs[:,1])
for R,c,mk,lab in [(A,BLUE,"o","C_f を変える（GBW 145 MHz）"),(B,RED,"s","GBW を変える（C_f は位相余裕 60°）")]:
    x=np.array([r["bw"] for r in R])/1e6; pm=np.array([r["pm"] for r in R]); ok=pm>=45
    a1.plot(x,[r["vpk"]*1e6 for r in R],"--",color=c,lw=2.6)
    a1.plot(x,[r["vn"]*1e6 for r in R],":",color=c,lw=3)
    y=np.array([r["snr"] for r in R])*1e3
    a2.plot(x,y,"-",color=c,lw=3.2,label=lab)
    a2.plot(x[ok],y[ok],mk,color=c,ms=7); a2.plot(x[~ok],y[~ok],mk,color="white",mec=c,mew=2,ms=8)
for r in B:
    if r["GBW"]/1e6 in (10,145,1000):
        a2.annotate(f"{r['GBW']/1e6:g} MHz",(r["bw"]/1e6,r["snr"]*1e3),xytext=(-10,10),textcoords="offset points",fontsize=12,color=RED)
a1.plot([],[],"--",color="gray",lw=2.6,label="信号 V_pk"); a1.plot([],[],":",color="gray",lw=3,label="雑音 v_n")
a1.plot([],[],"-",color=BLUE,lw=3.2,label="C_f を変える（GBW 145 MHz）"); a1.plot([],[],"-",color=RED,lw=3.2,label="GBW を変える（C_f：位相余裕 60°）")
a1.plot([],[],"o",color="white",mec=NAVY,mew=2,ms=8,label="位相余裕 < 45°")
a1.set_yscale("log"); a1.set_ylim(0.3,3e7); a1.set_ylabel("µV"); a1.legend(loc="upper left",ncol=3,fontsize=10.5,columnspacing=0.8,handlelength=1.6); a1.grid(True,which="both",alpha=.3)
plt.setp(a1.get_xticklabels(),visible=False)
a2.text(0.985,0.95,"注釈の値は GBW",transform=a2.transAxes,ha="right",va="top",fontsize=12,color="#555555")
a2.set_xscale("log"); a2.set_ylim(0,9); a2.set_ylabel(r"S/N（$\times 10^{-3}$）"); a2.set_xlabel("信号ゲイン |Z_T| の −3 dB 帯域 [MHz]")
a2.grid(True,which="both",alpha=.3)
# 波形：GBW を変えたとき（C_f は位相余裕 60°）
for g,c,ls in [(10e6,"#E8A090","-"),(145e6,"#D0503C","-"),(1000e6,"#7A1010","-")]:
    r=[rr for rr in B if rr["GBW"]==g][0]
    h=pulse(r["Cf"],None,g); n=int(1.5e-6*FS)
    a3.plot(t[:n]*1e6,M*q*Rf*h[:n]*1e6,color=c,lw=3,ls=ls,label=f"GBW {g/1e6:g} MHz（C_f {r['Cf']*1e12:.2f} pF）")
a3.set_xlim(0,1.5); a3.set_ylim(-1.0,11.5); a3.axhline(0,color="gray",lw=1); a3.set_xlabel("時間 [µs]"); a3.set_ylabel("TIA 出力 [µV]（M = 50）")
a3.legend(loc="upper right",fontsize=11); a3.grid(True,alpha=.3)
fig.subplots_adjust(left=0.07,right=0.985,top=0.97,bottom=0.13)
fig.savefig("images/fig19_bw_gbw_tied.png"); plt.close()
