"""発表用: 回路の帯域と光子 1 個の S/N（M = 50、C_d = 80 pF、TIA のみ・LPF なし）。pulse_snr.py のモデルを使う
   (a) C_f を変える（GBW 145 MHz）  (b) GBW を変える（C_f 2 pF）"""
import numpy as np, json
src=open("pulse_snr.py",encoding="utf-8").read().split('if __name__=="__main__":')[0]
exec(src)
import matplotlib.pyplot as plt
from matplotlib import font_manager
_av={ft.name for ft in font_manager.fontManager.ttflist}
for _fnt in ["Noto Sans JP","Noto Sans CJK JP"]:
    if _fnt in _av: plt.rcParams["font.family"]=_fnt; break
plt.rcParams.update({"axes.unicode_minus":False,"font.size":16,"axes.labelsize":17,"xtick.labelsize":15,"ytick.labelsize":15,"legend.fontsize":14})
M=50
Cfs=np.array([0.3,0.5,0.7,1.0,1.5,2.0,3,4,6,8,12,16])*1e-12
GBWs=np.array([5,10,20,30,50,70,100,145,200,300,500,1000])*1e6
def row(Cf,G):
    c=tia_char(Cf,G); r=snr(M,Cf=Cf,GBW=G)
    return dict(bw=c["bw"],pm=c["pm"],snr=r["snr"],vpk=r["Vpk"]/r["A_post"],vn=r["vn"]/r["A_post"],hpk=r["hpk"])
A=[row(c,145e6) for c in Cfs]; B=[row(2e-12,g) for g in GBWs]; B1=[row(1e-12,g) for g in GBWs]
for lab,xs,R,u,sc in [("Cf",Cfs,A,"pF",1e12),("GBW Cf=2p",GBWs,B,"MHz",1e-6),("GBW Cf=1p",GBWs,B1,"MHz",1e-6)]:
    print("==",lab)
    for x,r in zip(xs,R): print(f"  {x*sc:6g}{u}: BW={r['bw']/1e3:8.0f} kHz PM={r['pm']:5.1f} Vpk={r['vpk']*1e6:6.2f} uV vn={r['vn']*1e6:7.1f} uV S/N={r['snr']:.5f}")
NAVY="#241F45"; BLUE="#2F6DB5"; LBLUE="#8FB3DE"; RED="#B22222"; LRED="#E8836B"; GRAY="#8C8C99"
plt.rcParams.update({"font.size":14,"axes.labelsize":15,"xtick.labelsize":13,"ytick.labelsize":13,"legend.fontsize":12})
fig,axs=plt.subplots(2,2,figsize=(12.1,4.6),dpi=150,sharex="col",gridspec_kw={"height_ratios":[1,1.15]})
def snr_curve(ax,x,R,c,ls,mk,lab):
    y=np.array([r["snr"] for r in R])*1e3; pm=np.array([r["pm"] for r in R]); ok=pm>=45
    ax.plot(x,y,ls,color=c,lw=3.2,label=lab)
    ax.plot(x[ok],y[ok],mk,color=c,ms=7); ax.plot(x[~ok],y[~ok],mk,color="white",mec=c,mew=2,ms=8)
    j=np.where(ok)[0][y[ok].argmax()]; ax.plot(x[j],y[j],"*",color=c,mec=NAVY,mew=1,ms=19,zorder=6)
def sv(ax,x,R,c,lab):
    ax.plot(x,[r["vpk"]*1e6 for r in R],"--",color=c,lw=2.6,label=f"信号 V_pk{lab}")
    ax.plot(x,[r["vn"]*1e6 for r in R],":",color=c,lw=3,label=f"雑音 v_n{lab}")
xa=Cfs*1e12; xb=GBWs*1e-6
sv(axs[0,0],xa,A,BLUE,""); snr_curve(axs[1,0],xa,A,BLUE,"-","o","S/N")
sv(axs[0,1],xb,B,RED,"（2 pF）"); sv(axs[0,1],xb,B1,LRED,"（1 pF）")
snr_curve(axs[1,1],xb,B,RED,"-","o","S/N（C_f 2 pF）"); snr_curve(axs[1,1],xb,B1,LRED,"-.","s","S/N（C_f 1 pF）")
for ax in axs[0]:
    ax.set_yscale("log"); ax.set_ylim(0.2,2e6); ax.grid(True,which="both",alpha=.3)
for ax in axs[1]:
    ax.set_ylim(1.0,7.8); ax.grid(True,which="both",alpha=.3)
for cfv,c in [(2e-12,RED),(1e-12,LRED)]:
    fp=1/(2*np.pi*Rf*cfv)/1e6
    for ax in axs[:,1]: ax.axvline(fp,color=c,lw=1.8,ls=(0,(1,2)))
    axs[1,1].text(fp*(0.92 if cfv==2e-12 else 1.08),4.4,f"C_f {cfv*1e12:g} pF：{fp:.2f} MHz",fontsize=12,color=c,rotation=90,
                  ha="right" if cfv==2e-12 else "left",va="center")
axs[1,0].set_xscale("log"); axs[1,1].set_xscale("log"); axs[1,1].set_xlim(0.5,1500)
axs[0,0].set_ylabel("µV"); axs[1,0].set_ylabel(r"S/N（$\times 10^{-3}$）")
axs[1,0].set_xlabel("(a) 帰還容量 C_f [pF]（GBW 145 MHz）"); axs[1,1].set_xlabel("(b) オペアンプの GBW [MHz]（点線：1/(2πR_fC_f)）")
axs[0,0].legend(loc="upper center",ncol=2); axs[0,1].legend(loc="upper right",ncol=2,fontsize=11)
axs[1,0].plot([],[],"o",color="white",mec=NAVY,mew=2,ms=8,label="位相余裕 < 45°"); axs[1,0].plot([],[],"*",color="white",mec=NAVY,mew=1.5,ms=14,label="位相余裕 ≥ 45° で最良")
axs[1,0].legend(loc="upper right",ncol=1,fontsize=11); axs[1,1].legend(loc="lower left",fontsize=11,bbox_to_anchor=(0.2,0.0))
fig.tight_layout(h_pad=0.4); fig.savefig("images/fig17_bw_snr_slide.png"); plt.close()
json.dump(dict(GBW1=[dict(x=float(x),**{k:float(v) for k,v in r.items()}) for x,r in zip(GBWs,B1)],Cf=[dict(x=float(x),**{k:float(v) for k,v in r.items()}) for x,r in zip(Cfs,A)],
               GBW=[dict(x=float(x),**{k:float(v) for k,v in r.items()}) for x,r in zip(GBWs,B)]),open("bw_slide.json","w"),indent=1)
