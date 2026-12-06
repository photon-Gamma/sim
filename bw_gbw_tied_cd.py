"""発表用：GBW ごとに C_f を位相余裕 60° に合わせて帯域を伸ばしたときの光子 1 個の S/N。C_d = 80 pF と 5 pF の比較
   （TIA のみ、後段フィルタなし、M = 50）。80 pF の値は bw_gbw_tied.json を使う"""
import numpy as np, json, os
src=open("pulse_snr.py",encoding="utf-8").read().split('if __name__=="__main__":')[0]
exec(src)
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter
from matplotlib import font_manager
_av={ft.name for ft in font_manager.fontManager.ttflist}
for _fnt in ["Noto Sans JP","Noto Sans CJK JP"]:
    if _fnt in _av: plt.rcParams["font.family"]=_fnt; break
plt.rcParams.update({"axes.unicode_minus":False,"font.size":14,"axes.labelsize":15,"xtick.labelsize":13,"ytick.labelsize":13,"legend.fontsize":12})
M=50
def cf_for_pm(G,target=60.0):
    lo,hi=0.02e-12,60e-12
    for _ in range(45):
        mid=np.sqrt(lo*hi)
        if tia_char(mid,G)["pm"]<target: lo=mid
        else: hi=mid
    return hi
def row(Cf,G):
    c=tia_char(Cf,G); r=snr(M,Cf=Cf,GBW=G)
    return dict(Cf=Cf,GBW=G,bw=c["bw"],pm=c["pm"],peak=c["peak"],snr=r["snr"],vpk=r["Vpk"]/r["A_post"],vn=r["vn"]/r["A_post"])
GBWs=np.array([5,10,20,30,50,70,100,145,200,300,500,1000,2000])*1e6
R80=json.load(open("bw_gbw_tied.json"))["GBW_pm60"]
if os.path.exists("bw_gbw_tied_5pF.json"): R5=json.load(open("bw_gbw_tied_5pF.json"))
else:
    Cd=5e-12; R5=[row(cf_for_pm(g),g) for g in GBWs]; Cd=80e-12
    json.dump(R5,open("bw_gbw_tied_5pF.json","w"),indent=1)
print("== Cd=5pF, GBW with Cf at PM 60")
for r in R5: print(f"  GBW={r['GBW']/1e6:6g}MHz Cf={r['Cf']*1e12:5.2f}pF BW={r['bw']/1e6:5.2f}MHz Vpk={r['vpk']*1e6:6.2f}uV vn={r['vn']*1e6:7.1f}uV S/N={r['snr']*1e3:.2f}e-3")
for lab,R in [("80",R80),("5",R5)]:
    bw=np.array([r["bw"] for r in R]); sn=np.array([r["snr"] for r in R]); print(lab,"slope BW",np.polyfit(np.log(bw),np.log(sn),1)[0])
RED="#B22222"; ORANGE="#2F6DB5"; NAVY="#241F45"  # 5 pF は青
fig=plt.figure(figsize=(12.1,4.6),dpi=150)
gs=fig.add_gridspec(2,2,width_ratios=[1.25,1],height_ratios=[1,1.15],hspace=0.12,wspace=0.28)
a1=fig.add_subplot(gs[0,0]); a2=fig.add_subplot(gs[1,0],sharex=a1); a3=fig.add_subplot(gs[:,1])
for R,c,mk,lab in [(R80,RED,"s","C_d = 80 pF"),(R5,ORANGE,"o","C_d = 5 pF")]:
    x=np.array([r["bw"] for r in R])/1e6; y=np.array([r["snr"] for r in R])*1e3
    a1.plot(x,[r["vpk"]*1e6 for r in R],"--",color=c,lw=2.6); a1.plot(x,[r["vn"]*1e6 for r in R],":",color=c,lw=3)
    a2.plot(x,y,"-",color=c,lw=3.2,marker=mk,ms=7,label=lab)
    for r in R:
        if r["GBW"]/1e6 in (1,10,145,1000): a2.annotate(f"{r['GBW']/1e6:g} MHz",(r["bw"]/1e6,r["snr"]*1e3),xytext=(4,6),textcoords="offset points",fontsize=11,color=c)
a1.plot([],[],"--",color="gray",lw=2.6,label="信号 V_pk"); a1.plot([],[],":",color="gray",lw=3,label="雑音 v_n")
a1.plot([],[],"-",color=RED,lw=3.2,label="C_d = 80 pF"); a1.plot([],[],"-",color=ORANGE,lw=3.2,label="C_d = 5 pF")
a1.set_yscale("log"); a1.set_ylim(0.3,3e7); a1.set_ylabel("µV"); a1.legend(loc="upper left",ncol=4,fontsize=11,columnspacing=0.8,handlelength=1.6); a1.grid(True,which="both",alpha=.3)
plt.setp(a1.get_xticklabels(),visible=False)
a2.text(0.015,0.04,"注釈の値は GBW",transform=a2.transAxes,ha="left",va="bottom",fontsize=12,color="#555555")
a2.set_xscale("log"); a2.set_yscale("log"); a2.set_ylim(1.5,40); a2.set_yticks([2,5,10,20]); a2.set_yticklabels(["2","5","10","20"]); a2.yaxis.set_minor_formatter(NullFormatter())
a2.set_ylabel(r"S/N（$\times 10^{-3}$）"); a2.set_xlabel("信号ゲイン |Z_T| の −3 dB 帯域 [MHz]（C_f は位相余裕 60°）"); a2.grid(True,which="both",alpha=.3)
# 右：S/N と GBW
for R,c,mk,lab in [(R80,RED,"s","C_d = 80 pF"),(R5,ORANGE,"o","C_d = 5 pF")]:
    a3.plot([r["GBW"]/1e6 for r in R],[r["snr"]*1e3 for r in R],"-",color=c,lw=3.2,marker=mk,ms=7,label=lab)
a3.set_xscale("log"); a3.set_yscale("log"); a3.set_ylim(1.5,40); a3.set_yticks([2,5,10,20]); a3.set_yticklabels(["2","5","10","20"]); a3.yaxis.set_minor_formatter(NullFormatter())
a3.set_xlabel("オペアンプの GBW [MHz]（C_f は位相余裕 60°）"); a3.set_ylabel(r"S/N（$\times 10^{-3}$）"); a3.legend(loc="upper right"); a3.grid(True,which="both",alpha=.3)
fig.subplots_adjust(left=0.07,right=0.985,top=0.97,bottom=0.13)
fig.savefig("images/fig20_bw_gbw_tied_cd.png"); plt.close()
