"""付録用 fig21：信号ゲイン R_f と光子 1 個の S/N（C_d = 5 pF、信号帯域 1 MHz、M = 50）"""
import numpy as np, json, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter, FixedLocator
from matplotlib import font_manager
_av={ft.name for ft in font_manager.fontManager.ttflist}
for _fnt in ["Noto Sans JP","Noto Sans CJK JP"]:
    if _fnt in _av: plt.rcParams["font.family"]=_fnt; break
plt.rcParams.update({"axes.unicode_minus":False,"font.size":14,"axes.labelsize":15,"xtick.labelsize":13,"ytick.labelsize":13,"legend.fontsize":12})
D=json.load(open("rf_sweep.json")); RA,RB=D["A"],D["B"]
RED="#B22222"; BLUE="#2F6DB5"
x=np.array([r["Rf"] for r in RA])/1e3
XT=[10,20,50,100,200,500]
def xfmt(a):
    a.set_xscale("log"); a.xaxis.set_major_locator(FixedLocator(XT)); a.set_xticklabels([str(v) for v in XT]); a.xaxis.set_minor_formatter(NullFormatter())
    a.axvline(100,color="#8C8C99",ls="-.",lw=1.5)
fig=plt.figure(figsize=(12.1,4.6),dpi=150)
gs=fig.add_gridspec(2,2,width_ratios=[1.15,1],height_ratios=[1,1.15],hspace=0.12,wspace=0.28)
a1=fig.add_subplot(gs[0,0]); a2=fig.add_subplot(gs[1,0],sharex=a1); a3=fig.add_subplot(gs[:,1])
for R,c,mk,lab in [(RB,RED,"s","GBW 最小（C_f は位相余裕 60°）"),(RA,BLUE,"o","GBW 145 MHz 固定（C_f のみ調整）")]:
    a1.plot(x,[r["vpk"]*1e6 for r in R],"--",color=c,lw=2.6); a1.plot(x,[r["vn"]*1e6 for r in R],":",color=c,lw=3)
    a2.plot(x,[r["snr"]*1e3 for r in R],"-",color=c,lw=3.2,marker=mk,ms=7,label=lab)
a1.plot([],[],"--",color="gray",lw=2.6,label="信号 V_pk"); a1.plot([],[],":",color="gray",lw=3,label="雑音 v_n")
a1.set_yscale("log"); a1.set_ylim(0.1,2e4); a1.set_ylabel("µV"); a1.legend(loc="upper left",ncol=2,fontsize=12); a1.grid(True,which="both",alpha=.3)
xfmt(a1); plt.setp(a1.get_xticklabels(),visible=False)
a2.set_ylim(0,40); a2.set_ylabel(r"S/N（$\times 10^{-3}$）"); a2.set_xlabel("信号ゲイン R_f [kΩ]"); a2.legend(loc="upper left",fontsize=11.5); a2.grid(True,which="both",alpha=.3)
xfmt(a2)
# 右：GBW 最小の場合の雑音内訳
names={"⑦ オペアンプ e_n":("オペアンプ e_n（e_n·C）","#9467bd","-"),"③ バルク暗電流（増倍）":("暗電流（増倍あり）","#bcbd22","-"),
       "⑤ R_f 熱雑音":("R_f 熱雑音","#1f77b4","-"),"⑧ HV/R_b":("HV・R_b","#7f7f7f","-")}
a3.plot(x,[r["vpk"]*1e6*10 for r in RB],"--",color=RED,lw=2.6,label="信号 V_pk × 10")
for k,(lab,c,ls) in names.items():
    a3.plot(x,[r["comps"][k]*1e6 for r in RB],ls,color=c,lw=2.8,marker="o",ms=5,label=lab)
a3.set_yscale("log"); a3.set_ylim(1,1000); a3.set_ylabel("TIA 出力 [µV]"); a3.set_xlabel("信号ゲイン R_f [kΩ]")
a3.set_title("雑音の内訳（GBW 最小・赤線の場合）",fontsize=14); a3.legend(loc="upper left",fontsize=11.5); a3.grid(True,which="both",alpha=.3); xfmt(a3)
fig.subplots_adjust(left=0.07,right=0.985,top=0.93,bottom=0.13)
fig.savefig("images/fig21_rf_sweep.png"); plt.close()
