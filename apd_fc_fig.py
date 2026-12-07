"""付録用 fig23：S8664 シリーズの遮断周波数（データシート [9]）と CR 時定数 1/(2π·C_t·50 Ω) の比較"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
_av={ft.name for ft in font_manager.fontManager.ttflist}
for _fnt in ["Noto Sans JP","Noto Sans CJK JP"]:
    if _fnt in _av: plt.rcParams["font.family"]=_fnt; break
plt.rcParams.update({"axes.unicode_minus":False,"font.size":14,"axes.labelsize":15,"xtick.labelsize":13,"ytick.labelsize":13,"legend.fontsize":12.5})
ct=np.array([0.8,1.6,4,11,22,55,80,270]); fc=np.array([700,680,530,280,140,60,40,11]); names=["02K","05K","10K","20K","30K","50K","55","1010"]
c=np.logspace(np.log10(0.5),np.log10(400),200)
fig,a=plt.subplots(figsize=(6.4,4.6),dpi=150)
a.loglog(c,1/(2*np.pi*c*1e-12*50)/1e6,"--",color="#8C8C99",lw=2.2,label="CR 時定数 1/(2π·C_t·50 Ω)")
txs=0.49e-9; tcr=2.2*c*1e-12*50
a.loglog(c,0.35/np.sqrt(tcr**2+txs**2)/1e6,":",color="#2F6DB5",lw=2.4,label="CR ＋ 約 0.49 ns の合成（推定）")
a.loglog(ct,fc,"o",color="#B22222",ms=8,label="データシートの f_c（M = 50）")
for x,y,n in zip(ct,fc,names):
    a.annotate(n,(x,y),xytext=(6,4) if n!="55" else (6,6),textcoords="offset points",fontsize=11.5,color="#B22222" if n=="55" else "#333333",fontweight="bold" if n=="55" else None)
a.set_xlabel("端子間容量 C_t [pF]"); a.set_ylabel("遮断周波数 f_c [MHz]"); a.set_ylim(5,5000); a.set_xlim(0.5,400)
a.grid(True,which="both",alpha=.3); a.legend(loc="lower left",fontsize=11.5)
fig.tight_layout(); fig.savefig("images/fig23_apd_fc.png"); plt.close()
