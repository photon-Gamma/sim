"""発表用: 光子 1 個の S/N と増倍率（C_d = 80 pF と 5 pF）。pulse_snr.py のモデルを使う"""
import numpy as np
src=open("pulse_snr.py",encoding="utf-8").read().split('if __name__=="__main__":')[0]
exec(src)
import matplotlib.pyplot as plt
from matplotlib import font_manager
_av={ft.name for ft in font_manager.fontManager.ttflist}
for _fnt in ["Noto Sans JP","Noto Sans CJK JP"]:
    if _fnt in _av: plt.rcParams["font.family"]=_fnt; break
plt.rcParams.update({"axes.unicode_minus":False,"font.size":16,"axes.labelsize":17,"xtick.labelsize":15,"ytick.labelsize":15,"legend.fontsize":14})
Ms=np.logspace(1,np.log10(500),40); res={}
for cd in [80e-12,5e-12]:
    Cd=cd; res[cd]=np.array([snr(M)["snr"] for M in Ms])
    print(cd, {M: round(float(snr(M)["snr"]),4) for M in [50,156,300]})
Cd=80e-12
fig,ax=plt.subplots(figsize=(7.1,4.3),dpi=150)
ax.loglog(Ms,res[80e-12],color="#2F6DB5",lw=4,label="C_d = 80 pF")
ax.loglog(Ms,res[5e-12],color="#D9661F",lw=4,ls="--",label="C_d = 5 pF（仮想）")
ax.axhline(1,color="#8C8C99",lw=1.5,ls=":"); ax.text(12,0.6,"S/N = 1（検出の目安）",fontsize=14,color="#8C8C99")
ax.set_xlim(10,500); ax.set_ylim(5e-4,2); ax.grid(True,which="both",alpha=.3)
ax.set_xlabel("APD 増倍率 M"); ax.set_ylabel("光子 1 個の S/N"); ax.legend(loc="lower right")
fig.tight_layout(); fig.savefig("images/fig15_pulse_slide.png"); plt.close()

# ===== 図16: 光子 1 個の TIA 出力波形（M = 50、発表用） =====
fig,ax=plt.subplots(figsize=(5.6,3.7),dpi=150)
for cd,c,ls in [(80e-12,"#2F6DB5","-"),(5e-12,"#D9661F","--")]:
    Cd=cd; h=pulse(Cf0); n=int(1.5e-6*FS)
    v=50*q*Rf*h[:n]*1e6
    ax.plot(t[:n]*1e6,v,color=c,lw=3.5,ls=ls,label=f"C_d = {cd*1e12:g} pF")
    print(f"Cd={cd*1e12:g}pF  peak={v.max():.2f} uV at {t[h.argmax()]*1e9:.0f} ns, h_pk={h.max():.3e} 1/s")
Cd=80e-12
ax.set_xlim(0,1.5); ax.set_ylim(0,4.2); ax.set_xlabel("時間 [µs]"); ax.set_ylabel("TIA 出力 [µV]")
ax.grid(True,alpha=.3); ax.legend(loc="upper right")
fig.tight_layout(); fig.savefig("images/fig16_pulse_waveform_slide.png"); plt.close()
