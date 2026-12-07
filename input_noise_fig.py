"""付録用 fig25：入力換算の雑音電流密度（電流性 vs 電圧性 e_n·C）。M = 50"""
import numpy as np
src=open("pulse_snr.py",encoding="utf-8").read().split('if __name__=="__main__":')[0]
exec(src)
import matplotlib.pyplot as plt
from matplotlib import font_manager
_av={ft_.name for ft_ in font_manager.fontManager.ttflist}
for _fnt in ["Noto Sans JP","Noto Sans CJK JP"]:
    if _fnt in _av: plt.rcParams["font.family"]=_fnt; break
plt.rcParams.update({"axes.unicode_minus":False,"font.size":14,"axes.labelsize":15,"xtick.labelsize":13,"ytick.labelsize":13,"legend.fontsize":12})
_M=50
_irf=np.sqrt(4*kB*T/Rf); _ib=np.sqrt(2*q*Idg*_M**2*F(_M)); _is=np.sqrt(2*q*Ids)
_it=np.sqrt(_irf**2+_ib**2+_is**2+inn**2)
_f=np.logspace(3,8,400)
fig,a=plt.subplots(figsize=(7.2,4.7),dpi=150)
a.loglog(_f,np.full_like(_f,_it*1e12),color="#8A8A1F",lw=3,label=f"電流性の雑音の合計 {_it*1e12:.2f} pA/√Hz")
a.loglog(_f,np.full_like(_f,_irf*1e12),":",color="#1f77b4",lw=1.8,label="　うち R_f 熱雑音 0.41")
a.loglog(_f,np.full_like(_f,_ib*1e12),":",color="#bcbd22",lw=1.8,label="　うち 暗電流（増倍）0.30")
for _ct,_c,_lab in [(87.1e-12,"#B22222","e_n·C 雑音（C_d 80 pF、C_T 87 pF）"),(12.1e-12,"#2F6DB5","e_n·C 雑音（C_d 5 pF、C_T 12 pF）")]:
    _ie=en*np.sqrt((1/Rf)**2+(2*np.pi*_f*_ct)**2)
    a.loglog(_f,_ie*1e12,color=_c,lw=3,label=_lab)
    _fc=_it/(2*np.pi*en*_ct); a.plot(_fc,_it*1e12,"o",color=_c,ms=9)
    a.annotate(f"f_corner\n{_fc/1e6:.2f} MHz",(_fc,_it*1e12),xytext=(-20,22) if _ct>20e-12 else (8,-46),textcoords="offset points",color=_c,fontsize=12.5,ha="right" if _ct>20e-12 else "left")
a.set_xlim(1e3,1e8); a.set_ylim(0.02,50); a.set_xlabel("周波数 [Hz]"); a.set_ylabel("入力換算 雑音電流密度 [pA/√Hz]")
a.legend(loc="upper left",fontsize=11); a.grid(True,which="both",alpha=.3)
a.text(1.2e3,0.03,"e_n = 7 nV/√Hz、M = 50（i_n 0.0006 pA/√Hz は無視できる）",fontsize=11,color="#555555")
fig.tight_layout(); fig.savefig("images/fig25_input_noise.png"); plt.close()
