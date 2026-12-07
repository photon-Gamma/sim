"""付録用 fig24：雑音の周波数依存性と帯域による S/N の最大（C_d = 5 pF、M = 50、C_f は位相余裕 60°）"""
import numpy as np, json
src=open("pulse_snr.py",encoding="utf-8").read().split('if __name__=="__main__":')[0]
exec(src)
import matplotlib.pyplot as plt
from matplotlib import font_manager
_av={ft_.name for ft_ in font_manager.fontManager.ttflist}
for _fnt in ["Noto Sans JP","Noto Sans CJK JP"]:
    if _fnt in _av: plt.rcParams["font.family"]=_fnt; break
plt.rcParams.update({"axes.unicode_minus":False,"font.size":14,"axes.labelsize":15,"xtick.labelsize":13,"ytick.labelsize":13,"legend.fontsize":11.5})
Cd=5e-12; _M=50
_D=json.load(open("bw_gbw_tied_5pF.json"))
EN="⑦ オペアンプ e_n"
_rows=[]
for _d in _D:
    _r=snr(_M,Cf=_d["Cf"],GBW=_d["GBW"]); _a=_r["A_post"]; _c={k_:v_/_a for k_,v_ in _r["comps"].items()}
    _rows.append(dict(gbw=_d["GBW"],B=_d["bw"],cf=_d["Cf"],vpk=_r["Vpk"]/_a,ven=_c[EN],vi=np.sqrt(sum(v_**2 for k_,v_ in _c.items() if k_!=EN)),sn=_r["snr"]))
B=np.array([r_["B"] for r_ in _rows])/1e6; VP=np.array([r_["vpk"] for r_ in _rows])*1e6
VE=np.array([r_["ven"] for r_ in _rows])*1e6; VI=np.array([r_["vi"] for r_ in _rows])*1e6; SN=np.array([r_["sn"] for r_ in _rows])*1e3
io=SN.argmax()
json.dump(dict(B=B.tolist(),Vpk=VP.tolist(),ven=VE.tolist(),vi=VI.tolist(),sn=SN.tolist()),open("noise_bw.json","w"),indent=1)
PUR="#7B3FA0"; OLV="#8A8A1F"; RED="#B22222"; BLUE="#2F6DB5"
fig,ax=plt.subplots(1,3,figsize=(13.6,4.5),dpi=150,gridspec_kw={"width_ratios":[1.15,1,1]})
# (a) 雑音スペクトル
a=ax[0]
for gbw_,ls_,lab_ in [(1e6,"-","GBW 1 MHz（帯域 0.36 MHz）"),(100e6,"--","GBW 100 MHz（帯域 4.0 MHz）")]:
    d_=[x_ for x_ in _D if abs(x_["GBW"]-gbw_)<1][0]
    ps_=noise_psd(_M,d_["Cf"],gbw_)
    pe_=np.sqrt(ps_[EN]); pi_=np.sqrt(sum(v_ for k_,v_ in ps_.items() if k_!=EN))
    a.loglog(fn,pe_*1e9,ls_,color=PUR,lw=2.4); a.loglog(fn,pi_*1e9,ls_,color=OLV,lw=2.4)
a.plot([],[],"-",color=PUR,lw=2.4,label="e_n·C 雑音"); a.plot([],[],"-",color=OLV,lw=2.4,label="電流性の雑音（R_f・暗電流 ほか）")
a.plot([],[],"-",color="gray",lw=2,label="GBW 1 MHz（帯域 0.36 MHz）"); a.plot([],[],"--",color="gray",lw=2,label="GBW 100 MHz（帯域 4.0 MHz）")
a.set_xlim(1e3,1e9); a.set_ylim(1,3000); a.set_xlabel("周波数 [Hz]"); a.set_ylabel("出力雑音密度 [nV/√Hz]")
a.set_title("(a) 出力雑音のスペクトル",fontsize=14); a.legend(loc="upper left",fontsize=10.5); a.grid(True,which="both",alpha=.3)
# (b) 帯域依存
a=ax[1]
a.loglog(B,VE,"-o",color=PUR,lw=2.6,ms=4,label="e_n·C 雑音  ∝ 約 B^1.5")
a.loglog(B,VI,"-o",color=OLV,lw=2.6,ms=4,label="電流性の雑音  ∝ B^0.5")
a.loglog(B,VP*10,"--",color=RED,lw=2.6,label="信号 V_pk × 10  ∝ B")
a.axvline(B[io],color=BLUE,ls=":",lw=1.8); a.text(B[io]*1.08,2.2,f"S/N 最大\n{B[io]:.2f} MHz",color=BLUE,fontsize=12)
a.set_xlabel("信号ゲインの帯域 B [MHz]"); a.set_ylabel("TIA 出力 [µV]"); a.set_ylim(1,1e4)
a.set_title("(b) 帯域と信号・雑音",fontsize=14); a.legend(loc="upper left",fontsize=11); a.grid(True,which="both",alpha=.3)
# (c) S/N
a=ax[2]
a.semilogx(B,SN,"-o",color=BLUE,lw=3,ms=5,label="計算値")
k1=SN[0]/np.sqrt(B[0]); k2=SN[-1]*np.sqrt(B[-1])
bb=np.logspace(np.log10(0.2),np.log10(25),100)
a.semilogx(bb,k1*np.sqrt(bb),":",color="gray",lw=2,label="∝ √B（電流性が主）")
a.semilogx(bb,k2/np.sqrt(bb),"-.",color="gray",lw=2,label="∝ 1/√B（e_n·C が主）")
a.axvline(B[io],color=BLUE,ls=":",lw=1.8)
a.set_ylim(0,40); a.set_xlabel("信号ゲインの帯域 B [MHz]"); a.set_ylabel(r"S/N（$\times 10^{-3}$）")
a.set_title("(c) 光子 1 個の S/N",fontsize=14); a.legend(loc="upper right",fontsize=11); a.grid(True,which="both",alpha=.3)
fig.tight_layout(); fig.savefig("images/fig24_noise_bw.png"); plt.close()
print(B[io],SN[io])
