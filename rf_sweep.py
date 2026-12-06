"""付録：信号ゲイン（R_f）と光子 1 個の S/N。C_d = 5 pF、信号ゲインの −3 dB 帯域を 1 MHz に揃える（M = 50、後段なし）
   A: GBW = 145 MHz（AD8065）固定、C_f を帯域 1 MHz に合わせる
   B: C_f を位相余裕 60° に合わせ、帯域 1 MHz になる最小の GBW を探す"""
import numpy as np, json
src=open("pulse_snr.py",encoding="utf-8").read().split('if __name__=="__main__":')[0]
exec(src)
Cd=5e-12; M=50; BW0=1e6
RFS=np.array([10,20,30,50,70,100,150,200,300,500])*1e3
def bis(fun,lo,hi,inc,n=40):
    for _ in range(n):
        mid=np.sqrt(lo*hi)
        if (fun(mid)<BW0)==inc: lo=mid
        else: hi=mid
    return np.sqrt(lo*hi)
def cf_for_pm(G,target=60.0):
    lo,hi=0.01e-12,200e-12
    for _ in range(40):
        mid=np.sqrt(lo*hi)
        if tia_char(mid,G)["pm"]<target: lo=mid
        else: hi=mid
    return hi
def row(Cf,G):
    c=tia_char(Cf,G); r=snr(M,Cf=Cf,GBW=G); a=r["A_post"]
    return dict(Rf=Rf,Cf=Cf,GBW=G,bw=c["bw"],pm=c["pm"],peak=c["peak"],snr=r["snr"],vpk=r["Vpk"]/a,vn=r["vn"]/a,
                comps={k:v/a for k,v in r["comps"].items()})
RA=[];RB=[]
for Rf in RFS:
    cf=bis(lambda c: tia_char(c,145e6)["bw"],0.02e-12,100e-12,inc=False)   # bw は C_f に対して減少
    RA.append(row(cf,145e6))
    g=bis(lambda G: tia_char(cf_for_pm(G),G)["bw"],0.1e6,5e9,inc=True)
    RB.append(row(cf_for_pm(g),g))
    for lab,r in (("A",RA[-1]),("B",RB[-1])):
        print(f"{lab} Rf={Rf/1e3:4.0f}k Cf={r['Cf']*1e12:6.3f}pF GBW={r['GBW']/1e6:7.2f}MHz BW={r['bw']/1e6:.3f} PM={r['pm']:5.1f} pk={r['peak']:.2f}dB "
              f"Vpk={r['vpk']*1e6:6.2f}uV vn={r['vn']*1e6:7.1f}uV SN={r['snr']*1e3:6.2f}e-3 "+" ".join(f"{k[:2]}{v*1e6:.0f}" for k,v in r['comps'].items()))
json.dump(dict(A=RA,B=RB),open("rf_sweep.json","w"),indent=1)
