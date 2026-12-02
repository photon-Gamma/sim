# APD_TIA.asc / APD_TIA_testbench.cir と同条件の期待値（S8664-55, Musienko 式で M を計算）
# APD のカソードは R_b ∥ C_bypass で AC 接地される（C_d を通した分流も含めて計算）
import numpy as np
q=1.602176634e-19; kB=1.380649e-23; T=300.15
R0=0.24; P=10e-9; X=0.2; MSPEC=50; Ids=2.5e-9; Idg=50e-12; Cd=80e-12
VB25=433.26; AM=3.07e-4; BM=1.69e-2; DVBDT=0.78
Rf=100e3; Cf=2e-12; Cstray=0.5e-12; Cin=6.6e-12
A0=10**(113/20); GBW=145e6; en=7e-9; inn=0.6e-15; Rb=10e3; Cbyp=10e-9
kion=(MSPEC**X-(2-1/MSPEC))/(MSPEC-(2-1/MSPEC))
f=np.logspace(0,9,40001); s=2j*np.pi*f
Zcd=1/(s*Cd); Zk=1/(1/Rb+s*Cbyp); ZG=1/(1/(Zcd+Zk)+s*(Cin+Cstray)); Hk=Zcd/(Zcd+Zk)
Zf=Rf/(1+s*Rf*Cf); NG=1+Zf/ZG; A=A0/(1+1j*f*A0/GBW); L=1/(1+NG/A)
ZTn=Zf*L; ZT=ZTn*Hk
I=lambda d: np.sqrt(np.trapezoid(d,f))
i10=np.argmin(abs(f-1e4))
print(f"k={kion:.5f}  f-3dB={f[np.argmax(abs(ZT)<abs(ZT[0])/np.sqrt(2))]/1e6:.3f} MHz")
for VR,TA in [(389.33,25),(360,25),(405,25),(415.33,25),(425,25),(389.33,0),(389.33,40)]:
    M=BM/(AM*(np.exp(BM*(VB25+DVBDT*(TA-25)-VR))-1)); F=kion*M+(1-kion)*(2-1/M)
    c={"APD mult":2*q*(R0*P+Idg)*M**2*F*abs(ZT)**2,"APD surf":2*q*Ids*abs(ZT)**2,"Rf":4*kB*T/Rf*abs(ZTn)**2,
       "in":inn**2*abs(ZTn)**2,"en":en**2*abs(NG*L)**2,
       "Rb":4*kB*T/Rb*abs(1/(1/Rb+s*Cbyp+1/Zcd))**2/abs(Zcd)**2*abs(ZTn)**2}
    tot=sum(c.values())
    vout=-(R0*P*M+Ids+Idg*M)*Rf
    print(f"VR={VR} TA={TA}: M={M:.2f} F={F:.3f} Vout={vout*1e3:.3f} mV  onoise@10k={np.sqrt(tot[i10])*1e9:.1f} nV/rtHz  "
          f"NEP@10k={np.sqrt(tot[i10])/abs(ZT[i10])/(R0*M)*1e15:.2f} fW/rtHz  vn_total={I(tot)*1e6:.1f} uV  S/N={20*np.log10(R0*P*M*Rf/I(tot)):.2f} dB")
    if VR==389.33 and TA==25:
        for n,d in c.items(): print(f"     {n}: {I(d)*1e6:.2f} uV")
