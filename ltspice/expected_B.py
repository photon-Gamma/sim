# Expected .meas values for APD_TIA_testbench_B.cir (S8664-55, M=50, 10 nW, Cf=2p)
import numpy as np
q=1.602176634e-19; kB=1.380649e-23; T=300.15
Rf=100e3; Cf=2e-12; Cd=80e-12; Cs=0.5e-12; Cin=6.6e-12; Rb=10e3; Cbyp=10e-9; en=7e-9; inn=0.6e-15
A0=10**(113/20); GBW=145e6; M=50; X=0.2
kion=(M**X-(2-1/M))/(M-(2-1/M)); F=kion*M+(1-kion)*(2-1/M)
f=np.logspace(0,9,200001); s=2j*np.pi*f
Zf=Rf/(1+s*Rf*Cf); Zcd=1/(s*Cd); Zk=1/(1/Rb+s*Cbyp); ZG=1/(1/(Zcd+Zk)+s*(Cin+Cs)); Hk=Zcd/(Zcd+Zk)
NG=1+Zf/ZG; A=A0/(1+1j*f*A0/GBW); L=1/(1+NG/A); ZT=Zf*L
mult=2*q*(0.24*10e-9+50e-12)*M**2*F*abs(ZT*Hk)**2
surf=2*q*2.5e-9*abs(ZT*Hk)**2
rest=(4*kB*T/Rf+inn**2)*abs(ZT)**2+en**2*abs(NG*L)**2+4*kB*T/Rb*abs(Zk/(Zk+Zcd))**2*abs(ZT)**2
j=np.argmin(abs(f-1e4)); sig=abs(ZT*Hk)[j]*0.24*M
for name,d in [("works (all noise)",mult+surf+rest),("Gn1 noise missing",surf+rest),("Gn1+Gn2 missing",rest)]:
    vt=np.sqrt(np.trapezoid(d,f)); on=np.sqrt(d[j])
    print(f"{name:20s} vn_total={vt*1e6:8.2f} uV  onoise_10k={on*1e9:7.2f} nV/rtHz  nep_10k={on/sig*1e15:7.2f} fW/rtHz")
