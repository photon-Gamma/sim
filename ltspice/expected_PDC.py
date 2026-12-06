# Expected .meas values for APD_TIA_testbench_PDC.cir (LTspice model: no 1/f, no HV ripple)
import numpy as np
q=1.602176634e-19; kB=1.380649e-23; T=300.15
Rf=100e3; Cf=2e-12; Cd=80e-12; Cs=0.5e-12; Cin=6.6e-12; Rb=10e3; Cbyp=10e-9; en=7e-9; inn=0.6e-15
A0=10**(113/20); GBW=145e6; M=50; X=0.2
kion=(M**X-(2-1/M))/(M-(2-1/M)); F=kion*M+(1-kion)*(2-1/M)
f=np.logspace(0,9,200001); s=2j*np.pi*f
Zf=Rf/(1+s*Rf*Cf); Zcd=1/(s*Cd); Zk=1/(1/Rb+s*Cbyp); ZG=1/(1/(Zcd+Zk)+s*(Cin+Cs)); Hk=Zcd/(Zcd+Zk)
NG=1+Zf/ZG; A=A0/(1+1j*f*A0/GBW); L=1/(1+NG/A); ZT=Zf*L
rest=2*q*2.5e-9*abs(ZT*Hk)**2+(4*kB*T/Rf+inn**2)*abs(ZT)**2+en**2*abs(NG*L)**2+4*kB*T/Rb*abs(Zk/(Zk+Zcd))**2*abs(ZT)**2
j=np.argmin(abs(f-1e4))
def meas(Pn):
    d=2*q*(0.24*Pn+50e-12)*M**2*F*abs(ZT*Hk)**2+rest
    return np.sqrt(np.trapezoid(d,f))*1e6, np.sqrt(d[j])*1e9
print("P [nW] | noise light used | vn_total [uV] | onoise_10k [nV/rtHz] | S/N(TIA out) [dB]")
for P in [1e-9,10e-9,100e-9,1e-6]:
    sig=0.24*P*M*Rf
    for lab,Pn in [("P (correct)",P),("10 nW (PDC fixed)",10e-9),("0 (DC of V(OPT)=0)",0.0)]:
        vt,on=meas(Pn); print(f"{P*1e9:6g} | {lab:20s} | {vt:8.1f} | {on:7.2f} | {20*np.log10(sig/(vt*1e-6)):6.2f}")
