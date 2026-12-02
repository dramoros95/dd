import numpy as np, matplotlib, os; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R='../runs/'
cases=[('true3dw_500_ee74_ts6.dat','fig5_exp.dat','Ne 2p: Es=500 eV, Ee=74 eV, θs=6°'),
       ('true3dw_150_ee10_ts15.dat','fig6_exp.dat','Ne 2p: E0=150 eV, Ee=10 eV, θs=15°'),
       ('true3dw_150_ee10_ts5.dat','fig6_exp.dat','Ne 2p: E0=150 eV, Ee=10 eV, θs=5° (Fig. 6 data)')]
fig,ax=plt.subplots(1,3,figsize=(18,4.8))
for a,(f,e,t) in zip(ax,cases):
    if not os.path.exists(R+f): continue
    d=np.loadtxt(R+f); x=np.loadtxt(e)
    a.plot(x[:,0],x[:,1],'ks',ms=5,label='Experiment (digitized)')
    a.plot(d[:,0],d[:,1],'r-',lw=2,label='3DW (exact PCI)')
    a.plot(d[:,0],d[:,4],'m-.',label='PW projectile + DW ejected, exact PCI')
    a.plot(d[:,0],d[:,2],'b--',label='DWBA (no PCI)')
    a.plot(d[:,0],d[:,3],'g:',label='DWBA × Gamow')
    a.set_title(t); a.set_xlim(0,360); a.set_xticks(range(0,361,60)); a.set_xlabel('ejection angle (deg)'); a.set_ylabel('TDCS (a.u.)'); a.grid(alpha=.3)
ax[0].legend(fontsize=7)
plt.tight_layout(); plt.savefig('ne_true3dw_vs_exp.png',dpi=130)
