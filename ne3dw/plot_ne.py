import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
cases=[('ne150_ee10','Ei=150 eV, Ee=10 eV, θs=5°'),('ne500_ee37','Es=500 eV, Ee=37 eV, θs=6°'),('ne500_ee74','Es=500 eV, Ee=74 eV, θs=6°')]
lab={0:'no PCI',1:'Gamow',2:'Ward–Macek'}
fig,ax=plt.subplots(1,3,figsize=(16,4.6))
for a,(c,t) in zip(ax,cases):
    for p,col in [(0,'C0'),(1,'C1'),(2,'C2')]:
        d=np.loadtxt(f'runs/{c}_pci{p}.dat')
        a.plot(d[:,0],d[:,1],'-',color=col,label=f'DWBA, {lab[p]}')
        a.plot(d[:,0],d[:,2],'--',color=col,label=f'PW projectile (DW ejected), {lab[p]}')
    a.set_title('Ne 2p : '+t); a.set_xlabel('ejection angle (deg)'); a.set_ylabel('TDCS (a.u.)')
    a.set_xlim(0,360); a.set_xticks(range(0,361,60)); a.grid(alpha=.3)
ax[0].legend(fontsize=7)
plt.tight_layout(); plt.savefig('ne2p_3dw_results.png',dpi=130)
