import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, sys, glob
# usage: plot.py out.png title file1:label1 file2:label2 ...
out,title=sys.argv[1],sys.argv[2]
fig,ax=plt.subplots(1,2,figsize=(12,4.5))
base=None
for spec in sys.argv[3:]:
    f,l=spec.split(':',1); d=np.loadtxt(f)
    if base is None:
        base=d; ax[0].plot(d[:,0],d[:,1],'k-',lw=2,label='M3CWZ (1st order)')
        ax[1].plot(d[:,0],d[:,2],'k-',lw=2,label='PW 1st Born')
    ax[0].plot(d[:,0],d[:,4],'--',label='M3CWZ + B2 '+l)
    ax[1].plot(d[:,0],d[:,3],'--',label='PW 1st+2nd Born '+l)
for a in ax:
    a.set_xlabel('ejection angle (deg)'); a.set_ylabel('TDCS (a.u.)'); a.set_xlim(0,360); a.set_xticks(range(0,361,60)); a.legend(fontsize=8); a.grid(alpha=.3)
ax[0].set_title(title+' : M3CWZ'); ax[1].set_title(title+' : plane-wave Born')
plt.tight_layout(); plt.savefig(out,dpi=130)
