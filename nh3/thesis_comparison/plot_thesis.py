import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, glob
T='/home/user/dd/nh3/thesis_comparison/'; E='/home/user/dd/nh3/elmir_conditions/'
fig,axs=plt.subplots(3,2,figsize=(12,11.5))
rows=[('3a1',1),('1e',2),('2a1',1)]
for r,(o,deg) in enumerate(rows):
    base=np.loadtxt(glob.glob(E+f'NH3_{o}_Es500eV_Ee74eV_thetas-6deg_Ei*eV.dat')[0]); base[:,1]*=deg
    sr=np.loadtxt(glob.glob(E+f'NH3_{o}_Es500eV_Ee74eV_thetas-6deg_Ei*_SR.dat')[0]); sr[:,1]*=deg
    th={k:np.loadtxt(T+f'thesis_{o}_{k}.dat') for k in ['BBK','1CW','1DW','EXP']}
    bmax=th['BBK'][th['BBK'][:,0]<150,1].max()
    for ax,mode in zip(axs[r],['abs','shape']):
        sc=lambda a: bmax/a[a[:,0]<150,1].max() if mode=='shape' else 1
        ax.plot(th['BBK'][:,0],th['BBK'][:,1],'-.',color='#d62728',lw=1.4,label='thesis BBK')
        ax.plot(th['1CW'][:,0],th['1CW'][:,1],'-',color='#1f77b4',lw=1.2,label='thesis 1CW (scaled in thesis)')
        ax.plot(th['1DW'][:,0],th['1DW'][:,1],':',color='#2ca02c',lw=1.6,label='thesis 1DW (scaled in thesis)')
        ax.plot(th['EXP'][:,0],th['EXP'][:,1],'s',color='k',ms=3.5,label='experiment (normalized to BBK in thesis)')
        ax.plot(base[:,0],base[:,1]*sc(base),'-',color='#8c5bd6',lw=2.2,label='our BBK3CW-Z')
        if not (o=='2a1' and mode=='abs'):
            ax.plot(sr[:,0],sr[:,1]*sc(sr),'--',color='#e08a00',lw=1.8,label='our BBK3CW-Z + short-range')
        ax.set_xlim(0,360); ax.set_xticks(range(0,361,60)); ax.grid(True,color='#e5e5e5',lw=0.8)
        for s in ('top','right'): ax.spines[s].set_visible(False)
        ax.set_title(f'{o}: absolute' + (' (our 1e ×2: both components)' if o=='1e' else '') + (' (short-range curve off scale, max 0.12)' if o=='2a1' else '') if mode=='abs' else f'{o}: shapes, every curve scaled to the thesis BBK binary maximum',loc='left',fontsize=9)
        top=max(th['BBK'][:,1].max(),th['EXP'][:,1].max(),base[:,1].max()) if mode=='abs' else bmax
        if o!='2a1' and mode=='abs': top=max(top,sr[:,1].max())
        ax.set_ylim(0,top*(1.15 if mode=='abs' else 1.35))
axs[2,0].set_xlabel('θ$_e$ (deg)'); axs[2,1].set_xlabel('θ$_e$ (deg)')
for a in axs[:,0]: a.set_ylabel('TDCS (a.u.)')
h,l=axs[0,0].get_legend_handles_labels(); fig.legend(h,l,loc='upper center',ncol=3,frameon=False,fontsize=9,bbox_to_anchor=(0.5,0.965))
fig.suptitle('NH$_3$, E$_a$=500 eV, E$_b$=74 eV, θ$_a$=−6°: our code vs thesis (BBK, 1CW, 1DW) and experiment',y=0.995,fontsize=11)
fig.tight_layout(rect=(0,0,1,0.92)); fig.savefig(T+'compare_thesis_NH3_Ee74eV.png',dpi=140)
