import numpy as np
from PIL import Image
from scipy import ndimage
OUT='/home/user/dd/nh3/thesis_comparison/'
panels=[('3a1','6.png',(165,441),(23,246),(246.5,34.6/0.1)),
        ('1e','6.png',(165,441),(274,498),(498.5,32.4/0.1)),
        ('2a1','7.png',(172.5,460),(24,259),(258.0,27.8/0.001))]
for orb,f,(xa,xb),(yt,yb),(y0,s) in panels:
    a=np.asarray(Image.open('../images/'+f).convert('RGB')).astype(int)
    a=a.copy(); a[yt:yt+62,int(xb)-62:int(xb)]=255   # legend box
    a[yt:yt+30,int(xa):int(xa)+40]=255                # '+K' label
    lx=(255,310) if f=='6.png' else (300,360)          # '(orbital)' and '-K' labels
    a[yt:yt+40,lx[0]:lx[1]]=255
    a[yt:yt+30,lx[1]:lx[1]+45]=255
    R,G,B=a[...,0],a[...,1],a[...,2]
    X=lambda x:(x-xa)/(xb-xa)*360; Y=lambda y:(y0-y)/s
    masks={'BBK':(R>180)&(G<120)&(B<120),'1CW':(B>170)&(R<110)&(G<150),'1DW':(G>140)&(R<130)&(B<130)}
    for k,m in masks.items():
        pts=[]
        for x in range(int(xa)+2,int(xb)-1):
            ys=np.where(m[yt:yb,x])[0]
            if len(ys): pts.append((X(x),Y(yt+np.median(ys))))
        pts=np.array(pts)
        med=ndimage.median_filter(pts[:,1],size=7)              # remove isolated spikes
        pts=pts[np.abs(pts[:,1]-med)<0.15*pts[:,1].max()]
        np.savetxt(OUT+f'thesis_{orb}_{k}.dat',pts,fmt='%.3f %.6g',header='theta_e(deg) TDCS(a.u., as plotted)')
        print(orb,k,len(pts),'max %.4g at %.0f'%(pts[:,1].max(),pts[pts[:,1].argmax(),0]))
    dark=(a.sum(2)<200); dark[:, :int(xa)+3]=False; dark[:, int(xb)-2:]=False
    dark[:yt+2]=False; dark[yb-1:]=False
    sq=ndimage.binary_opening(dark,structure=np.ones((4,4)))   # keeps filled squares only
    lab,n=ndimage.label(sq); pts=[]
    for i in range(1,n+1):
        yy,xx=np.where(lab==i); w=xx.max()-xx.min()+1
        k=max(1,int(round(w/6.0)))
        for j in range(k):
            sel=(xx>=xx.min()+j*w/k)&(xx<xx.min()+(j+1)*w/k)
            if sel.sum()>=10: pts.append((X(xx[sel].mean()),Y(yy[sel].mean())))
    pts=np.array(sorted(pts)); np.savetxt(OUT+f'thesis_{orb}_EXP.dat',pts,fmt='%.3f %.6g',header='theta_e(deg) TDCS(a.u., as plotted)')
    print(orb,'EXP',len(pts),'max %.4g at %.0f'%(pts[:,1].max(),pts[pts[:,1].argmax(),0]))
