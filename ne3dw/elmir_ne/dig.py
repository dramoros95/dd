from PIL import Image; import numpy as np; from scipy import ndimage as nd
cfg={'fig5':dict(x0=53,x1=333,y0=236,y1=9,ymax=0.6,legend=(250,333,9,110)),
     'fig6':dict(x0=61,x1=348,y0=248,y1=15,ymax=4.0,legend=(240,348,15,110))}
for f,c in cfg.items():
    a=np.array(Image.open(f+'.png').convert('RGB')).astype(int)
    dark=(a.sum(2)<200)&(np.abs(a[:,:,0]-a[:,:,2])<40)
    m=np.zeros_like(dark); m[c['y1']+2:c['y0']-1, c['x0']+2:c['x1']-1]=True
    lx0,lx1,ly0,ly1=c['legend']; m[ly0:ly1,lx0:lx1]=False
    sq=nd.binary_opening(dark&m,np.ones((4,4)))
    lab,n=nd.label(sq); pts=[]
    for cy,cx in nd.center_of_mass(sq,lab,range(1,n+1)):
        th=(cx-c['x0'])/(c['x1']-c['x0'])*360; y=(c['y0']-cy)/(c['y0']-c['y1'])*c['ymax']
        pts.append((th,y))
    pts.sort(); np.savetxt(f+'_exp.dat',pts,fmt='%.2f %.4f'); print(f,n); [print('%.1f %.3f'%p) for p in pts]
