"""Normal flux and the computed horizontal directions for Section 45."""
from draw_one import axgrid,plain,frame,title,line,ar,dot,save,teal,ink,rust,slate,gold,wash
from matplotlib.patches import Circle,Ellipse
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
from scipy.optimize import brentq
from rim import cx,cy,fields,solve
from math import pi
def diagram():
    f,ax=axgrid(2,2.68)
    for a,s in zip(ax,['Flux across the rim','One mark per crossing']):
        plain(a);title(a,s)
        a.set(xlim=(-1.53,1.53),ylim=(-1.24,1.24))
        a.add_patch(Circle((0,0),1,fc=wash,ec=slate,lw=1))
    a,b=ax
    for t in np.arange(0,2*pi,pi/10):
        p=np.array([np.cos(t),np.sin(t)])
        v=p[0]+p[1]*(.32*p[0]+.28)
        if abs(v)>.035:ar(a,p,p*(1+.34*v),teal if v>0 else rust,1.25,8)
    ar(a,[-.52,-.146],[.52,.146],ink);a.text(-.08,.18,r'$\Pi$',fontsize=11,color=ink)
    b.axhline(0,xmin=.176,xmax=.824,c=slate,ls=':',lw=.7)
    yy=np.linspace(-1,1,500)
    xx=-.28*yy/(1+.32*yy)
    ok=np.hypot(xx,yy)<1
    b.plot(xx[ok],yy[ok],lw=1.1,ls='--',c=gold)
    for h in [-.61,0,.60]:
        def y(x):return .16*x**2+.28*x+h
        q=brentq(lambda x:x+y(x)*(.32*x+.28),-.59,.59)
        x=np.linspace(-1,1,720);x=x[x*x+y(x)**2<=1]
        b.plot(x,y(x),c=teal,lw=1.27)
        ar(b,[.29,y(.29)],[.43,y(.43)],teal,1.14,9)
        if h:
            line(b,[(0,0),(q,y(q))],ink,.92)
            u=np.array([1.,.32*q+.28]);u*=.089/np.linalg.norm(u)
            v=np.sign(h)*np.array([u[1],-u[0]])
            line(b,np.array([q,y(q)])+[u,u+v,v],ink,.78)
            b.text(q-.29,y(q)+.075,r'$\ell>0$' if h>0 else r'$\ell<0$',ha='center',va='bottom',fontsize=9.3,c=ink)
        dot(b,[q,y(q)],gold,5.3)
    save(f,'rimone')
def design():
    delta=.05;z=solve(11,delta)
    f,(a,b,c)=axgrid(3,2.71,w=7.6)
    f.subplots_adjust(left=.005,right=.983,top=.826,bottom=.19,wspace=.18)
    for ax,s in zip([a,b,c],['Added rim flux','The computed field','Two diameters']):title(ax,s)
    plain(a);plain(b)
    a.set(xlim=(-1.46,1.46),ylim=(-1.4,1.4))
    a.add_patch(Circle((0,0),1,fc=wash,ec=slate,lw=.86))
    for t in np.arange(0,2*pi,pi/12):
        p=np.array([np.cos(t),np.sin(t)])
        v=np.cos(3*t)
        if abs(v)>.05:ar(a,p,p*(1+.34*v),teal if v>0 else rust,1.15,8)
    a.text(0,.14,r'$\delta\cos 3\phi$',ha='center',va='center',color=ink)
    a.text(.02,1.08,r'$\pi/2$',c=ink,ha='center',va='bottom',fontsize=9)
    a.text(.32,-.29,r'$\phi=0$',c=ink,fontsize=8.6)
    a.plot([0,1],[0,0],c=slate,lw=.8,ls=':')
    b.set(xlim=(-1.05,1.05),ylim=(-1.055,1.055))
    # Preserve the physical aspect ratio. Angles use the complete unit lift.
    r=np.linspace(-1.,1.,191);x,y=np.meshgrid(r,r)
    ang=np.degrees(np.arccos(fields(z,x.ravel(),y.ravel())[2])).reshape(x.shape)
    cmap=LinearSegmentedColormap.from_list('saddle',['#76b9c3','#f7f6ed','#e5a074'])
    ell=Ellipse((0,0),2*cx/cy,2,fill=False,edgecolor=slate,lw=.8)
    b.add_patch(ell)
    im=b.imshow(ang,extent=(-cx/cy*191/190,cx/cy*191/190,-191/190,191/190),origin='lower',cmap=cmap,vmin=27,vmax=35.18)
    im.set_clip_path(ell)
    for j in range(-5,6):
        for i in range(-3,4):
            X,Y=i*.273,j*.161
            if X*X+Y*Y>.82:continue
            u,v=fields(z,np.asarray(X),np.asarray(Y))[:2]
            p=np.array([X*cx/cy,Y])
            h=.139*np.array([u,v])
            ar(b,p-h,p+h,ink,.83,5.4)
    cb=f.colorbar(im,cax=f.add_axes([.396,.097,.185,.039]),orientation='horizontal',ticks=[27,31,35])
    cb.ax.tick_params(labelsize=8.3,color=ink,labelcolor=ink,length=2,pad=1)
    cb.outline.set_linewidth(.35)
    cb.ax.text(-.16,.5,r'$\theta\ ({}^\circ)$',ha='center',va='center',transform=cb.ax.transAxes,color=ink,fontsize=9.)
    for X,Y,col in [(r,0*r,rust),(0*r,r,teal)]:
        c.plot(r,np.degrees(np.arccos(fields(z,X,Y)[2])),c=col,lw=1.65)
    frame(c);c.set(xticks=[-1,0,1],yticks=[28,30,32,34],xlim=(-1,1),ylim=(27.,35.7))
    c.text(0,33.32,'horizontal',color=rust,fontsize=8.6,ha='center')
    c.text(0,28.85,'vertical',color=teal,fontsize=8.6,ha='center')
    c.text(-1.08,35.1,r'$\theta\ ({}^\circ)$',color=ink,fontsize=8.6,ha='right')
    c.set_xlabel('fraction of semiaxis',fontsize=8.6,color=ink,labelpad=2)
    save(f,'rimdesign')
if __name__=='__main__':
    diagram()
    design()
