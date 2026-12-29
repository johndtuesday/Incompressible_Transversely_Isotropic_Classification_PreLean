"""Exact parametrizations for the rigid problem. No PDE discretization."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import numpy as np
import matplotlib.pyplot as plt
from numpy import cos,sin,pi,exp,log,sqrt
from matplotlib.patches import FancyArrowPatch,Polygon,Arc,Circle
from matplotlib.lines import Line2D
out=Path(__file__).resolve().parents[1]/'figures'
plt.rcParams.update({'font.family':'DejaVu Serif','mathtext.fontset':'cm','pdf.fonttype':42,'font.size':9.4})
teal,rust,ink,slate,gold,wash='#006f70','#ad3c1e','#22384f','#8ca1ac','#986311','#e8eef0'
def save(f,n):
    f.savefig(out/(n+'.pdf'),bbox_inches='tight',pad_inches=.055,metadata={'CreationDate':None,'ModDate':None})
    plt.close(f)
def bare(a):
    a.axis('off');a.set_aspect('equal')
def arrow(a,p,q,c=ink,lw=1.2,sc=9,style='-|>'):
    a.add_patch(FancyArrowPatch(p,q,arrowstyle=style,mutation_scale=sc,lw=lw,color=c,
                 shrinkA=0,shrinkB=0,zorder=8))
def title(a,s):a.set_title(s,color=ink,fontsize=10.45,fontweight='bold',pad=3)
def dot(a,p,c=ink):
    a.plot(*p,'o',ms=5.0,color=c,mec='white',mew=.55,zorder=10)
def pol(r,t):return np.array([r*cos(t),r*sin(t)])
def txt(a,p,s,c=ink,ha='center',size=10):
    a.text(*p,s,ha=ha,va='center',color=c,fontsize=size)
def sub(f=7.25,h=2.24,n=3):
    fig,ax=plt.subplots(1,n,figsize=(f,h))
    fig.subplots_adjust(left=.01,right=.99,top=.86,bottom=.02,wspace=.15)
    for a in ax:bare(a)
    return fig,ax
# Arrows at the polar mark are actual components times a common positive scale.
fig,ax=sub(h=2.28)
for i,a in enumerate(ax):
    title(a,['Bending','Both contributions','Spreading'][i])
    a.set(xlim=(-1.16,1.16),ylim=(-.98,.94))
    r0=1.27
    if i==0:
        for r in np.arange(5)*.30+.67:
            a.plot(*(pol(r,np.linspace(-1.32,1.32,121))-np.array([[r0],[0]])),lw=2.25 if abs(r-r0)<.01 else .9,c=gold if abs(r-r0)<.01 else teal)
        arrow(a,(0,0),(-.60,0),rust,1.9)
        txt(a,(-.41,.17),r'$b$',rust)
    elif i==1:
        t=np.linspace(-1.55,.8,271)
        for k in range(-5,6):
            a.plot(*(pol(r0*exp(t-.25*k),t)-np.array([[r0],[0]])),lw=2.25 if k==0 else .85,c=teal if k else gold)
        arrow(a,(0,0),(.30,.30),teal,1.9)
        arrow(a,(0,0),(-.30,.30),rust,1.9)
        arrow(a,(0,0),(0,.60),ink,1.55)
        a.plot([-.30,0,.30],[.30,.60,.30],':',c=ink,lw=.9)
        txt(a,(-.46,.41),r'$b$',rust);txt(a,(.57,.43),r'$\sigma N$',teal)
        txt(a,(.18,.71),r'$\nabla p$')
    else:
        for k in np.arange(-3,4):
            a.plot(*(pol(np.array([.22,2.32]),.147*k)-np.array([[r0],[0]])),lw=2.25 if k==0 else .85,c=teal if k else gold)
        for r in [.55,2.05]:
            a.plot(*(pol(r,np.linspace(-.441,.441,60))-np.array([[r0],[0]])),c=slate,lw=1.6)
        arrow(a,(0,0),(.60,0),teal,1.9)
        txt(a,(.35,.22),r'$\sigma N$',teal)
    dot(a,(0,0))
save(fig,'bundle')
# Two normal-entry solutions with different pressure data.
fig,ax=sub(h=2.40,n=2)
for i,a in enumerate(ax):
    title(a,[r'$p_0=0$',r'$p_0=\beta y$'][i])
    a.set(xlim=(-.89,.89),ylim=(-.56,.56))
    z=np.linspace(-.486,.486,381)
    angle=np.arcsin(2*z*i)/2
    delta=log(cos(angle))+sin(angle)**2
    assert abs(delta[len(z)//2])<1.e-10
    if i:
        for m in np.arange(-6,7)*.18:
            a.plot(m+sin(angle)**2,z,c=slate,lw=.72,ls='--')
    a.axhline(0,c=ink,lw=1)
    a.axhline(.458,c=slate,lw=.85)
    for k in range(-5,6):
        u=.15*k
        a.plot(u+delta,z,c=teal if k else gold,lw=.95 if k else 2.5)
        dot(a,(u,0))
    dot(a,(np.interp(.458,z,delta),.458),gold)
    arrow(a,(-.75,0),(-.75,.17),ink,1.15)
    txt(a,(-.84,.17),r'$z$');txt(a,(.848,-.075),r'$y$')
    arrow(a,(.758,0),(.865,0))
    txt(a,(-.84,.46),r'$H$')
    if i:
        d=np.interp(.458,z,delta)
        a.plot([0,0],[0,.46],':',lw=.86,c=ink)
        arrow(a,(0,.523),(d,.523),rust,1.1,7,'<->')
save(fig,'offsets')
# Planar traces of three line families. Equal-length unit steps along the rays.
fig,ax=sub(h=2.7)
for j,a in enumerate(ax):
    title(a,['Parallel fibers','Fan of radii','Varying slopes'][j])
    if j==0:f=lambda t:0*t
    elif j==1:f=lambda t:.73*t
    else:f=lambda t:t*t
    u=np.linspace(-.68,.68,13)
    z=np.linspace(-.47,.77,100)
    a.set(xlim=(-1.17,1.17),ylim=(-.69,1.15))
    a.axhline(0,color=slate,lw=.7)
    for i,q in enumerate(u):
        a.plot(q+z*f(q),z,color=teal if i!=6 else gold,lw=2.25 if i==6 else 1.)
        dot(a,(q,0))
    txt(a,(0,.987),[r'$f(a)=0$',r'$f(a)=0.73a$',r'$f(a)=a^2$'][j],ink,size=11.3)
    txt(a,(0,-.62),[r'$\nabla p=0$',r'$\nabla p\ne 0$',r'$\mathrm{no\ potential}$'][j],ink if j!=2 else rust)
save(fig,'straightchoices')
# A radial stream tube between two circular arcs at r and 2r in a fixed slab.
fig,ax=sub(h=2.4,n=2)
a=ax[0];title(a,'Velocity along the rays')
a.set(xlim=(-.24,2.58),ylim=(-.85,.85))
ang=.33
t=np.linspace(-ang,ang,70)
arc=pol(1,t);arc2=pol(2,t)
a.fill(*np.hstack([arc,arc2[:,::-1]]),color=wash)
for phi in np.linspace(-ang,ang,7):
    a.plot(*pol(np.array([.2,2.36]),phi),color=teal,lw=.88)
for phi in (-ang,0,ang):
    for r in (1.,2.):
        arrow(a,pol(r,phi),pol(1.24*r,phi),rust,1.6)
for r,s in [(1,r'$R_*$'),(2,r'$2R_*$')]:
    a.plot(*pol(r,t),color=gold,lw=2)
    txt(a,pol(r+.035,-ang-.154),s)
dot(a,(0,0));txt(a,(-.10,-.09),r'$O$')
a=ax[1];a.axis('on');a.set_aspect('auto')
title(a,'Values relative to the first cut')
r=np.linspace(1,2,161)
for curve,c,lab in [(r,rust,r'$|U|$'),(r**-2,teal,r'$\rho$'),(r**-1,ink,r'$|\rho U|$')]:
    a.plot(r,curve,c=c,lw=1.55);txt(a,(2.035,curve[-1]),lab,c,'left')
a.spines[['right','top']].set_visible(False)
a.set(xticks=[1,1.5,2],yticks=[.25,.5,1,1.5,2],xlim=(1,2.24),ylim=(.12,2.1))
a.tick_params(labelsize=8.5,colors=ink)
a.set_xlabel(r'$r/R_*$',labelpad=0,color=ink)
a.grid(color=slate,lw=.35,alpha=.5)
assert np.allclose(r*r**-2*r,1.)
save(fig,'streamtube')
print('Sector pressure arrows, disk offsets, three ruled drawings and radial mass flux.')


# Gold unit-radius reference helix and two choices of transverse extension.
fig,ax=sub(h=2.60)
hh=1.65
for j,a in enumerate(ax[:2]):
    title(a,['No twist','No shear'][j]);a.set(xlim=(-1.62,1.62),ylim=(-2.06,2.06))
    for r in [1.38,.62,1.]:
        lead=hh*r**(2-2*j)
        t=np.linspace(0,2*pi,401)
        y=r*sin(t)
        x=r*cos(t)
        z=lead*(t/(2*pi)-.5)
        xy=np.array([x,.36*y+.93*z])
        if r==1:
            if j==0:goldline=xy
            else:assert np.allclose(goldline,xy)
        for zz in (-lead/2,lead/2):
            a.plot(x,.36*y+.93*zz,color=slate,lw=.54,ls='--')
        a.plot(*xy,c='white',lw=3.)
        a.plot(*xy,c=gold if r==1 else teal,lw=2.15 if r==1 else 1.25)
        dot(a,xy[:,0],gold if r==1 else teal)
        arrow(a,xy[:,295],xy[:,305],gold if r==1 else teal,1.2,8)
    a.plot([0,0],[-1.71,1.88],c=slate,lw=.72,ls=':',zorder=-1)
a=ax[2];a.set_aspect('auto');a.axis('on');title(a,'Rise per turn')
rr=np.linspace(.54,1.45,200)
a.plot(rr,rr**2,c=teal,lw=1.5);a.plot(rr,rr*0+1,c=ink,lw=1.5);dot(a,(1,1),gold)
for r in (.62,1.38):
    for q in (1,r**2):dot(a,(r,q),teal if q!=1 else ink)
a.spines[['right','top']].set_visible(False)
a.set(xlim=(.47,1.5),ylim=(.15,2.19),xticks=[.62,1,1.38],yticks=[.5,1,1.5,2])
a.set_xlabel(r'$r/r_*$',labelpad=1,color=ink)
txt(a,(.51,2.04),r'$H/H_*$',ink,'left')
txt(a,(.93,1.79),'no twist',teal,size=8.7);txt(a,(1.24,.69),'no shear',ink,size=8.7)
a.tick_params(labelsize=8.2,colors=ink)
fig.subplots_adjust(left=.012,right=.985,wspace=.32,bottom=.19)
save(fig,'leads')
# Five possible *orbits* of a spatial similarity, with an unambiguous axis or center.
fig,ax=sub(h=1.96,n=5)
for i,a in enumerate(ax):
    t=np.linspace(0,1,425)
    title(a,['Translation','Rotation','Screw','Dilation','Rotation and\ndilation'][i])
    a.set(xlim=(-1,1),ylim=(-1.17,1.21))
    if i in [1,2,4]:
        a.plot([0,0],[-1.04,1.04],c=slate,ls=':',lw=1.05)
    if i==0:xy=np.array([-.67+1.28*t,-.69+1.48*t])
    elif i==1:xy=pol(.83,2*pi*t);xy[1]*=.43
    elif i==2:
        xy=pol(.74,4.7*pi*t);xy[1]=.32*xy[1]+1.75*t-.86
    elif i==3:
        xy=np.array([.1+.69*t,.13+.81*t]);dot(a,(0,0))
        for u in [2.45,3.43,4.72,5.7]:a.plot(*pol(np.array([0,1]),u),color=slate,lw=.9)
    else:
        rad=.185*exp(1.56*t);xy=pol(rad,4.5*pi*t);xy[1]=.48*xy[1]+.975*rad-.36;dot(a,(0,-.36))
        for sign in [-1,1]:a.plot([0,sign*.92],[-.36,.42],':',lw=.89,c=slate)
    a.plot(*xy,color=teal,lw=1.52)
    arrow(a,xy[:,306],xy[:,313],teal,1.3,9)
    dot(a,xy[:,0],gold)
    txt(a,(0,-1.1),[r'$v$',r'$\omega$',r'$\omega,\,v_z$',r'$\gamma$',r'$\omega,\,\gamma$'][i],ink,size=10.4)
    a.title.set_size(9.3)
save(fig,'motions')
print('Coincident reference helix, transverse rise profiles and five similarity orbits.')
