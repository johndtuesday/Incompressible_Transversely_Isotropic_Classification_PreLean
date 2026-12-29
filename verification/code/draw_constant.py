"""Direct parameter plots for the constant principal stretches."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from numpy import sin,cos,pi
out=Path(__file__).resolve().parents[1]/'figures'
plt.rcParams.update({'font.family':'DejaVu Serif','mathtext.fontset':'cm','pdf.fonttype':42,'font.size':9.4})
teal,rust,ink,slate,gold,wash='#006f70','#ad3c1e','#22384f','#8ca1ac','#986311','#e8eef0'
def save(f,n):
    f.savefig(out/(n+'.pdf'),bbox_inches='tight',pad_inches=.065,metadata={'CreationDate':None,'ModDate':None})
    plt.close(f)
def bare(a):a.set_aspect('equal');a.axis('off')
def pol(r,t):return np.array([r*cos(t),r*sin(t)])
fig,ax=plt.subplots(1,3,figsize=(7.3,2.60))
for i,(a,c,d) in enumerate(zip(ax,[1,.6,0],[0,.8,1])):
    bare(a);a.set(xlim=(-1.08,1.08),ylim=(-1.09,1.13))
    a.set_title(['Circular shells','Spiral sheets','Meridian planes'][i],color=ink,size=10.2)
    for r in [.3,1.0]:
        a.add_patch(Circle((0,0),r,ec=slate,fc='none',lw=.7))
    if not d:
        for r in [.4,.53,.68,.81,.93]:
            a.add_patch(Circle((0,0),r,ec=gold if r==.68 else teal,fc='none',lw=2 if r==.68 else 1))
    else:
        rr=np.linspace(.30,1,200)
        for j in range(15):
            theta=.45+2*pi*j/15-c/d*np.log(rr/.68)
            a.plot(*pol(rr,theta),color=gold if not j else teal,lw=2.15 if not j else .96)
    for j in range(5):
        t=.45+2*pi*j/5
        p=pol(.68,t)
        B=c*pol(1,t)+d*pol(1,t+pi/2)
        tangent=-d*pol(1,t)+c*pol(1,t+pi/2)
        assert abs(tangent@B)<1.e-12
        a.plot(*np.column_stack((p-.138*B,p+.138*B)),color='white',lw=3)
        a.plot(*np.column_stack((p-.138*B,p+.138*B)),color=rust,lw=1.75)
        if j==0:a.plot(*p,'o',ms=4.8,color=gold,mec='white',mew=.5)
    a.text(0,-.025,[r'$b=e_r$',r'$b$',r'$b=e_\theta$'][i],color=rust,ha='center',va='center',fontsize=10)
    a.text(0,-1.18, [r'$d=0$',r'$cd\ne 0$',r'$c=0$'][i],ha='center',color=ink,size=10.1)
fig.subplots_adjust(left=.01,right=.99,bottom=.1,top=.87,wspace=.095);save(fig,'planes5')
fig=plt.figure(figsize=(7.1,3.85))
q=.8;M=-125/64
assert np.isclose(-q**3*M,1)
for j in range(2):
    a=fig.add_axes([.015+.50*j,.371,.465,.514]);bare(a)
    color=(teal,rust)[j]
    scale=q**j
    def proj(r,t,s):
        X=scale*r*cos(M**j*t);Y=scale*r*sin(M**j*t);Z=(-scale if j else scale)*r*s
        return np.array([.75*X-.66*Y+0*Z,.24*X+.27*Y+.89*Z])
    limits=[]
    def line(r,t,s,c=slate,lw=.53):
        xy=proj(r,t,s);limits.append(xy)
        a.plot(*xy,color=c,lw=lw)
    rr=np.linspace(.53,1.78,90)
    tt=np.linspace(-.365,.365,90)
    for s in [-.44,.49]:
        for t in np.linspace(-.365,.365,7):line(rr,t,s)
        for r in np.linspace(.53,1.78,5):line(r,tt,s)
    for r in [.53,1.78]:
        for t in np.linspace(-.365,.365,7):line(r,t,np.linspace(-.44,.49,65))
    for t in [-.365,0,.365]:
        for s in [-.26,.016,.266]:
            line(rr,t,s,gold if (s==.266 and not t) else color,2.45 if (s==.266 and not t) else 1.1)
    center=proj(1.22,0,.266);a.plot(*center,'o',mec='white',mew=.65,color=gold,ms=5)
    xy=np.hstack(limits)
    x,y=(xy.max(axis=1)+xy.min(axis=1))/2
    a.set(xlim=(x-1.35,x+1.35),ylim=(y-.99,y+.99))
    fig.text(.25+.50*j,.973,('Reference configuration','Current configuration')[j],ha='center',color=color,size=10.7,weight='bold')
    fig.text(.25+.5*j,.917,(r'$\Theta=0$ through the mark',r'$\theta=0$ through the image')[j],ha='center',color=ink,size=9.5)
    a=fig.add_axes([.035+.50*j,.002,.438,.346]);bare(a)
    for s in [-.44,-.26,.016,.266,.49]:
        z=(1-2*j)*s
        a.plot([0,.53*scale],[0,z*.53*scale],ls=':',lw=.65,c=slate)
        a.plot(scale*rr,scale*rr*z,c=gold if s==.266 else color,lw=2.1 if s==.266 else 1.1)
    for r in (.53,1.78):
        a.plot([r*scale]*2,scale*r*(1-2*j)*np.array([-.44,.49]),color=slate,lw=.57)
    for v in [(2.05,0),(0,.87)]:
        a.annotate('',v,(0,0),arrowprops={'arrowstyle':'->','color':ink,'lw':.7})
    a.text(2.12,0,['$R$','$r$'][j],c=ink,va='center')
    a.text(-.12,.76,['$Z$','$z$'][j],c=ink,ha='right')
    a.plot(1.22*scale,1.22*scale*.266*(1-2*j),'o',mec='white',mew=.65,color=gold,ms=5)
    a.set(xlim=(-.36,2.47),ylim=(-.93,1.01))
save(fig,'meridian5')
fig=plt.figure(figsize=(7.3,3.56))
l=1.22
def amp(v):
    return v*.5*np.exp(-1/np.maximum(1-v*v,1.e-14))
for j in range(2):
    a=fig.add_axes([.018+.5*j,.383,.46,.52]);bare(a)
    scale=l**j
    color=(teal,rust)[j]
    a.set(xlim=(-2.63,2.63),ylim=(-1.32,1.32))
    a.plot([-2.46,2.46],[0,0],color=slate,lw=.65,ls='--')
    for i in [-1,1]:
        cx=i*1.10*scale;R=.91*scale
        a.add_patch(Circle((cx,0),R,ec=slate,fc=wash,lw=.8))
        a.plot(cx,0,'.',color=ink,ms=3)
        for r in [.24,.51,.72,.83]:
            a.add_patch(Circle((cx,0),R*r,ec=gold if r==.51 else slate,fc='none',lw=1.15 if r==.51 else .38))
            for t in np.arange(0,2*pi-.01,2*pi/int(r*23+4)):
                p=pol(r*R,t)+np.array([cx,0])
                h=amp(r)*scale*pol(1,t+pi/2)*1.28
                a.plot(*np.column_stack([p-h,p+h]),lw=1.4,c=color)
    fig.text(.25+.5*j,.942,('Reference configuration','Current configuration')[j],ha='center',color=color,size=10.5,weight='bold')
a=fig.add_axes([.18,.105,.65,.222])
t=np.linspace(-2.4,2.4,1151)
a.axhline(0,color=ink,lw=.6)
for i in [-1,1]:
    a.axvline(i*1.10,color=slate,lw=.6,ls=':')
    a.axvspan(i*1.1-.91,i*1.1+.91,color=wash)
    a.plot(t[(i*t)>0],amp((t[(i*t)>0]-1.1*i)/.91),lw=1.8,color=teal)
a.text(0,.052,'axial',c=ink,ha='center',size=8.7)
a.set(xlim=(-2.4,2.4),ylim=(-.105,.105),yticks=[-.08,0,.08],xticks=[-1.1,0,1.1],xticklabels=[r'$C_1$','0',r'$C_2$'])
a.spines[['top','right','bottom']].set_visible(False);a.tick_params(labelsize=8.6)
a.set_ylabel(r'$w_2$',rotation=0,labelpad=13,color=ink)
a.text(2.49,-.025,r'$X_1$',color=ink)
save(fig,'centers')
print('Three constant-stretch plates. Signed meridian determinant and trace normals checked.')

# Return to the marked sector using the exact same labels as the first figure.
fig,axes=plt.subplots(1,4,figsize=(7.42,1.92))
for i,a in enumerate(axes.flat):
    bare(a)
    ratio=1.18 if i==3 else 1.
    def picture(r,t):
        return pol(ratio*np.sqrt(r*r+(i==1)),t-(i==2)*np.log(r))
    A,B=.47,1.87
    rr=np.linspace(1,2.25,410);tt=np.linspace(A,B,160)
    contour=np.hstack([picture(2.25,tt),picture(rr[::-1],B),picture(1,tt[::-1]),picture(rr,A)])
    a.fill(*contour,color='#f3f7f8')
    for r in np.linspace(1,2.25,6):a.plot(*picture(r,tt),c=slate,lw=.49)
    for t0 in np.linspace(A,B,8):a.plot(*picture(rr,t0),c=slate,lw=.49)
    for t0 in np.arange(-.39,1.9,.112):
        t=t0+np.log(rr);use=(t>A)&(t<B)
        a.plot(*picture(rr[use],t[use]),color=teal,lw=1.12)
    a.plot(*contour,c=ink,lw=.97)
    track=picture(rr,.8+np.log(rr))
    if i==2:assert max(abs(track[0]*sin(.8)-track[1]*cos(.8)))<1.e-12
    a.plot(*track,c=gold,lw=2.4)
    a.plot(*picture(1.64,.8+np.log(1.64)),'o',c=ink,ms=5,mec='white',mew=.55)
    a.plot(0,0,'o',c=slate,ms=3)
    mid=(contour.max(axis=1)+np.minimum(contour.min(axis=1),0))/2
    a.set(xlim=mid[0]+np.array([-1.81,1.81]),ylim=mid[1]+np.array([-1.54,1.54]))
    a.set_title(['Reference','Wider hole','Negative shear','Lateral stretch'][i],size=9.1,weight='bold',color=ink,pad=2)
    a.text(.5,-.015,[r'$\Theta=\Theta_0+\log R$',r'$r^2=R^2+1,\quad\theta=\Theta$',r'$r=R,\quad\theta=\Theta-\log R$',r'$r=1.18R,\quad\theta=\Theta$'][i],transform=a.transAxes,ha='center',va='top',size=8.75,color=ink)
fig.subplots_adjust(wspace=.045,left=.004,right=.996,bottom=.16,top=.827)
save(fig,'sector_choices')
print('Gold spiral straightens along the full radial parameter interval sampled.')
