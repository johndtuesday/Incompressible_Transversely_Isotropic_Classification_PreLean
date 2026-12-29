"""Draw views of computed intersections and complete straight-fiber constructions."""
import sys
from samples import *
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.patches import Polygon, FancyArrowPatch
folder=sys.argv[1] if len(sys.argv)>1 else None
out=Path(__file__).resolve().parents[1]/'figures'
plt.rcParams.update({'font.family':'DejaVu Serif','mathtext.fontset':'cm','pdf.fonttype':42,
                     'font.size':10.5,'lines.solid_capstyle':'round','path.simplify':False})
teal,rust,ink,slate,gold,wash='#006f70','#b34925','#203751','#a0afba','#a66508','#edf3f5'
def save(f,n):
    f.savefig(out/(n+'.pdf'),bbox_inches='tight',pad_inches=.065,metadata={'CreationDate':None,'ModDate':None})
    plt.close(f)
def plain(a):
    a.axis('off');a.set_aspect('equal')
def title(a,s):
    a.set_title(s,color=ink,fontsize=10.4,fontweight='bold',pad=3)
def dot(a,p,c=ink,ms=4):
    a.plot(*p,'o',ms=ms,mec='white',mew=.53,c=c,zorder=18)
def tag(a,p,s,c=ink,dx=0,dy=0):
    a.annotate(s,p,xytext=(dx,dy),textcoords='offset points',ha='center',va='center',color=c,fontsize=11,zorder=20,bbox=dict(facecolor="white",edgecolor="none",alpha=.92,pad=.3))
def axesmark(a,x,y,r,h='x',v='y'):
    for d,s in [((r,0),h),((0,r),v)]:
        q=np.array([x,y])+d
        a.add_patch(FancyArrowPatch((x,y),q,color=ink,arrowstyle='-|>',mutation_scale=7,lw=.68))
        tag(a,q,'$'+s+'$',ink,dx=4 if d[0] else 0,dy=5 if d[1] else 0)
from matplotlib.patches import Circle
from matplotlib.colors import LinearSegmentedColormap
from matplotlib import ticker
palette=LinearSegmentedColormap.from_list("pressure",['#83c9d0','#faf8f0','#edac88'])
def scale(ax,lo,hi,vals,lab):
    cb=matplotlib.colorbar.ColorbarBase(ax,cmap=palette,norm=matplotlib.colors.Normalize(lo,hi),
       orientation='horizontal',ticks=vals)
    cb.outline.set_linewidth(.4);cb.outline.set_edgecolor(slate)
    cb.ax.tick_params(length=2,labelsize=8.8,colors=ink,pad=2)
    ax.text(-.06,.5,lab,transform=ax.transAxes,ha='right',va='center',c=ink,size=10)
def diskmap(ax,Z,lo,hi):
    plain(ax);ax.set(xlim=(-3.72,3.72),ylim=(-3.66,3.66))
    zz=np.pad(np.fft.fftshift(Z),((0,1),(0,1)),mode='wrap')
    im=ax.imshow(zz,origin='lower',extent=(-pi-pi/128,pi+pi/128)*2,cmap=palette,
                 vmin=lo,vmax=hi,interpolation='bilinear')
    edge=Circle((0,0),pi,ec='#647c8d',lw=.85,fill=False)
    ax.add_patch(edge);im.set_clip_path(edge)
    ax.text(3.44,0,r'$x$',c=ink,ha='center',va='center',size=11)
    ax.text(0,3.42,r'$y$',c=ink,ha='center',va='center',size=11)
    for dx,dy in [(pi,0),(0,pi)]:
        ax.plot([dx,.977*dx],[dy,.977*dy],c=ink,lw=.85)
def smallarrow(ax,u,v,c,s=7):
    ax.add_patch(FancyArrowPatch(u,v,shrinkA=0,shrinkB=0,arrowstyle='-|>',mutation_scale=s,lw=1.25,color=c,zorder=8))
def coord(ax):
    for sp in ['right','top']:ax.spines[sp].set_visible(False)
    for sp in ['bottom','left']:ax.spines[sp].set_color(slate)
    ax.tick_params(length=3,labelsize=9.4,colors=ink)
    ax.set_aspect('equal')

def slant(ax,sample,j,i,lab=None):
    # One orthographic view for every cut. Right, back and up are orthonormal
    # before projection. The same glyph factor acts on all three components.
    ca,sa=np.cos(.44),np.sin(.44); se=.59;ce=np.sqrt(1-se**2)
    T=np.array([[ca,sa,0],[-se*sa,se*ca,ce]])
    assert np.allclose(T@T.T,np.eye(2))
    plain(ax);ax.set(xlim=(-3.6,3.66),ylim=(-2.35,3.05))
    if lab:title(ax,lab)
    t=np.arange(181)*np.pi/90
    ax.fill(*(T[:,:2]@(pi*np.array([cos(t),sin(t)]))),fc='#eff6f5',ec='#7c97a0',lw=.85)
    for k in (0,1):
        u=pi*T[:,k];ax.plot(*np.outer([-1,1],u).T,c='#c0cfce',lw=.65)
        tag(ax,u,['$x$','$y$'][k],dx=[6,1][k],dy=[-3,7][k])
    # Column and row offsets of two in V correspond to pi/2. Include the
    # intermediate x columns to show the change across the diameter.
    G=sample['P'][j*(len(sample['times'])//2),:,i]
    def glyph(xy,N,c):
        assert abs(N@N-1)<2.e-12
        base=T[:,:2]@xy
        end=base+.94*T@N
        ax.plot(*np.stack([base,base+.94*T[:,2]]).T,c='#6e8191',lw=.85,ls=(0,(1.35,1.45)),zorder=4)
        ax.plot(*base,marker='o',ms=2.6,c=c,zorder=9)
        smallarrow(ax,base,end,c,7.45)
    for l in [2,0,-2]:
        for k in range(-3,4):
            if k*k+l*l>14:continue
            xy=np.array([k,l])*pi/4
            if np.linalg.norm(T[:,:2]@(xy-G))<.42:continue
            glyph(xy,sample['V'][32*j,:3,l+4,k+4],teal)
    glyph(G,sample['N'][j*(len(sample['N'])//2),:,i],gold)
def normalcuts(sample):
    P,N,tt,U=[sample[k] for k in ('P','N','times','U')]
    f=plt.figure(figsize=(7.24,4.92))
    a=f.add_axes([.003,.493,.366,.46])
    diskmap(a,U[0,3],-.48,.48)
    title(a,r'Data on $z=0$')
    a.plot([-pi,pi],[0,0],c=ink,lw=.82,ls='--')
    for y in [-2.15,-1.13,0,1.13,2.15]:
        for x in np.arange(-3,4)*pi/4:
            if x*x+y*y>8.45:continue
            C=gold if y==0 and abs(x-pi/2)<1e-6 else ink
            a.plot(x,y,'o',mfc='white',mec=C,mew=.88,ms=6)
            a.plot(x,y,'.',c=C,ms=3.6)
    tag(a,P[0,:,5],r'$M$',gold,5,10)
    scale(f.add_axes([.08,.473,.23,.019]),-.48,.48,[-.48,0,.48],r'$p_0$')
    b=f.add_axes([.397,.445,.595,.504])
    slant(b,sample,2,5,r'Unit directors on $z=1.6$')
    f.text(.697,.442,'Dashes show the vertical at each sample.',ha='center',c=ink,size=9.3)
    # At y=0 reflection forces Ny=0. The section therefore displays both
    # independent components without any foreshortening.
    a=f.add_axes([.06,.063,.912,.307]);coord(a)
    a.set(xlim=(-2.85,2.85),ylim=(-.055,2.02),yticks=[0,.8,1.6],
          xticks=[-pi/2,0,pi/2],xticklabels=[r'$-\pi/2$','$0$',r'$\pi/2$'])
    a.set_aspect('equal',adjustable='box')
    a.set_xlabel('$x$',labelpad=-7,loc='right',color=ink)
    a.set_ylabel('$z$',rotation=0,labelpad=5,color=ink)
    a.plot([-2.85,2.85],[0,0],c=ink,lw=.7,ls='--')
    a.plot([pi/2]*2,[0,1.6],color='#657987',lw=1.34,ls=':')
    for j in range(0,65,16):
        for k in range(-7,8):
            if k==4 and j!=64:continue
            x=k*pi/8;z=1.6*j/64
            d=sample['slice'][j//16,:,k+7]
            assert abs(d[1])<1e-10 and abs(d@d-1)<1.e-12
            smallarrow(a,[x,z],[x,z]+.292*d[[0,2]],teal,6.05)
    a.plot(P[:,0,5],tt,c=gold,lw=1.94,zorder=11)
    for j in (0,-1):dot(a,[P[j,0,5],tt[j]],gold,5.7)
    tag(a,[pi/2,0],r'$M$',gold,10,4)
    a.text(-2.76,2.17,'Unit directors in the plane '+r'$y=0$',c=ink,weight='bold',fontsize=10.15)
    save(f,'markcuts')
def cellcuts(sample):
    f=plt.figure(figsize=(7.38,4.62))
    V,U,P=[sample[k] for k in ('V','U','P')]
    q=np.arange(-4,5)*pi/4
    xx,yy=np.meshgrid(q,q)
    for j in range(3):
        x0=.002+.333*j
        a=f.add_axes([x0,.454,.327,.48])
        diskmap(a,U[j,3],-.06,.06)
        title(a,[r'Given at $z=0$',r'Computed at $z=5$',r'Computed at $z=10$'][j])
        mask=(xx**2+yy**2<(.94*pi)**2)&(xx**2+yy**2>0)
        for gx,gy in P[::len(P)//2,:,3]:
            mask&=np.hypot(xx-gx,yy-gy)>.35
        a.quiver(xx[mask],yy[mask],V[j*32,0][mask],V[j*32,1][mask],
              angles='xy',scale_units='xy',scale=.5,pivot='mid',width=.009,
              headwidth=3.2,headlength=3.65,headaxislength=3.25,color=ink,zorder=3)
        a.plot(0,0,'o',mec=ink,mfc='white',mew=1,ms=5.5,zorder=6)
        a.plot(0,0,'.',c=ink,ms=2.7,zorder=7)
        x,y=P[j*(len(P)//2),:,3]
        dot(a,(x,y),gold,6.2)
        tag(a,(x,y),r'$P_{'+str(j*5)+'}$',gold,5,9 if j!=2 else -9)
        b=f.add_axes([x0,.003,.327,.371])
        slant(b,sample,j,3)
    scale(f.add_axes([.089,.431,.235,.019]),-.06,.06,[-.06,0,.06],r'$p$')
    a=f.add_axes([.405,.367,.577,.111]);a.axis('off');a.set(xlim=(0,1),ylim=(0,1))
    L=.48*(.48*4.62/7.32)/(.577*7.38)
    a.quiver([.01],[.63],[L],[0],angles='xy',scale_units='xy',scale=1,width=.0054,color=ink)
    a.text(.065,.63,r'$|u|=0.24$',va='center',size=9.5,color=ink)
    dot(a,(.458,.63),gold,6.1)
    a.text(.49,.63,'Crossing of the gold fiber',va='center',size=9.4,color=ink)
    f.text(.5,.345,r'Full unit directors on the same three cuts',ha='center',c=ink,size=10.35,weight='bold')
    save(f,'cellcuts')
def cellpaths(sample):
    P,tt,N=[sample[k] for k in ('P','times','N')]
    f=plt.figure(figsize=(7.22,4.26))
    a=f.add_axes([.00,.023,.465,.89]);plain(a)
    def view(x,y,z):
        ca=.925;sa=np.sqrt(1-ca**2);ce=.934;se=np.sqrt(1-ce**2)
        return np.array([ca*x+sa*y,ce*z+se*(-sa*x+ca*y)])
    s=np.linspace(0,2*pi,150)
    for z in [0,5,10]:
        a.fill(*view(pi*cos(s),pi*sin(s),z),facecolor='#f1f6f6',edgecolor='#8fa7ac',lw=.8)
        a.text(-3.4,z*.934,'$z='+str(z)+'$',ha='right',va='center',color=ink,size=10)
    for i,c in [(1,teal),(2,ink),(3,gold)]:
        X,Y=P[:,:,i].T
        vals=view(X,Y,tt)
        a.plot(*vals,c=c,lw=2.2 if i==3 else 1.4)
        for j in (0,len(tt)//2,len(tt)-1):
            base=vals[:,j]
            smallarrow(a,base,base+.94*view(*N[j,:,i]),c,8.3)
            dot(a,base,c,5.1)
            if i==3:tag(a,base,'$P_{%d}$'%tt[j],gold,14,0)
    a.set(xlim=(-4.88,4.03),ylim=(-1.46,10.95))
    title(a,'Three fibers in space')
    b=f.add_axes([.561,.24,.42,.578]);coord(b)
    b.set(xlim=(-.12,2.08),ylim=(-.12,2.12),xticks=[0,.5,1,1.5,2],yticks=[0,.5,1,1.5,2])
    b.set_xlabel('$x$',labelpad=0,color=ink,loc='right')
    b.set_ylabel('$y$',rotation=0,labelpad=3,color=ink)
    f.text(.766,.956,'Gold fiber from above',ha='center',va='center',color=ink,weight='bold',size=10.4)
    X,Y=P[:,:,3].T
    b.plot(X,Y,c=gold,lw=2.05)
    for j,dx,dy,label in [(0,15,6,'0'),(len(tt)//2,14,-5,'5'),(-1,-14,8,'10')]:
        dot(b,(X[j],Y[j]),gold,6.4)
        tag(b,(X[j],Y[j]),'$P_{'+label+'}$',gold,dx,dy)
        smallarrow(b,P[j,:,3],P[j,:,3]+1.39*N[j,:2,3],ink,8.3)
    dot(b,(0,0),ink,5)
    b.text(.07,.16,r'$O$',color=ink,size=10.5)
    f.text(.735,.081,r'$P_0,\ P_5,\ P_{10}$ are different particles',ha='center',color=ink,size=9.4)
    f.text(.735,.035,'on one fiber.',ha='center',color=ink,size=9.4)
    save(f,'cellpaths')
if __name__=='__main__':
    normalcuts(read('normal',folder))
    d=read('cells',folder);cellcuts(d);cellpaths(d)
