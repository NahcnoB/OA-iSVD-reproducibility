"""Portable plots for the temporal-response and rank diagnostics."""
import argparse
from pathlib import Path
import numpy as np
import plot as p
from matplotlib import pyplot as plt
from matplotlib.ticker import AutoMinorLocator
from matplotlib.colors import LinearSegmentedColormap
D=Path(__file__).resolve().parents[1]/'work/experiments/rev4/plots'
palette=LinearSegmentedColormap.from_list('diverging',['#11356f','#2f64ac','#6e9fd4','#bcd6ef','#fdfdfc','#f7cbba','#e68a6f','#c44839','#84182a'],N=513)

def field(ax,x,y,z,limit,level=0):
    assert np.isfinite(z).all() and np.max(np.abs(z))<=limit
    # Scalar interpolation on the original physical rectangle.
    xx=np.linspace(x[0],x[-1],1080)
    yy=np.linspace(y[0],y[-1],int(round(1080*np.ptp(y)/np.ptp(x))))
    q=np.array([np.interp(xx,x,t)for t in z])
    q=np.array([np.interp(yy,y,t)for t in q.T]).T
    h=ax.imshow(q,origin='lower',extent=(x[0],x[-1],y[0],y[-1]),interpolation='none',cmap=palette,vmin=-limit,vmax=limit,aspect='equal')
    if level:ax.contour(x,y,z,levels=[-level,level],colors=p.INK,linewidths=.38,linestyles=['dashed','solid'])
    return h

def style(ax,i,title,xlabel='',ylabel=''):
    p.axes_style(ax,'',0,xlabel,ylabel)
    ax.set_title(r'$('+chr(97+i)+r')$ '+title,pad=5,fontsize=8.3)

def bar(fig,h,bottom,ticks,label):
    c=fig.colorbar(h,cax=fig.add_axes([.21,bottom,.62,.013]),orientation='horizontal',ticks=ticks)
    c.ax.tick_params(direction='in',width=.6,length=3)
    c.ax.xaxis.set_label_position('top')
    c.ax.set_xlabel(label,labelpad=4)

def lines(m):
    fig,ax=plt.subplots(figsize=(p.WIDTH,68/25.4))
    fig.subplots_adjust(left=.11,right=.975,bottom=.285 if m==9 else .21,top=.962)
    if m==9:
        z=np.load(D/'wake.npz')['Y']
        ax.set_yscale('log')
        ax.set(xlim=(1,200),ylim=(1e-16,2e-3),xticks=[1,25,50,75,100,125,150,175,200])
        p.axes_style(ax,'',0,'Mode index, $j$',r'Reprojection error, $\epsilon_j$')
        ax.axvline(114,color=p.GRAY,lw=.60,ls=':')
        for j,(text,ls)in enumerate([('Forced R','-'),('OA-iSVD','--'),('Fixed H','-.')]):
            ax.plot(np.arange(1,201),z[j],color=p.STYLES[[1,0,2][j]][0],ls=ls,label=text)
        ax.plot([114],[z[0,113]],'o',color=p.STYLES[1][0],ms=4,mfc='white',label='$j=114$')
        p.legend(fig,ax,4)
    else:
        z=np.load(D/'vortex.npz')
        ax.set(xlim=(0,512),ylim=(0,1.03),xticks=[0,64,128,192,260,328,384,448,512])
        p.axes_style(ax,'',0,'Retained velocity modes, $r$','Cumulative fraction')
        for j,(k,i,name) in enumerate([('vel',260,'Kinetic energy'),('ens',328,'Enstrophy')]):
            f=np.r_[0,z[k]]
            ax.plot(np.arange(513),f,color=p.STYLES[j][0],ls=p.STYLES[j][1],label=name)
            ax.plot([i,i],[0,f[i]],color=p.GRAY,ls=':',lw=.6)
            ax.plot([i],[f[i]],'o',color=p.STYLES[j][0],ms=4,mfc='white')
        ax.axhline(.9,color=p.INK,ls=':',label=r'$90\%$ target' if p.mpl.rcParams['text.usetex'] else '90% target')
        ax.legend(loc='lower right',frameon=False)
    ax.set_title('')
    return fig

def wake():
    z=np.load(D/'terms.npz')
    fig=plt.figure(figsize=(p.WIDTH,163/25.4))
    for i,(key,first,level,limit,caption)in enumerate([
        ('V','Reprojection error',2,6,'Transverse mode error'),
        ('P','Pressure response error',.6,2,'Pressure response error')]):
        names=[first,'Accumulated $J$ term',r'Residual $\times 500$']
        for j in range(3):
            ax=fig.add_axes([.077+j*.308,.157+(1-i)*.481,.271,.281])
            h=field(ax,z['x'],z['y'],z[key][j]*(500 if j==2 else 1),limit,level)
            ax.set(xticks=[1,2,3,4],yticks=[-2,-1,0,1,2])
            style(ax,i*3+j,names[j],'$x/D$','$y/D$' if j==0 else '')
            if j:ax.tick_params(labelleft=False)
        bar(fig,h,.045+(1-i)*.481,range(-limit,limit+1,1 if i else 2),caption+r' $(\times10^{-6})$')
    return fig


def vort():
    fig,axes=plt.subplots(2,3,sharex=True,sharey=True,figsize=(p.WIDTH,134/25.4))
    fig.subplots_adjust(left=.086,right=.976,bottom=.185,top=.936,wspace=.155,hspace=.225)
    z=np.load(D/'two.npy')
    x=np.linspace(0,2*np.pi,65)
    for k,ax in enumerate(axes.ravel()):
        i,j=divmod(k,3)
        h=field(ax,x,x,np.pad(z[k],((0,1),(0,1)),mode='wrap'),30,10)
        ax.set(xticks=[0,np.pi,2*np.pi],yticks=[0,np.pi,2*np.pi],xticklabels=['0',r'$\pi$',r'$2\pi$'],yticklabels=['0',r'$\pi$',r'$2\pi$'])
        style(ax,k,['Input','$r=260$','$r=328$'][j]+r', $t_{%d}$'%(256*(i+1)),'$x$' if i else '','$y$' if j==0 else '')
    bar(fig,h,.045,range(-30,31,10),r'Vorticity, $\omega$')
    return fig

def piv():
    fig,axes=plt.subplots(3,3,sharex=True,sharey=True,figsize=(p.WIDTH,110/25.4))
    fig.subplots_adjust(left=.09,right=.974,bottom=.23,top=.924,wspace=.16,hspace=.44)
    z=np.load(D/'piv.npz')
    for k,ax in enumerate(axes.ravel()):
        i,j=divmod(k,3)
        h=field(ax,z['x'],z['y'],z['vel'][j*2,i],6,2 if i<2 else 0)
        ax.set(xticks=range(10,61,10),yticks=[-10,0,10])
        style(ax,k,['Measured','Modes 2 and 3','Residual'][i]+r', $%d^\circ$'%(90*j),'$x$ (mm)' if i==2 else '','$y$ (mm)' if j==0 else '')
    bar(fig,h,.056,range(-6,7,2),r'Transverse velocity fluctuation or residual (m s$^{-1}$)')
    return fig

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=Path('figures'));parser.add_argument('--tex',action='store_true')
    args=parser.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    p.style(args.tex)
    for num,make in [(9,lambda:lines(9)),(10,wake),(11,lambda:lines(11)),(12,vort),(13,piv)]:
        fig=make()
        fig.savefig(args.out/f'Figure{num:02d}.pdf',dpi=300)
        plt.close(fig)

