import sys, types, argparse
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch
from matplotlib.ticker import PercentFormatter, FuncFormatter
from scipy.optimize import brentq
p=argparse.ArgumentParser();p.add_argument('repo',type=Path);p.add_argument('--out',type=Path,default=Path('figuras'));args=p.parse_args();root=args.repo.resolve();out=args.out;out.mkdir(parents=True,exist_ok=True)
pkg=types.ModuleType('bb84_dd');pkg.__path__=[str(root/'src/bb84_dd')];sys.modules['bb84_dd']=pkg
from bb84_dd.integracion import model,phase
D=root/'results/integrated_model'
def read(n):return pd.read_csv(D/f'{n}.csv')
from matplotlib import font_manager
for f in Path('/usr/share/texmf/fonts/opentype/public/lm').glob('lmroman*.otf'): font_manager.fontManager.addfont(str(f))
plt.rcParams.update({'font.family':'serif','font.serif':['Latin Modern Roman','CMU Serif','DejaVu Serif'],'mathtext.fontset':'cm','font.size':10,'axes.labelsize':10,'axes.titlesize':11,'axes.spines.top':False,'axes.spines.right':False,'legend.fontsize':8,'pdf.fonttype':42,'axes.grid':False,'savefig.bbox':'tight','savefig.pad_inches':.12,'hatch.linewidth':.5})
col={0:'#343A40',1:'#0072B2',2:'#D55E00',4:'#009E73'}; ls={0:'--',1:'-.',2:':',4:'-'}; names={0:'Sin DD',1:'Hahn',2:'CPMG-2',4:'CPMG-4'}
ref='#343A40'; dd='#009E73'; rescue='#c7e9dc'; zero='#e5e7eb'
def save(fig,name):
    fig.savefig(out/f'{name}.pdf');fig.savefig(out/f'{name}.png',dpi=320);plt.close(fig)
def panel(ax,name):ax.set_title(name,loc='left',fontweight='bold');ax.grid(axis='y',alpha=.16);ax.set_axisbelow(True)
def rr(ax):ax.set(xscale='log',xlabel=r'Razón de tiempos $\tau_c/\tau$');ax.axvline(1,color='.65',lw=.8,ls=':')
a=read('AB1');st=read('AB1_MC');fig,axs=plt.subplots(1,2,figsize=(10.3,3.7),layout='constrained')
for n,g in a.groupby('pulsos'):
    h=st[st.pulsos==n]
    for ax,y,mc,se,scale in [(axs[0],'raw','uMC','u',100),(axs[1],'R','RMC','R',1000)]:
        ax.plot(g.r,g[y]*scale,color=col[n],ls=ls[n],lw=1.8,label=names[n]);ax.errorbar(h.r,h[mc]*scale,[scale*(h[mc]-h[se+'_lo']),scale*(h[se+'_hi']-h[mc])],fmt='o',ms=3,mfc='white',mew=.85,color=col[n],capsize=2,alpha=.9)
for ax,t in zip(axs,['(a) Error monofotónico acotado','(b) Cota de clave por emisión']):panel(ax,t);rr(ax)
axs[0].set_ylabel(r'Cota $e_1^{X,U}$ (%)');axs[1].set_ylabel(r'$10^3 R_{\mathrm{gate}}^L$ (bits / 1000 ventanas)');axs[0].legend(loc='lower left',ncol=2);axs[1].text(.03,.96,'Líneas: modelo\nPuntos: MC de conteos (K=2000)',ha='left',va='top',transform=axs[1].transAxes,fontsize=8)
save(fig,'AB1')

fig,ax=plt.subplots(figsize=(5.8,3.8),layout='constrained');f=a[a.pulsos==0].set_index('r');k=a.k.iloc[0]
for n in [1,2,4]:
    g=a[a.pulsos==n].set_index('r');x=100*(f.p-g.p);y=100*(f.raw-g.raw);assert np.max(abs(y-k*x))<1e-11;ax.scatter(x[::4],y[::4],s=18,facecolors='none',edgecolors=col[n],label=names[n])
x=np.linspace(0,4.9,100);ax.plot(x,k*x,color=ref,lw=1.2,label=rf'Pendiente $\kappa={k:.3f}$');ax.set(xlabel=r'Reducción de $p_Z$ (puntos porcentuales)',ylabel=r'Reducción de $e_{1,\mathrm{raw}}^{X,U}$ (puntos porcentuales)');panel(ax,'Transferencia directa A → B');ax.legend();save(fig,'AB1_transferencia')

r=np.geomspace(.01,100,241); L=np.linspace(1,165,657);F=[];M=[];lf=[];lm=[]
for x in r:
    p0,p4=phase(x,0),phase(x,4);F.append(model(L,p0)[1]);M.append(model(L,p4)[1]);lf.append(brentq(lambda l:model(l,p0)[2],1,270));lm.append(brentq(lambda l:model(l,p4)[2],1,270))
F,M=np.array(F).T,np.array(M).T;lf,lm=np.array(lf),np.array(lm);delta=1000*(M-F);assert np.min(delta)>-1e-12;assert np.all(lm>=lf)
assert np.all(F[L[:,None]>lf[None,:]]==0);assert np.all(M[L[:,None]>lm[None,:]]==0)
G=np.divide(100*(M-F),F,out=np.full_like(F,np.nan),where=F>0)
np.savez_compressed(out/'AB2_malla.npz',razon_tauc_tau=r,distancia_km=L,R_libre=F,R_CPMG4=M,ganancia_relativa=G,ganancia_absoluta_por_mil=delta,limite_libre_km=lf,limite_CPMG4_km=lm)
print(f'AB2 malla: {F.size} nodos, {2*len(r)} raíces; referencia cero enmascarada.')

fig,axs=plt.subplots(1,2,figsize=(11.5,4.5),layout='constrained')
levels=[0,10,25,50,100,200,500,1000]; cmap=plt.get_cmap('viridis',len(levels)-1).copy();cmap.set_over('#a53b29');norm=BoundaryNorm(levels,cmap.N)
ax=axs[0];ax.set_facecolor(zero);im=ax.pcolormesh(r,L,np.ma.masked_invalid(G),norm=norm,cmap=cmap,shading='auto',rasterized=True);ax.fill_between(r,lf,lm,color=rescue,hatch='///',edgecolor='#478678',linewidth=0,zorder=3)
cs=ax.contour(r,L,np.ma.masked_invalid(G),levels=[25,50,100,200],colors='white',linewidths=.65);ax.clabel(cs,fmt='%d%%',fontsize=7,inline=True)
fig.colorbar(im,ax=ax,ticks=levels,extend='max',label='Ganancia relativa (%)',spacing='uniform',shrink=.89)
ax.text(.014,158,'Ambas cotas = 0',fontsize=8,color=ref);ax.annotate('Solo CPMG-4\nproduce cota positiva',xy=(5,144),xytext=(.025,110),arrowprops=dict(arrowstyle='->',color=ref,lw=.8),fontsize=8,bbox=dict(fc='white',ec='none',alpha=.9));ax.set_title('(a) Ganancia relativa: solo si referencia > 0',loc='left',fontweight='bold',fontsize=10)
ax=axs[1];ax.set_facecolor(zero);lev=[.00001,.0001,.001,.01,.1,.5,1,2,4];cmap2=plt.get_cmap('cividis',len(lev)-1).copy();cmap2.set_under('#f3ebc2');cmap2.set_over('#7e3000');im=ax.pcolormesh(r,L,np.ma.masked_where(delta<=0,delta),norm=BoundaryNorm(lev,cmap2.N),cmap=cmap2,shading='auto',rasterized=True);cs=ax.contour(r,L,delta,levels=[.001,.01,.1,1],colors='white',linewidths=.75);ax.clabel(cs,fmt=lambda x:f'{x:g}',fontsize=7);fig.colorbar(im,ax=ax,ticks=lev,format=FuncFormatter(lambda x,pos:f'{x:g}'),extend='both',label='Bits adicionales / 1000 ventanas',spacing='uniform',shrink=.89);ax.set_title('(b) Ganancia absoluta: definida también si R = 0',loc='left',fontweight='bold',fontsize=10)
for ax in axs:
    ax.plot(r,lf,color='#c23b22',ls='--',lw=1.5,label='Límite sin DD',zorder=4);ax.plot(r,lm,color='#005a75',lw=1.5,label='Límite CPMG-4',zorder=4);ax.set(xscale='log',xlabel=r'$\tau_c/\tau$',ylabel='Distancia de fibra (km)',ylim=(1,165));ax.axvline(1,color='white',lw=.8,ls=':',zorder=4);ax.plot(1,140,'o',mec='black',mfc='white',ms=4,zorder=5)
axs[1].legend(loc='lower left',framealpha=.95);axs[0].legend(handles=[Patch(facecolor=rescue,hatch='///',edgecolor='#478678',label='Referencia cero; CPMG-4 positivo'),Patch(facecolor=zero,label='Ambas cotas cero')],loc='lower left',framealpha=.95)
save(fig,'AB2')

fig,ax=plt.subplots(figsize=(6.4,3.6),layout='constrained');ll=np.linspace(120,158,381);f,m=[1000*model(ll,phase(1,n))[1] for n in [0,4]];j=np.argmin(abs(r-1));ax.axvspan(lf[j],lm[j],color=rescue,alpha=.8,label='Solo CPMG-4 positivo');ax.plot(ll,f,color=ref,ls='--',lw=1.8,label='Sin DD');ax.plot(ll,m,color=dd,lw=1.8,label='CPMG-4');ax.axvline(lf[j],color=ref,ls=':');ax.axvline(lm[j],color=dd,ls=':');ax.text(lf[j]-.4,.001,f'{lf[j]:.2f}',ha='right',fontsize=8);ax.text(lm[j]+.4,.001,f'{lm[j]:.2f}',ha='left',fontsize=8);ax.set(xlabel='Distancia de fibra (km)',ylabel='Bits / 1000 ventanas',ylim=(-.0005,None));panel(ax,'Corte de AB2 en $\\tau_c/\\tau=1$');ax.legend();save(fig,'AB2_corte')

h=read('alcance');fig,ax=plt.subplots(figsize=(5.8,3.4),layout='constrained');ax.plot(h.r,h.G_gate,label='Tasa decoy por ventana',color=dd);ax.plot(h.r,h.G_sim,label='Fracción simétrica original',ls='--',color=ref);rr(ax);panel(ax,'Comparación de métricas a 49 km');ax.set_ylabel('Incremento relativo (%)');ax.legend();save(fig,'AB2_benchmark')

b=read('AB3');fig,axs=plt.subplots(1,2,figsize=(10.3,3.8),layout='constrained')
for n in [0,4]:
    g=b[(b.sigma_fija==False)&(b.pulsos==n)];c=col[n]
    axs[0].plot(g.r,g.mu,color=c,lw=1.9,label=names[n]+': malla');axs[0].plot(g.r,g.thin,color=c,ls=':',lw=1.8,label=names[n]+': aproximación')
    axs[1].plot(g.r,1000*g.Ropt,color=c,lw=1.9,label=names[n]+': fuente optimizada');axs[1].plot(g.r,1000*g.Rfija,color=c,ls='--',lw=1.5,label=names[n]+': fuente inicial')
for ax,t in zip(axs,['(a) Intensidad signal óptima','(b) Cuatro configuraciones de tasa']):panel(ax,t);rr(ax);ax.legend(loc='best',fontsize=7.5)
axs[0].set_ylabel(r'$\mu^*$ (fotones medios / pulso)');axs[1].set_ylabel('Bits / 1000 ventanas');save(fig,'AB3')
fig,ax=plt.subplots(figsize=(6,3.6),layout='constrained');g=b[np.isclose(b.r,1)&(~b.sigma_fija)].set_index('pulsos');v=1000*np.array([g.loc[0,'Rfija'],g.loc[4,'Rfija'],g.loc[0,'Ropt'],g.loc[4,'Ropt']]);bars=ax.bar(range(4),v,color=[ref,dd,ref,dd],hatch=['','','//','//'],width=.62);ax.bar_label(bars,fmt='%.3f',padding=3,fontsize=9);ax.set_xticks(range(4),['Inicial\nsin DD','Inicial\nCPMG-4','Optimizada\nsin DD','Optimizada\nCPMG-4']);ax.set(ylabel='Bits / 1000 ventanas',ylim=(0,3.9));panel(ax,'Comparación a $\\tau_c/\\tau=1$');save(fig,'AB3_cuatro')
fig,ax=plt.subplots(figsize=(6,3.5),layout='constrained');
for n in [0,4]:
    g=b[b.sigma_fija&(b.pulsos==n)];ax.plot(g.r,g.mu,color=col[n],lw=1.8,label=names[n]+': malla');ax.plot(g.r,g.thin,color=col[n],ls=':',label=names[n]+': aproximación')
rr(ax);panel(ax,'Control de sensibilidad: amplitud OU fija');ax.set_ylabel(r'$\mu^*$ (fotones medios / pulso)');ax.legend(ncol=2);save(fig,'AB3_sigma_fija')

s=read('AB4');fig,ax=plt.subplots(figsize=(6.5,4),layout='constrained')
for n in [0,4]:
    g=s[s.pulsos==n];xx=g.N.to_numpy()/1e6;ax.plot(xx,100*g.F,marker='o',ms=3.4,color=col[n],ls=ls[n],label=names[n]);ax.fill_between(xx,100*g.lo.to_numpy(),100*g.hi.to_numpy(),color=col[n],alpha=.15);ax.plot(xx,100*g.lo_simultaneo,ls=':',lw=.9,color=col[n]);row=g[g.lo_simultaneo>=.9].iloc[0];ax.axvline(row.N/1e6,color=col[n],lw=1,ls=':');ax.plot(row.N/1e6,100*row.F,'s',color=col[n],ms=6,label=f'{row.N/1e6:.2f} M: lím. simult. $\geq$ 90%')
ax.axhline(90,color='#9b5b00',ls='--',lw=1,label='Objetivo del 90%');ax.set(xscale='log',xlabel='Ventanas emitidas por bloque (millones)',ylabel='Bloques con estimación positiva (%)',ylim=(-3,104));panel(ax,'AB4: recursos estadísticos iid');ax.legend(loc='lower right',fontsize=8);save(fig,'AB4')
w=read('weak');h=read('confirmacion');fig,axs=plt.subplots(1,2,figsize=(10,3.7),layout='constrained')
for n in [0,4]:
    g=w[w.pulsos==n];ax=axs[0];ax.plot(g.nu,1000*g.mediana,color=col[n],ls=ls[n],label=names[n]);ax.fill_between(g.nu.to_numpy(),1000*g.p10.to_numpy(),1000*g.p90.to_numpy(),color=col[n],alpha=.13);g=h[h.pulsos==n];ax=axs[1];ax.errorbar(g.nu,1000*g.med,yerr=[1000*(g.med-g.lo),1000*(g.hi-g.med)],color=col[n],ls=ls[n],marker='o',ms=3,capsize=3,label=names[n])
for ax,t in zip(axs,['(a) Exploración: 4000 bloques/punto','(b) Confirmación: 16000 bloques/punto']):panel(ax,t);ax.set(xlabel=r'Intensidad weak decoy $\nu$',ylabel='Mediana (bits / 1000 ventanas)');ax.legend()
axs[1].set_xticks([.08,.09,.10,.11,.12]);axs[1].xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:.3f}'));save(fig,'AB4_weak_suplemento')
print('Figuras generadas:',len(list(out.glob('*.pdf'))),'| mapas densos:',F.shape,'| transferencia verificada en toda la malla AB1')


o=read('OU_trayectorias');fig,ax=plt.subplots(figsize=(6.2,3.7),layout='constrained');x=np.arange(len(o));ax.plot(x,100*o.p_exact,'D',color=ref,label='Integral OU');ax.errorbar(x,100*o.p_mc,100*1.96*o.W_se/2,fmt='o',mfc='white',color=dd,capsize=3,label='Trayectorias OU, 20000 por secuencia');ax.set_xticks(x,[names[int(n)] for n in o.pulsos]);ax.set_ylabel(r'Probabilidad de fase $p_Z$ (\%)');ax.set_yscale('log');panel(ax,'Validación independiente de la memoria');ax.legend();save(fig,'OU_validacion')
