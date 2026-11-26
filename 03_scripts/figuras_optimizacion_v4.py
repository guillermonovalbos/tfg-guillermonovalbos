import sys
import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from scipy.interpolate import RectBivariateSpline
from pathlib import Path
D=str(Path(__file__).resolve().parents[1]/'04_analisis'/'tablas_csv')+'/'; O=(sys.argv[1] if len(sys.argv)>1 else str(Path(__file__).resolve().parents[1]/'figuras_generadas'/'figuras'))+'/'
sys.path.insert(0,str(Path(__file__).resolve().parent)); import estilo_figuras as E
E.aplicar()
coma=E.COMA
def fmt(ax):
    ax.xaxis.set_major_formatter(coma); ax.yaxis.set_major_formatter(coma)
CAT=['#2a78d6','#eb6834','#1baf7a','#eda100','#e87ba4']
TXT='#52514e'
Mref=0.0310241; CL=0.3713
clab=lambda cs: cs.clabel(fmt=lambda v:('%g'%round(v,2)).replace('.',','),fontsize=10,inline=True)

# ---------- Mapa 1 ----------
m1=pd.read_csv(D+'mapa1_v3_CLfijo.csv')
G=np.sort(m1.gc.unique()); S=np.sort(m1.sc.unique())
P=lambda c: m1.pivot(index='sc',columns='gc',values=c).loc[S,G].values
fig,ax=plt.subplots(figsize=(8.5,5))
cf=ax.contourf(G,S,P('LoD_i'),levels=np.arange(26,48,2),cmap='Blues')
cb=fig.colorbar(cf,ax=ax); cb.set_label(r'$L/D_i$'); cb.ax.yaxis.set_major_formatter(coma)
cs=ax.contour(G,S,P('CMy'),levels=[0],colors='k',linewidths=2)
sens=pd.read_csv(D+'sensibilidad_gap_v3.csv')
ax.plot(sens.gc,sens.s,'k',lw=0)  # misma linea, ya dibujada
ax.annotate(r'$C_{M_y}=0$',xy=(6.5,3.6),xytext=(6.6,4.6),fontsize=12,arrowprops=dict(arrowstyle='->',color='k'))
ax.plot([2.0],[3.96],marker='o',ms=9,mfc='white',mec='k',mew=2)
ax.annotate('Punto elegido\n'+r'$g/c=2$, $s/c=3{,}96$',xy=(2.0,3.96),xytext=(2.4,5.2),fontsize=11,arrowprops=dict(arrowstyle='->',color='k'))
ax.set_xlabel(r'$g/c$'); ax.set_ylabel(r'$s/c$'); ax.grid(False); fmt(ax)
fig.tight_layout(); fig.savefig(O+'opt_mapa1_LDi.png',dpi=300); plt.close(fig)

# ---------- Sensibilidad ----------
fig,axs=plt.subplots(3,1,figsize=(8,8.5),sharex=True)
axs[0].plot(sens.gc,sens.LDi,'-o',color=CAT[0],lw=2,ms=5); axs[0].set_ylabel(r'$L/D_i$')
axs[1].plot(sens.gc,sens.sens,'-o',color=CAT[0],lw=2,ms=5); axs[1].set_ylabel(r'$\Delta(L/D_i)/\Delta(g/c)$')
axs[2].plot(sens.gc,sens.SM,'-o',color=CAT[0],lw=2,ms=5); axs[2].set_ylabel(r'$SM$ [%]'); axs[2].axhline(10,color=TXT,ls=':',lw=1.2)
axs[2].text(7.9,10.6,r'$SM=10\,\%$',ha='right',color=TXT,fontsize=11)
for a in axs:
    a.axvline(2.0,color='k',ls='--',lw=1.2); fmt(a)
axs[0].text(2.1,axs[0].get_ylim()[0]+1,r'$g/c=2$',fontsize=11)
axs[2].set_xlabel(r'$g/c$')
fig.tight_layout(); fig.savefig(O+'opt_sensibilidad_gap.png',dpi=300); plt.close(fig)

# ---------- Mapa 2 ----------
m=pd.read_csv(D+'mapa2_v4_g2_s3c96_completo.csv'); m['ratio']=m.CL2_propio/m.CL1_propio
L=np.sort(m.lambdaS.unique()); R=np.sort(m.RLambda.unique())
sp=lambda c: RectBivariateSpline(L,R,m.pivot(index='lambdaS',columns='RLambda',values=c).loc[L,R].values)
lf=np.linspace(L[0],L[-1],400); rf=np.linspace(R[0],R[-1],400)
Z={c:sp(c)(lf,rf).T for c in ['LoD_i','Mflec_ala1','Mflec_ala2','ratio']}
fig,ax=plt.subplots(figsize=(8.5,5.5))
cf=ax.contourf(lf,rf,Z['LoD_i'],levels=[25,30,35,40,45,50,60,70,80,90,100,110],cmap='Blues')
cb=fig.colorbar(cf,ax=ax); cb.set_label(r'$L/D_i$'); cb.ax.yaxis.set_major_formatter(coma)
ok=(Z['Mflec_ala1']<=Mref)&(Z['Mflec_ala2']<=Mref)&(Z['ratio']<=1)
ax.contourf(lf,rf,(~ok).astype(float),levels=[0.5,1.5],colors='none',hatches=['//'])
ax.contour(lf,rf,Z['Mflec_ala1']/Mref,levels=[1],colors='k',linewidths=2,linestyles='-')
ax.contour(lf,rf,Z['Mflec_ala2']/Mref,levels=[1],colors='k',linewidths=2,linestyles='--')
ax.contour(lf,rf,Z['ratio'],levels=[1],colors='k',linewidths=2,linestyles=':')
ax.plot([0.778],[1.907],marker='o',ms=9,mfc='white',mec='k',mew=2)
ax.text(1.2,0.78,r'$M_{f,1}=M_{f,\mathrm{ref}}$',fontsize=12,bbox=dict(fc='white',ec='none',alpha=.8))
ax.text(0.62,2.45,r'$M_{f,2}=M_{f,\mathrm{ref}}$',fontsize=12,bbox=dict(fc='white',ec='none',alpha=.8))
ax.text(1.45,2.3,r'$C_{L,2}^{*}/C_{L,1}^{*}=1$',fontsize=12,bbox=dict(fc='white',ec='none',alpha=.8))
ax.annotate('Óptimo',xy=(0.778,1.907),xytext=(0.95,1.35),fontsize=12,arrowprops=dict(arrowstyle='->',color='k'),bbox=dict(fc='white',ec='none',alpha=.8))
ax.set_xlabel(r'$\lambda_S$'); ax.set_ylabel(r'$R_\Lambda$'); ax.grid(False); fmt(ax)
fig.tight_layout(); fig.savefig(O+'opt_mapa2_LDi.png',dpi=300); plt.close(fig)

# ---------- Mapa 3: CMy vs s/c ----------
r=pd.read_csv(D+'mapa3_v4_g2_l0c78_R1c9_completo.csv')
fig,ax=plt.subplots(figsize=(8,5))
for k,(d,g) in enumerate(r.groupby('decalage')):
    g=g.sort_values('sc'); lab=r'$\Delta i='+('%g'%d).replace('.','{,}')+r'^\circ$'
    ax.plot(g.sc,g.CMy,'-o',color=CAT[k],lw=2,ms=5,label=lab)
ax.axhline(0,color='k',lw=1.2)
ax.set_xlabel(r'$s/c$'); ax.set_ylabel(r'$C_{M_y}$ en $C_L=0{,}3713$'); ax.legend(frameon=False,ncol=1,loc='upper right'); fmt(ax)
fig.tight_layout(); fig.savefig(O+'opt_mapa3_CMy.png',dpi=300); plt.close(fig)

# ---------- Mapa 3: equilibrado ----------
t=pd.read_csv(D+'mapa3_v4_equilibrado.csv')
fig,axs=plt.subplots(2,2,figsize=(10,7.5),sharex=True)
spec=[('LoD_i',r'$L/D_i$',None),('SM',r'$SM$ [%]',10),('ratio',r'$C_{L,2}^{*}/C_{L,1}^{*}$',1),('Mf1',r'$M_{f,1}/M_{f,\mathrm{ref}}$',1)]
for a,(c,yl,ref) in zip(axs.flat,spec):
    y=t[c]*100 if c=='SM' else t[c]
    a.plot(t.decalage,y,'-o',color=CAT[0],lw=2,ms=6)
    if ref is not None: a.axhline(ref,color=TXT,ls=':',lw=1.2)
    a.axvline(0.2,color='k',ls='--',lw=1.2); a.set_ylabel(yl); fmt(a)
for a in axs[1]: a.set_xlabel(r'$\Delta i$ [$^\circ$]')
fig.tight_layout(); fig.savefig(O+'opt_mapa3_equilibrado.png',dpi=300); plt.close(fig)
print('ok')
