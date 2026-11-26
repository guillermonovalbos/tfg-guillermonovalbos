import sys, numpy as np, pandas as pd
from pathlib import Path
B=str(Path(__file__).resolve().parents[1]/'02_resultados_vspaero'/'barridos_v2'/'barrido_decalage')
SREF,CREF,CLO=0.52,0.20,0.3713
def polar(p):
    d=pd.read_csv(p,sep=r'\s+',skiprows=2,header=0); d['alpha']=d.AoA+2; return d
def lod(p):
    L=Path(p).read_text().split('\n'); blocks={}; a=None; rows=[]
    for l in L:
        s=l.strip()
        if s.startswith('AoA_'):
            if a is not None: blocks[a]=pd.DataFrame(rows,columns=['comp','y','dA','Cl','Cdi'])
            a=float(s.split()[1]); rows=[]
        p=l.split()
        if len(p)>20 and p[0].isdigit():
            try: rows.append([int(p[1]),float(p[4]),float(p[9]),float(p[11]),float(p[18])])
            except: pass
    blocks[a]=pd.DataFrame(rows,columns=['comp','y','dA','Cl','Cdi'])
    out=[]
    for a,d in blocks.items():
        r={'AoA':a}
        for c in (1,2):
            q=d[d.comp==c]; r[f'CL{c}']=(q.Cl*q.dA).sum()/SREF; r[f'CDi{c}']=(q.Cdi*q.dA).sum()/SREF
        out.append(r)
    return pd.DataFrame(out).sort_values('AoA')
res=[];curves={}
for s in ['n3','n2','n1','0','1','2','3']:
    P=polar(f'{B}/decalage_{s}/decalage_{s}.polar'); W=lod(f'{B}/decalage_{s}/decalage_{s}.lod')
    M=P.merge(W,on='AoA'); curves[s]=M
    lin=M[(M.alpha>=0)&(M.alpha<=8)]
    CLa=np.polyfit(np.radians(lin.alpha),lin.CLtot,1)[0]
    Cma=np.polyfit(np.radians(lin.alpha),lin.CMytot,1)[0]
    k=np.polyfit(lin.CLtot**2,lin.CDi,1)[0]
    # CL fixed
    i=np.searchsorted(M.CLtot.values,CLO); a_,b_=M.iloc[i-1],M.iloc[i]; t=(CLO-a_.CLtot)/(b_.CLtot-a_.CLtot)
    f=lambda c:a_[c]+t*(b_[c]-a_[c])
    dCm=(b_.CMytot-a_.CMytot)/(b_.CLtot-a_.CLtot)
    res.append(dict(di=float(s.replace('n','-')),CLa=CLa,k=k,Cma=Cma,alpha=f('alpha'),CDi=f('CDi'),LDi=CLO/f('CDi'),CMy=f('CMytot'),
       CL1=f('CL1'),CL2=f('CL2'),CDi1=f('CDi1'),CDi2=f('CDi2'),dCmdCL=dCm,SM=-dCm*100,xnp=0.40-0.20*dCm,
       chk=f('CDi1')+f('CDi2'),CM0=np.polyfit(lin.CLtot,lin.CMytot,1)[1]))
R=pd.DataFrame(res); pd.set_option('display.width',250)
print(R.round(5).to_string())
print('L/D_i rel to s=3 %:', ((R.LDi/R.LDi[R.di==0].values[0]-1)*100).round(2).tolist())
print('CL1 share %', (R.CL1/0.3713*100).round(2).tolist())
R.to_csv(Path(__file__).resolve().parents[1]/'04_analisis'/'tablas_csv'/'barrido_decalage_v2_resumen_CLfijo.csv',index=False)
# alpha=4
print(pd.DataFrame([dict(di=float(s.replace('n','-')),**curves[s][curves[s].alpha==4][['CLtot','CDi','CMytot','CL1','CL2','CDi1','CDi2']].iloc[0].to_dict()) for s in curves]).round(5))
