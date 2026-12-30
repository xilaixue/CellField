"""Moving, single-valued metal interface on a fitted P1 mesh with quasi-static transport."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from .separator import F,R,PARAMS,kinetics
def solve(p):
    n,nl,N=p['nx'],p['nl'],p['steps']
    if n*n*nl*N>12500000:raise ValueError('动态网格规模超限，先分级细化。')
    W=p['width']*1e-6
    dx=W/n
    x=np.linspace(0,W,n+1)
    w=np.ones(n+1);w[0]=w[-1]=.5
    kinks=['1']+(['c'] if p['dc'] else [])+['2']
    thickness=np.array([p['d'+a] for a in kinks])*1e-6
    H=thickness[0]
    yref=np.r_[0,np.repeat(thickness/nl,nl).cumsum()]
    yc=.5*(yref[:-1]+yref[1:])
    X,Y=np.meshgrid(x,yref)
    ids=np.arange(X.size).reshape(X.shape)
    low=ids[:-1,:-1].ravel()
    right=low+1;up=low+n+1;corner=up+1
    # Average the two admissible triangle diagonals to avoid directional bias.
    tri=np.vstack([np.c_[low,right,corner],np.c_[low,corner,up],np.c_[low,right,up],np.c_[right,corner,up]])
    ex=X.ravel()[tri]
    rows=np.repeat(tri,3,axis=1).ravel()
    cols=np.tile(tri,(1,3)).ravel()
    qs=len(x)
    eps0=np.repeat([p['e'+a] for a in kinks],nl)[:,None]*np.ones((1,n))
    eps0[:nl]*=1-p['deficit']*np.exp(-.5*((x[:-1]+.5*dx-W*p['center'])/(p['sigma']*1e-6))**2)
    tau=np.repeat([p['tau'+a] for a in kinks],nl)[:,None]
    J=p['current']*10
    T0=p['temp']+273.15
    Jmol=(1-p['tplus'])/F
    c0=p['salt']*1000
    dt=p['duration']/N
    vm=p['vm']*1e-6
    err=np.zeros(5)
    def avg(a):return float(w@a/n)
    def stage(h,t):
        if not (h.min()>=0 and h.max()<.3*H):raise ValueError('移动界面不再适合小压缩模型，请复核沉积量。')
        if abs(t-T0)>20:raise ValueError('集总温变超出本例适用范围。')
        # All lower-layer solid volume is retained as the metal interface rises.
        ym=Y+np.maximum(1-Y/H,0)*h
        eps=eps0.copy()
        eps[:nl]=1-(1-eps0[:nl])/(1-(h[1:]+h[:-1])/(2*H))
        if eps.min()<.005:raise ValueError('压缩导致孔闭合，停止演化。')
        amp=np.exp(p['ea']*1000/R*(1/T0-1/t))
        ke=p['kappa']*eps*amp/tau
        ey=ym.ravel()[tri]
        jac=(ex[:,1]-ex[:,0])*(ey[:,2]-ey[:,0])-(ex[:,2]-ex[:,0])*(ey[:,1]-ey[:,0])
        if jac.min()<=0:raise ValueError('移动网格出现反转。')
        B=np.stack([np.roll(ey,-1,1)-np.roll(ey,-2,1),np.roll(ex,-2,1)-np.roll(ex,-1,1)],axis=1)/jac[:,None,None]
        sigma=np.tile(ke.ravel(),4)
        local=(B.transpose(0,2,1)@B)*(jac*sigma*.25)[:,None,None]
        A=coo_matrix((local.ravel(),(rows,cols)),shape=(X.size,X.size)).tocsc()
        rhs=np.zeros((X.size-qs,qs))
        rhs[:qs]=np.diag(dx*w)
        G=splu(A[:-qs,:-qs]).solve(rhs)
        Z=G[:qs]
        # D_eff and conductivity are exactly proportional for this chosen constitutive law.
        rd=Jmol*p['kappa']/p['diff']
        normalizer=np.hypot(1,np.diff(h)/dx)
        area=(np.r_[normalizer,0.]+np.r_[0.,normalizer])/(2*w)
        pressure=p['preload']+p['stiff']*h*1e6
        j,U,cs,eta,er=kinetics(Z,Z*rd,np.full(qs,c0),J,p,t,pressure,np.full(qs,J),area=area,weights=w)
        if j.min()<0:raise ValueError('出现反向电流，需要剥离模型。')
        v=np.r_[G@j,np.zeros(qs)]
        salt=c0-rd*v
        if salt.min()<=0:raise ValueError('准稳态盐耗尽，请检查是否越过传质极限。')
        rate=vm/F*j
        Q=avg(j*(v[:qs]+eta+j*p['film']*1e-4/area))
        Tdot=(Q-p['htc']*(t-T0))/p['heatcap']
        current=A@v
        flux=current[:-qs].copy();flux[:qs]-=dx*w*j
        solid=np.sum((1-eps)*.5*(np.diff(ym,axis=0)[:,1:]+np.diff(ym,axis=0)[:,:-1]))
        start=np.sum((1-eps0)*np.diff(yref)[:,None])
        e=[abs(current[-qs:].sum()/(W*J)+1),np.max(abs(flux))/(dx*J),
           abs(solid/start-1),er,abs(avg(j)/J-1)]
        err[:]=np.maximum(err,e)
        return rate,Tdot,(j,U,cs,pressure,v,salt,ym,eps,ke,B,sigma,area,Q)
    h=np.zeros(qs)
    T=T0
    fv=[];times=[];hist=[];energy=0.
    for i in range(N+1):
        a,b,state=stage(h,T)
        j,U,cs,pressure,v,salt,ym,eps,ke,B,sigma,area,Q=state
        t=i*dt
        hist.append([t,h.max()*1e6,T-273.15,cs.min()/1000,U*1e3])
        if i%max(1,(N+29)//30)==0 or i==N:
            fv.append(ym*1e6);times.append(t)
        if i==N:break
        a2,b2,s2=stage(h+dt*a,T+dt*b)
        energy+=dt*.5*((Q-p['htc']*(T-T0))+(s2[-1]-p['htc']*(T+dt*b-T0)))
        h+=dt*.5*(a+a2);T+=dt*.5*(b+b2)
    jvert=-(B[:,1]*v[tri]).sum(1)*sigma/10
    flux=jvert.reshape(4,*eps.shape).mean(0)
    def cell(a):
        u=a.reshape(X.shape)
        return (u[:-1,:-1]+u[1:,:-1]+u[:-1,1:]+u[1:,1:])/4
    hm=avg(h);cv=np.sqrt(avg((h-hm)**2))/hm*100
    balance=dict(zip(['全域电流误差','节点电流残差','近层与其余层固相体积误差','BV 残差 (V)','恒流约束误差'],err))
    balance['平均体积误差']=abs(hm*F/(J*vm*p['duration'])-1)
    balance['热量积分误差']=abs(p['heatcap']*(T-T0)-energy)/max(1.,abs(energy))
    ratio=np.max((vm*j/F)*H/(p['diff']*eps[:nl].min()/p['tau1']))
    checks={k:bool(z<1e-7) for k,z in balance.items()}
    checks.update({'小压缩范围':bool(h.max()/H<=.1),'界面斜率上限':bool(np.max(np.abs(np.diff(h)/dx))<.2),
        '界面移动相对扩散缓慢':bool(ratio<.01),'横向解析度':bool(not p['deficit'] or dx*1e6<=.5*p['sigma'])})
    return dict(x=(x[:-1]+.5*dx)*1e6,y=yc*1e6,xedges=x*1e6,yedges=yref*1e6,xlabel='横向 x (µm)',ylabel='初始参考坐标 y (µm)',
        physical_y=cell(ym.ravel())*1e6,geometry={'x_um':x*1e6,'times_s':np.array(times),'node_y_um':np.array(fv)},
        fields={'朝向金属的电流密度 (mA/cm²)':flux,'盐浓度 (mol/L)':cell(salt)/1000,'孔隙率 (1)':eps,
            '网格位移 (µm)':cell((ym-Y).ravel())*1e6,'电导率 (S/m)':ke},
        frames={'label':'网格位移 (µm)','times':times,'values':np.array([cell((frame-1e6*Y).ravel()) for frame in fv])},
        metrics={'沉积厚度 CV (%)':cv,'峰均电流比 (1)':j.max()/J,'平均等效厚度 (µm)':hm*1e6,'最低界面盐浓度 (mol/L)':cs.min()/1000,
                 '端电压降 (mV)':U*1000,'等效温升 (K)':T-T0,'近层最大压缩 (%)':100*h.max()/H},
        series={'横向 x (µm)':x*1e6,'金属界面高度 (µm)':h*1e6,'法向电流密度 (mA/cm²)':j/area/10,'界面盐浓度 (mol/L)':cs/1000,'局部压力 (MPa)':pressure},
        history=dict(zip(['时间 (s)','最高界面 (µm)','温度 (°C)','最低界面盐浓度 (mol/L)','电压降 (mV)'],np.array(hist).T)),
        residuals=balance,checks=checks,
        limits=['假设金属表面连续且致密。每步随表面重建贴体三角网格，压缩近层，夹层、远层和储液端位置固定。','传输为准稳态，不含启动瞬态、流体对流、枝化、断裂或穿刺。场图用参考坐标，物理纵坐标由 physical_y 与 geometry 提供。'])
params={k:v.copy() for k,v in PARAMS.items() if k!='comp'}
params['nx'][4]=100;params['nl'][4]=20;params['steps'][4]=400
MODELS={'moving':dict(title='移动界面与近层压缩',scope='贴体有限元 · 沉积推动网格，孔隙、压力与温度反馈电流。准稳态近似。',params=params,solve=solve)}

