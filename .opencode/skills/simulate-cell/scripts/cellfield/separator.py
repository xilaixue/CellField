"""Conservative cell-centred finite volumes, positive current denotes plating.
All state variables are SI except at the user interface. See references/separator.md.
"""
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu
from scipy.ndimage import map_coordinates

F=96485.33212
R=8.314462618
PARAMS={
 "width":["横向宽度","µm",60.,2,5000],
 "d1":["近金属层厚度","µm",7.,0.2,300],
 "d2":["远金属层厚度","µm",9.,0.2,300],
 "dc":["夹层涂层厚度","µm",2.,0,100],
 "e1":["近层初始孔隙率","1",0.40,0.02,0.96],
 "e2":["远层初始孔隙率","1",0.55,0.02,0.96],
 "ec":["涂层初始孔隙率","1",0.62,0.02,0.96],
 "tau1":["近层传输曲折度因子","1",3.9,1,80],
 "tau2":["远层传输曲折度因子","1",2.5,1,80],
 "tauc":["涂层传输曲折度因子","1",2.0,1,80],
 "deficit":["近层中心相对孔隙损失","1",0.45,0,0.95],
 "sigma":["高斯缺陷宽度 σ","µm",5.,0.05,1000],
 "center":["缺陷中心 x/W","1",0.48,0,1],
 "salt":["储液端盐浓度","mol/L",1.,0.01,8],
 "kappa":["体相电导率（初温）","S/m",0.925,0.0001,30],
 "diff":["盐扩散系数（初温）","m²/s",2.5e-10,1e-14,1e-7],
 "tplus":["阳离子迁移数","1",0.35,0,0.99],
 "temp":["初温与环境温度","°C",25.,-70,120],
 "i0":["参考交换电流密度","mA/cm²",5.,0.0001,500],
 "film":["界面膜面积比阻","Ω·cm²",1.,0,500],
 "current":["平均沉积电流密度","mA/cm²",2.,0.001,100],
 "duration":["持续时间","s",60.,0.001,86400],
 "vm":["一价金属摩尔体积","cm³/mol",13.0,1,100],
 "stiff":["局部弹簧刚度","MPa/µm",0.6,0,100],
 "preload":["均匀初始预紧力","MPa",0.2,0,50],
 "comp":["增压致孔隙损失系数","1/MPa",0.035,0,1],
 "ea":["传输与交换电流表观活化能","kJ/mol",15.,0,150],
 "heatcap":["面热容","J/(m²·K)",300.,1,1e6],
 "htc":["换热系数","W/(m²·K)",12.,0,1e5],
 "nx":["横向网格数","格",36,6,160],
 "nl":["每层纵向网格数","格",6,2,40],
 "steps":["时间步数","步",24,1,1000],
}
def mesh(p, porosity=None):
    nx,n=p['nx'],p['nl']
    dx=p['width']*1e-6/nx
    x=(np.arange(nx)+.5)*dx
    layers=['1']+(['c'] if p['dc']>0 else [])+['2']
    spans=np.array([p['d'+a] for a in layers])*1e-6
    dy=np.repeat(spans/n,n)
    y=dy.cumsum()-dy*.5
    def stack(key):
        return np.repeat([p[key+a] for a in layers],n)[:,None]*np.ones((1,nx))
    eps,tau=stack('e'),stack('tau')
    if porosity is None:
        eps[:n]*=1-p['deficit']*np.exp(-.5*((x-x.mean()*2*p['center'])/(p['sigma']*1e-6))**2)
    else:
        if p['deficit']!=0:
            raise ValueError('导入局部孔隙率时需将 deficit 明确设为 0，避免叠加虚拟缺陷。')
        v=np.asarray(porosity,float)
        if v.ndim!=2 or min(v.shape)<2 or not (np.isfinite(v).all() and v.min()>0 and v.max()<1):
            raise ValueError('输入必须是均匀化局部孔隙率，严格介于 0 与 1，不能直接使用二值掩膜。')
        # row 0 is the reservoir. Query cell centres in the mapped reference rectangle.
        a,b=np.meshgrid((1-y/sum(dy))*len(v)-.5,x/(dx*nx)*v.shape[1]-.5,indexing='ij')
        eps=map_coordinates(v,[a,b],order=1,mode='nearest')
    return x,y,dx,dy,eps,tau

def operator(k,dx,dy):
    """Interior graph Laplacian. Conductances per metre out of plane."""
    ids=np.arange(k.size).reshape(k.shape)
    a=np.r_[ids[:,:-1].ravel(),ids[:-1].ravel()]
    b=np.r_[ids[:,1:].ravel(),ids[1:].ravel()]
    half=.5*dy[:,None]/k
    gx=2*dy[:,None]/(dx*(1/k[:,1:]+1/k[:,:-1]))
    gy=dx/(half[1:]+half[:-1])
    g=np.r_[gx.ravel(),gy.ravel()]
    A=coo_matrix((np.r_[g,g,-g,-g],(np.r_[a,b,a,b],np.r_[a,b,b,a])),(k.size,k.size)).tocsc()
    return A,half,gx,gy

def response(k,dx,dy,storage=None,old=None,c0=0):
    """Reduce linear transport to a dense boundary response via block elimination."""
    ny,nx=k.shape
    L,h,gx,gy=operator(k,dx,dy)
    gt=dx/h[-1]
    d=np.zeros_like(k) if storage is None else storage.copy()
    d[-1]+=gt
    A=L+diags(d.ravel(),format='csc')
    fac=splu(A)
    B=np.zeros((k.size,nx))
    B[:nx]=np.eye(nx)*dx
    X=fac.solve(B)
    Z=X[:nx]+np.diag(h[0])
    if old is not None:
        rhs=old.copy()
        rhs[-1]+=gt*c0
        base=fac.solve(rhs.ravel())
    else:
        base=np.zeros(k.size)
    return Z,X,base,gt,gx,gy,A

def kinetics(z,rd,cs_free,jbar,p,T,pressure,j_guess,area=1.,weights=None):
    """Damped, analytic Jacobian. Recover uniform unknown reservoir voltage."""
    n=len(cs_free)
    beta=2*R*T/F
    a=1-p['tplus']
    c0=p['salt']*1000
    w=np.ones(n) if weights is None else weights
    j00=area*p['i0']*10*np.exp(p['ea']*1000/R*(1/(273.15+p['temp'])-1/T))
    work=p['vm']*1e-6*(pressure-p['preload'])*1e6/F
    r=p['film']*1e-4/area
    def fun(j):
        c=cs_free-rd@j
        if c.min()<=0: return None
        f=j/(2*j00*np.sqrt(c/c0))
        v=z@j+beta*(np.arcsinh(f)-a*np.log(c/c0))+r*j+work
        return v,c,f
    j=j_guess.copy()
    if fun(j) is None:
        j=np.full(n,jbar)
    if fun(j) is None:
        raise ValueError('试探界面浓度非正。检查电流、传输参数或减小时间步，禁止外推。')
    for it in range(32):
        v,c,f=fun(j)
        err=v-v.mean()
        norm=np.max(abs(err))
        if norm<2e-11:
            return j,v.mean(),c,beta*np.arcsinh(f),norm
        root=np.hypot(1,f)
        jac=z+np.diag(beta/(2*j00*np.sqrt(c/c0)*root)+r)+(beta*(a+.5*f/root)/c)[:,None]*rd
        block=np.block([[jac,-np.ones((n,1))],[w[None,:],np.zeros((1,1))]])
        dj=np.linalg.solve(block,np.r_[-err,jbar*w.sum()-w@j])[:n]
        for m in range(18):
            trial=j+dj*2.**(-m)
            val=fun(trial)
            if val is not None and np.max(abs(val[0]-val[0].mean()))<norm:
                j=trial
                break
        else: raise ValueError('界面牛顿步无法降低残差，请检查单位、浓度及时间步。')
    raise ValueError('界面方程未收敛。')

def solve(p,porosity=None):
    x,y,dx,dy,e0,tau=mesh(p,porosity)
    nx=len(x)
    nt=p['steps']
    if nt*nx**2*len(y)>1.3e8: raise ValueError('超出单任务工作量限制，请分级细化。')
    T0=T=p['temp']+273.15
    J=p['current']*10
    c0=p['salt']*1000
    dt=p['duration']/nt
    vm=p['vm']*1e-6
    b=(1-p['tplus'])/F
    h=np.zeros(nx)
    j=h+J
    eold=e0
    c=e0*0+c0
    dv=dy[:,None]*dx
    error=np.zeros(6)
    hist=[]; frames=[]; times=[]
    hold=0.
    for step in range(1,nt+1):
        pressure=p['preload']+p['stiff']*h*1e6
        eps=e0-p['comp']*(pressure-p['preload'])[None,:]
        if eps.min()<=0.005 or eps.max()>=1:
            raise ValueError('孔隙率超出小变形模型范围，请减小沉积量或核对接触参数。')
        eff=eps/tau*np.exp(p['ea']*1000/R*(1/T0-1/T))
        ke=eff*p['kappa']
        De=eff*p['diff']
        Z,X,_,gt,gx,gy,A=response(ke,dx,dy)
        zc,Xc,free,gc,_,_,Ac=response(De,dx,dy,eps*dv/dt,c*eold*dv/dt,c0)
        j,U,cs,eta,err=kinetics(Z,zc*b,free[:nx],J,p,T,pressure,j)
        if j.min() < 0: raise ValueError('出现局部剥离，超出单向沉积模型。')
        drop=(X@j).reshape(eps.shape)
        v=U-drop
        new=(free-Xc@(b*j)).reshape(eps.shape)
        if min(cs.min(),new.min())<=0: raise ValueError('盐耗尽，超出适用范围。')
        # Boundary fluxes and local equation residual, not normalized colour values.
        topi=gt*drop[-1]
        topc=gc*(c0-new[-1])
        storage=((eps*new-eold*c)*dv).sum()/dt
        local=(A@drop.ravel()).reshape(eps.shape)
        local[0]-=dx*j
        sr=(Ac@new.ravel()).reshape(eps.shape)-c*eold*dv/dt
        sr[-1]-=gc*c0
        sr[0]+=dx*b*j
        ji=J*nx*dx
        oldT=T
        # Equivalent Joule dissipation of reduced electrolyte network + film and BV.
        q=float(np.mean(j*(Z@j+eta+j*p['film']*1e-4)))
        T=(T+dt*(q+p['htc']*T0)/p['heatcap'])/(1+dt*p['htc']/p['heatcap'])
        if abs(T-T0)>20: raise ValueError('温变超过 20 K，集中温度模型需复核。')
        h=h+vm*j*dt/F
        if (e0-(p['comp']*p['stiff']*h*1e6)[None,:]).min()<=0.005:
            raise ValueError('终态孔隙率越界，请检查接触参数。')
        error=np.maximum(error,[
            abs(topi.sum()-ji)/ji,abs(topc.sum()-b*dx*j.sum()-storage)/(b*ji),
            np.abs(local).max()/(J*dx),np.abs(sr).max()/(b*J*dx),
            abs((T-oldT)*p['heatcap']/dt+p['htc']*(T-T0)-q)/max(q,1.),err])
        # Return the end-of-step transport field at the lagged mechanical state.
        jy=np.vstack([j,gy*(v[1:]-v[:-1])/dx,topi/dx])
        flux=(jy[:-1]+jy[1:])*.5/10.
        if step==1 or step%max(1,(nt+29)//30)==0 or step==nt:
            times.append(step*dt);frames.append(flux.copy())
        hist.append([step*dt,U*1000,cs.min()/1000,T-273.15,j.max()/J,h.mean()*1e6,h.std()/h.mean()*100])
        hold=oldT
        c=new;eold=eps
    field='朝向金属的电流密度 (mA/cm²)'
    m={'沉积厚度 CV (%)':float(h.std()/h.mean()*100),'峰均电流比 (1)':float(j.max()/J),
       '平均等效厚度 (µm)':float(h.mean()*1e6),'最低界面盐浓度 (mol/L)':float(cs.min()/1000),
       '端电压降 (mV)':float(U*1000),'等效温升 (K)':float(T-T0),
       '电解液耗散等效面阻 (Ω·cm²)':float(np.mean(j*(Z@j))/J**2*1e4),
       '平均沉积面容量 (mAh/cm²)':p['current']*p['duration']/3600}
    names=['电荷平衡','盐平衡','单元电流平衡','单元盐平衡','热平衡','动力学残差 (V)']
    res=dict(zip(names,error.tolist()))
    res['法拉第体积相对误差']=abs(h.mean()/(vm*J*p['duration']/F)-1)
    checks={k:bool(v<tol) for (k,v),tol in zip(res.items(),[1e-7,1e-6,1e-6,1e-5,1e-6,1e-9,1e-9])}
    checks['界面浓度为正']=bool(cs.min()>0)
    checks['横向解析度']=bool(porosity is not None or not p['deficit'] or dx*1e6<=p['sigma']*.5)
    checks['小变形假设（沉积厚度/总厚度 ≤ 10%）']=bool(h.max()<=.10*dy.sum())
    checks['孔隙变化 ≤ 20%']=bool(np.max((e0-eps)/e0)<=.20)
    if porosity is None and not p['deficit']:
        checks['平面均匀性']=bool(h.std()/h.mean()<1e-8)
    return {'x':x*1e6,'y':y*1e6,'xlabel':'横向 x (µm)','ylabel':'距金属 y (µm)',
        'xedges':np.linspace(0,p['width'],nx+1),'yedges':np.r_[0,dy.cumsum()]*1e6,
        'fields':{field:flux,'盐浓度 (mol/L)':c/1000,'电解液电势 (mV)':(v+(2*R*hold/F)*(1-p['tplus'])*np.log(c/c0))*1000,
        '有效孔隙率 (1)':eps,'有效电导率 (S/m)':ke},
        'metrics':m,'checks':checks,'residuals':res,
        'series':{'横向 x (µm)':x*1e6,'等效沉积厚度 (µm)':h*1e6,'界面电流密度 (mA/cm²)':j/10,
            '界面盐浓度 (mol/L)':cs/1000,'终态局部压力 (MPa)':p['preload']+p['stiff']*h*1e6},
        'history':dict(zip(['时间 (s)','电压降 (mV)','最低界面盐浓度 (mol/L)','温度 (°C)','峰均电流比 (1)','平均厚度 (µm)','厚度 CV (%)'],np.array(hist).T)),
        'frames':{'times':times,'values':np.array(frames),'label':field},
        'limits':['等效致密金属厚度由法拉第定律换算，不代表 SEM 实际膜厚或密度。','金属端为 y = 0，另一端是定浓度等势储液边界。左右绝缘。','增压改变孔隙，固定网格上温度和压力滞后一时间步。无枝晶尖端、界面拓扑或机械穿刺判据。']+
        (['已用显式二维局部孔隙图覆盖各层初始孔隙率。'] if porosity is not None else [])}

MODELS={'separator':dict(title='双层隔膜与金属沉积',scope='二维有限体积 · 盐扩散、离子导电、界面反应、孔隙与集总温度反馈。不能推断穿刺或循环寿命。',params=PARAMS,solve=solve)}

