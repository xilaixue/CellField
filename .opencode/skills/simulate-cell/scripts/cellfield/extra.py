"""Independent screening models for three-dimensional transport, crossover and reaction heat."""
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import cg
from scipy.integrate import solve_ivp
def voxel(p,mask=None):
    nx,ny,nz=[p['n'+d] for d in 'xyz']
    shape=nz,ny,nx
    dz,dy,dx=(p[a]*1e-6/n for a,n in zip(('height','depth','width'),shape))
    z,y,x=((np.arange(n)+.5)*d*1e6 for n,d in zip(shape,(dz,dy,dx)))
    Z,Y,X=np.meshgrid(z,y,x,indexing='ij')
    if mask is None:
        sph=(X-x.mean())**2+(Y-y.mean())**2+(Z-z.mean())**2<=p['radius']**2
    else:sph=np.logical_not(np.asarray(mask,bool))
    k=np.where(sph,p['inclusion'],p['matrix'])
    N=k.size;idx=np.arange(N).reshape(shape)
    r=[];c=[];data=[]
    for axis,d in enumerate((dz,dy,dx)):
        low=np.take(idx,range(shape[axis]-1),axis=axis).ravel()
        high=np.take(idx,range(1,shape[axis]),axis=axis).ravel()
        g=2*dx*dy*dz/(d*d*(1/k.ravel()[low]+1/k.ravel()[high]))
        r.extend([low,low,high,high]);c.extend([low,high,low,high]);data.extend([g,-g,-g,g])
    A=coo_matrix((np.concatenate(data),(np.concatenate(r),np.concatenate(c))),shape=(N,N)).tocsr()
    b=np.zeros(shape)
    edge=b.copy()
    edge[[0,-1]]=2*k[[0,-1]]*dx*dy/dz
    V=p['voltage']*.001
    b[-1]=V*edge[-1]
    A=A+diags(edge.ravel())
    v,flag=cg(A,b.ravel(),M=diags(1/A.diagonal()),rtol=1e-11,maxiter=3500)
    if flag:raise ValueError('三维电导迭代未收敛，请核查相间电导比及体素分辨率。')
    v=v.reshape(shape)
    j=np.concatenate([2*k[:1]*v[:1]/dz,2*np.diff(v,axis=0)/(dz*(1/k[:-1]+1/k[1:])),2*k[-1:]*(V-v[-1:])/dz])
    jj=(j[1:]+j[:-1])/2
    K=j[0].mean()*nz*dz/V
    uniform=bool(np.all(k==k.flat[0]))
    chk={'电流连续':bool(np.max(np.abs(j.mean((1,2))/j[0].mean()-1))<2e-6),'电势最大值原理':bool(-1e-8*V<=v.min()<=v.max()<=1.00000001*V)}
    if uniform:chk['均匀体解析解']=bool(abs(K/k.flat[0]-1)<1e-7)
    if mask is None and p['radius']>0:chk['球直径至少跨四格']=bool(p['radius']>=2e6*max(dx,dy,dz))
    fields={'轴向电流密度 (A/m²)':jj,'电势 (mV)':v*1000,'电导率 (S/m)':k}
    return dict(x=x,y=y,xlabel='x (µm)',ylabel='y (µm)',volume={'fields':fields,'z':z,'zlabel':'z (µm)'},
        fields={k:a[nz//2] for k,a in fields.items()},series={'z (µm)':z,'截面均势 (mV)':v.mean((1,2))*1000,'截面平均电流密度 (A/m²)':jj.mean((1,2))},
        metrics={'有效电导率 (S/m)':K,'面阻 (Ω·cm²)':nz*dz/K*1e4,'第二相体积分数 (%)':sph.mean()*100,'电流峰均比':jj.max()/j[0].mean()},checks=chk,
        limits=['电极两面等势、侧壁绝缘，二相电导率均需大于零。含低电导相时须做对比度敏感性分析。','序列按 z、y、x 排列。二维图为中间截面，完整体场见 volume 与 VTU。'])
def crossover(p):
    n=p['n']; dx=p['length']*1e-6/n
    D=p['D'];k=p['capture'];dt=p['duration']/p['steps']
    rate=1/(1/k+dx/2/D)
    diag=np.full(n,2*D/dx);diag[0]-=D/dx;diag[-1]+=rate-D/dx
    from scipy.sparse.linalg import factorized
    op=factorized(diags([np.full(n-1,-D/dx),diag+dx/dt,np.full(n-1,-D/dx)],[-1,0,1],format='csc'))
    a=np.zeros(n);cap=0.;out=[];t=dt*np.arange(1,p['steps']+1);dist=(np.arange(n)+.5)*dx*1e6
    for _ in t:
        b=dx/dt*a;b[0]+=p['flux'];a=op(b)
        cap+=rate*a[-1]*dt;out.append((a.copy(),cap))
    C=np.array([v[0] for v in out]);Q=np.array([v[1] for v in out])
    err=np.max(abs(Q+dx*C.sum(1)-p['flux']*t))/(t[-1]*p['flux'])
    return dict(x=dist,y=t,xlabel='沿隔膜厚度 (µm)',ylabel='时间 (s)',fields={'溶出物浓度 (mol/m³)':C},
        series={'时间 (s)':t,'捕获通量 (mol/m²/s)':rate*C[:,-1],'累计捕获 (mol/m²)':Q},
        metrics={'末态捕获比例 (%)':100*Q[-1]/(p['flux']*t[-1]),'累计捕获 (mol/m²)':Q[-1],'域内存量 (mol/m²)':dx*C[-1].sum(),'质量误差':err},
        checks={'溶出量守恒':bool(err<1e-7),'非负性':bool(C.min()>=0)},
        limits=['恒定释放通量与线性捕获。浓度按总体积计，D 为表观系数。忽略迁移、络合、价态和溶出反馈。'])
def heat_release(p):
    n=p['cells']; Q=p['heat']; C=p['C']; H=p['h'];G=p['G'];T0=p['ambient']+273.15
    a=np.r_[np.zeros(n),np.full(n,T0),0.]
    a[n]+=p['rise']
    def ode(t,u):
        alpha=u[:n];temp=u[n:2*n]
        rate=p['k_ref']*np.exp(p['Ea']*1000/8.314462618*(1/298.15-1/temp))*(1-alpha)
        d=G*np.diff(temp)
        return np.r_[rate,(Q*rate-H*(temp-T0)+np.r_[d,0]-np.r_[0,d])/C,H*(temp-T0).sum()]
    t=np.linspace(0,p['duration'],301)
    s=solve_ivp(ode,[0,t[-1]],a,method='BDF',t_eval=t,rtol=2e-8,atol=1e-10)
    if not s.success:raise ValueError('热网络积分失败，请检查动力学与适用范围。')
    alpha=s.y[:n];T=s.y[n:2*n]
    err=np.max(abs(C*(T-T0).sum(0)-C*p['rise']+s.y[-1]-Q*alpha.sum(0)))/max(Q*n,1)
    gas=alpha.sum(0)*p['gas']
    return dict(x=np.arange(1,n+1),y=t,xlabel='热节点编号',ylabel='时间 (s)',fields={'节点温度 (°C)':T.T-273.15,'反应进度 (1)':alpha.T},
        series={'时间 (s)':t,'峰温 (°C)':T.max(0)-273.15,'总产气 (mmol)':gas,'累计放热 (J)':alpha.sum(0)*Q},
        metrics={'峰温 (°C)':T.max()-273.15,'末节点最高温度 (°C)':T[-1].max()-273.15,'累计放热 (J)':Q*alpha[:,-1].sum(),'总产气 (mmol)':gas[-1]},
        checks={'能量平衡':bool(err<1e-6),'转化率范围':bool(alpha.min()>-1e-6 and alpha.max()<1+1e-6)},
        limits=['假设各节点单步反应放热和定产气系数。无隔膜熔化、泄压、相变、内短或火焰，不能用于判定热失控、安全等级或操作边界。'])
MODELS={
 'voxel':dict(title='三维双相电导',scope='体素有限体积 · 双相体或已分割的三维孔结构。',solve=voxel,params={
 'width':['x 宽度','µm',24.,.1,1000],'depth':['y 深度','µm',24.,.1,1000],'height':['z 厚度','µm',18.,.1,1000],'matrix':['基相电导率','S/m',.9,1e-8,500],
 'inclusion':['第二相电导率','S/m',.01,1e-8,500],'radius':['球形夹杂半径','µm',5.,0,500],'voltage':['外加电压','mV',5.,.01,1000],
 **{'n'+lab:[lab+' 方向网格','格',n,4,50] for lab,n in zip('xyz',(24,24,18))}}),
 'crossover':dict(title='正负极串扰与捕获',scope='一维扩散 · 恒通量溶出与表面捕获。',solve=crossover,params={
 'length':['迁移距离','µm',20.,1.,1e4],'D':['表观扩散系数','m²/s',1e-12,1e-18,1e-6],'flux':['入口摩尔通量','mol/(m²·s)',1e-9,1e-18,.1],
 'capture':['表面捕获速度系数','m/s',1e-7,1e-14,1.],'duration':['时长','s',3600.,.01,1e8],'n':['空间网格','格',50,4,300],'steps':['时间步数','步',200,3,2000]}),
 'reaction':dict(title='多节点放热与产气',scope='集总热网络 · 单步动力学与相邻节点导热。不能评估安全等级。',solve=heat_release,params={
 'cells':['相邻节点数','个',5,2,24],'heat':['单节点反应总热','J',90.,.1,1e5],'C':['节点热容','J/K',30.,.1,1e5],'h':['环境热导','W/K',.05,0,500.],
 'G':['相邻节点热导','W/K',.2,0,500.],'ambient':['环境温度','°C',25.,-60,120],'rise':['首节点初温差','K',12.,0,100],
 'k_ref':['25 °C 速率常数','1/s',.001,1e-12,1.],'Ea':['活化能','kJ/mol',25.,0,200.],'gas':['单节点完全反应气量','mmol',.1,0,1000.],'duration':['时长','s',900.,.01,1e6]})}

