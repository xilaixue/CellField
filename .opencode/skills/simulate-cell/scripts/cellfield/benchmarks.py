"""Independent test cases and steady linear heat conduction."""
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve, cg
from .separator import operator,solve,PARAMS,F

def heat(p):
    # Cell values, Dirichlet bottom, insulated left, Robin right and top.
    nx,ny=p['nx'],p['ny']
    dx=p['width']/nx
    dy=p['height']/ny
    k=p['k']
    x=dx*(np.arange(nx)+.5)
    y=dy*(np.arange(ny)+.5)
    a,_,_,_=operator(np.full((ny,nx),float(k)),dx,np.full(ny,dy))
    b=np.zeros((ny,nx))
    d=np.zeros_like(b)
    g_bottom=2*k*dx/dy
    g_top=dx/(dy/(2*k)+1/p['htop']) if p['htop'] else 0
    g_right=dy/(dx/(2*k)+1/p['hright']) if p['hright'] else 0
    b[0]+=g_bottom*p['base']
    d[0]+=g_bottom
    b[-1]+=g_top*p['air']
    d[-1]+=g_top
    b[:,-1]+=g_right*p['air']
    d[:,-1]+=g_right
    A=a+diags(d.ravel(),format='csc')
    T=spsolve(A,b.ravel()).reshape(ny,nx)
    wall=(T[:,-1]+p['air']*p['hright']*dx/(2*k))/(1+p['hright']*dx/(2*k))
    probe=p['probe']*p['height']
    if not y[0]<=probe<=y[-1]:
        raise ValueError('探针需落在最外两个单元中心之间。')
    val=np.interp(probe,y,wall)
    q_in=g_bottom*(p['base']-T[0]).sum()
    q_out=g_top*(T[-1]-p['air']).sum()+g_right*(T[:,-1]-p['air']).sum()
    err=abs(q_in-q_out)/max(1.,abs(q_in))
    return dict(x=x,y=y,xlabel='x (m)',ylabel='y (m)',fields={'温度 (°C)':T},
       series={'y (m)':y,'右壁温度 (°C)':wall},metrics={'探针温度 (°C)':val,'基底热流 (W/m)':q_in,
       '散热 (W/m)':q_out,'热平衡归一化误差':err},checks={'全局热量平衡':bool(err<1e-8),
       '最大值原理':bool(T.max()<=max(p['air'],p['base'])+1e-7 and T.min()>=min(p['air'],p['base'])-1e-7)},
       limits=['稳态常系数导热。默认参数复现 NAFEMS 公开工况，右边界探针对流半单元修正后线性插值。'])

HEAT={'width':['水平宽度','m',.6,.001,100],'height':['纵向高度','m',1.,.001,100],
'k':['热导率','W/(m·K)',52.,.001,2000],'base':['底部恒温','°C',100.,-273,3000],
'air':['环境温度','°C',0.,-273,3000],'hright':['右侧换热','W/(m²·K)',750.,0,1e6],
'htop':['顶部换热','W/(m²·K)',750.,0,1e6],'probe':['右壁探针 y/H','1',.2,.001,.999],
'nx':['横向网格','格',120,5,360],'ny':['纵向网格','格',200,5,480]}
MODELS={'conduction':dict(title='二维导热与对流',scope='稳态矩形域 · NAFEMS 公开算例。左绝热、底部恒温、顶部与右侧为对流。',params=HEAT,solve=heat)}

def series_reference(n=100):
    """Separation of variables. Robin x roots lambda*tan(lambda*W) = H/K."""
    from scipy.optimize import brentq
    h=750/52
    w,H,y=.6,1.,.2
    total=0.
    for i in range(n):
        u=brentq(lambda a:a*np.tan(a)-h*w,i*np.pi,(i+.5)*np.pi-1.e-9,xtol=1.e-14)
        k=u/w
        coeff=np.sin(u)/u/(.5+np.sin(2*u)/(4*u))
        z=(k-h)/(k+h)
        factor=np.exp(-k*y)*(1+z*np.exp(-2*k*(H-y)))/(1+z*np.exp(-2*k*H))
        total+=100*coeff*np.cos(u)*factor
    return float(total)

def verify():
    p={k:v[2] for k,v in HEAT.items()}
    T=[]
    for n in (30,60,120,240):
        a=heat(dict(p,nx=n,ny=5*n//3)); T.append(float(a['metrics']['探针温度 (°C)']))
    ref=18.25
    comsol=18.265
    # Second algorithm for electrochemical 2D Laplacian: preconditioned CG vs direct reduction.
    from .separator import mesh,response
    test={k:v[2] for k,v in PARAMS.items()}
    x,y,dx,dy,e,t=mesh(test)
    Z,X,_,_,_,_,A=response(test['kappa']*e/t,dx,dy)
    b=np.zeros(e.size); b[:len(x)]=dx*(2+np.cos(np.arange(len(x))))
    independent,flag=cg(A,b,rtol=1e-12,atol=0,M=diags(1/A.diagonal()),maxiter=5000)
    err=np.linalg.norm(independent-(X@(b[:len(x)]/dx)))/np.linalg.norm(independent)
    # Uniform solution with constant coefficients, finite-volume salt gradient after a long hold.
    u=test|dict(deficit=0.,comp=0.,stiff=0.,ea=0.,steps=24,duration=120.)
    base=solve(u)
    path=sum(u['d'+a]*1e-6*u['tau'+a]/u['e'+a] for a in ('1','c','2'))
    r=path/u['kappa']*1e4
    c=u['salt']-(1-u['tplus'])*u['current']*10*path/(F*u['diff']*1000)
    calc=base['metrics']
    er=abs(calc['电解液耗散等效面阻 (Ω·cm²)']/r-1)
    ec=abs(calc['最低界面盐浓度 (mol/L)']/c-1)
    # Real printed measurement-derived pairs. Does not fit them.
    records=[('Celgard 2500',.55,2.5,4.5,.3),('Celgard 2325',.39,4.1,10.,.6)]
    pairs=[dict(sample=name,calculated=tau/eps,published=nm,sd=sd,within_sd=abs(tau/eps-nm)<=sd) for name,eps,tau,nm,sd in records]
    return dict(thermal={'series_C':series_reference(),'series_50_100_delta_K':abs(series_reference(50)-series_reference()),'error_to_series_K':abs(T[-1]-series_reference()),'mesh_nx':[30,60,120,240],'probe_C':T,'NAFEMS_C':ref,'COMSOL_C':comsol,'difference_to_COMSOL_K':abs(T[-1]-comsol),
        'source':'https://doc.comsol.com/6.4/doc/com.comsol.help.models.mph.heat_convection_2d/heat_convection_2d.html'},
        planar={'analytical_R_ohm_cm2':r,'relative_error_R':er,'analytical_salt_mol_L':c,'relative_error_c':ec,'cv_percent':calc['沉积厚度 CV (%)']},
        conductivity={'relative_L2_CG_vs_LU':err,'note':'相同离散算子的线性求解器交叉核对，非独立物理验证'},
        material={'pairs':pairs,'source':'https://doi.org/10.1149/2.1141607jes','note':'已发表量之间的舍入一致性检查，非独立预测'},
        checks={'分离变量解析级数 ±0.001 K':abs(T[-1]-series_reference())<.001,'NAFEMS ±0.03 K':abs(T[-1]-ref)<.03,'公开 COMSOL ±0.01 K':abs(T[-1]-comsol)<.01,'加密后变化 <0.003 K':abs(T[-1]-T[-2])<.003,
        '二维均匀双层+涂层串联面阻':er<1e-8,'浓差解析极限':ec<1e-7,'横向均匀性':calc['沉积厚度 CV (%)']<1e-7,
        'CG 与 LU':flag==0 and err<1e-8,'两组公开 MacMullin 数换算':all(i['within_sd'] for i in pairs),**base['checks']})

