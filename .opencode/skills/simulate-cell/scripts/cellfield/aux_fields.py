"""Finite volume sheet electrothermics, a screened Poisson MMS and Cahn–Hilliard."""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.fft import dctn, idctn, dstn, idstn, rfft2, irfft2


def _insulating(n):
    a = np.ones(n-1)
    return sparse.diags((-a, np.r_[1., np.full(n-2,2.), 1.], -a), (-1,0,1), format="csr")


def thermal(p):
    # Cell-centred rectangular grid. Only top tab is grounded. Resistive
    # edge losses belong half to each cell, boundary loss to its sole cell.
    nx, ny = p["nx"], p["ny"]
    dx, dy = p["width_mm"]*1e-3/nx, p["length_mm"]*1e-3/ny
    x = dx*(np.arange(nx)+.5)
    y = dy*(np.arange(ny)+.5)
    tab_lo = (p["tab_center_mm"]-.5*p["tab_width_mm"])*1e-3
    tab_hi = tab_lo+p["tab_width_mm"]*1e-3
    if tab_lo < -1e-12 or tab_hi > nx*dx+1e-12 or p["tab_width_mm"]*1e-3 < 2*dx-1e-12:
        raise ValueError("极耳应位于上边界内，且宽度至少覆盖两格。请调整宽度、中心或网格。")
    overlap = np.clip(np.minimum(x+dx/2, tab_hi)-np.maximum(x-dx/2, tab_lo), 0., dx)
    sheet = p["sigma_MS_m"]*p["foil_um"]
    gx, gy = sheet*dy/dx, sheet*dx/dy
    gtab = 2*sheet*overlap/dy
    A = (gx*sparse.kron(sparse.eye(ny),_insulating(nx),format="csr")+
         gy*sparse.kron(_insulating(ny), sparse.eye(nx),format="csr")+
         sparse.diags(np.r_[np.zeros(nx*(ny-1)), gtab], format="csr"))
    I = p["current_A"]
    b = np.full(nx*ny, I/(nx*ny))
    phi = spsolve(A, b).reshape(ny,nx)
    tab_current = gtab*phi[-1]
    px = gx*np.diff(phi,axis=1)**2
    py = gy*np.diff(phi,axis=0)**2
    P = np.zeros_like(phi)
    P[:,1:] += .5*px
    P[:,:-1] += .5*px
    P[1:] += .5*py
    P[:-1] += .5*py
    P[-1] += gtab*phi[-1]**2

    # Sheet heat balance with two convecting faces and insulated edges.
    # DCT-II diagonalizes the finite-volume insulated Laplacian exactly.
    q = P/(dx*dy) + p["background_W_m2"]
    qs = dctn(q,type=2,norm="ortho")
    h = p["cell_mm"]*1e-3
    capacity = h*p["heat_capacity_MJ_m3K"]*1e6
    conv = 2*p["h_W_m2K"]
    k2 = ((2/dx*np.sin(np.pi*np.arange(nx)/(2*nx)))**2 +
          (2/dy*np.sin(np.pi*np.arange(ny)[:,None]/(2*ny)))**2)
    decay = (conv + p["k_W_mK"]*h*k2)/capacity
    t = np.linspace(0,p["seconds"],41)
    def temperature(ti):
        g = np.full_like(decay,ti)
        np.divide(-np.expm1(-ti*decay),decay,where=decay>0,out=g)
        return idctn(qs*g/capacity,type=2,norm="ortho")
    rise = np.array([temperature(ti) for ti in t])
    temp = p["ambient_C"] + rise
    exact_mean = q.mean()*(-np.expm1(-conv*t/capacity)/conv if conv > 0 else t/capacity)
    return dict(x=x*1000,y=y*1000,xlabel="横向位置 (mm)",ylabel="距底边 (mm)",
                fields={"温度 (°C)":temp[-1],"相对极耳电势 (mV)":phi*1e3,"集流体焦耳热 (W/m²)":P/(dx*dy)},
                frames={"label":"温度 (°C)","times":t[::2].tolist(),"values":temp[::2]},
                series={"时间 (s)":t,"最高温度 (°C)":temp.max((1,2)),
                        "平均温度 (°C)":temp.mean((1,2)),"最低温度 (°C)":temp.min((1,2))},
                metrics={"峰值温升 (K)":rise[-1].max(),"终点温差 (K)":np.ptp(rise[-1]),
                         "集流体焦耳热 (W)": P.sum(),"最大压降 (mV)":phi.max()*1000,
                         "导出总电流 (A)":tab_current.sum()},
                checks={"极耳电流守恒":bool(abs(tab_current.sum()/I-1)<1e-8),
                        "电功与焦耳热一致":bool(abs(P.sum()/np.dot(b,phi.ravel())-1)<1e-8),
                        "平均温升符合积分热平衡":bool(np.allclose(rise.mean((1,2)),exact_mean,rtol=1e-8,atol=1e-10))},
                limits=["单片集流体均匀注流。面内热扩散板仅受箔材焦耳热和指定面热源驱动，无温度反向反馈。",
                        "未含极耳接触电阻、层间温差、反应或热失控。极耳边缘局部峰值需单独做网格研究。"])


def poisson(p):
    # Manufactured modes for -ax u_xx - ay u_yy + b u = f, u=0 on the boundary.
    nx,ny = p["nx"], p["ny"]
    x, y = p["lx"]*np.arange(1,nx+1)/(nx+1), p["ly"]*np.arange(1,ny+1)/(ny+1)
    dx,dy = x[0], y[0]
    ax,ay,b = p["ax"],p["ay"],p["reaction"]
    f = np.zeros((ny,nx))
    exact = np.zeros_like(f)
    for m,n,amplitude in [(1,1,p["f11"]),(2,1,p["f21"]),(1,3,p["f13"])]:
        kx,ky=m*np.pi/p["lx"],n*np.pi/p["ly"]
        part = amplitude*np.sin(kx*x)*np.sin(ky*y[:,None])
        f += part
        exact += part/(b+ax*kx*kx+ay*ky*ky)
    kx = 2/dx*np.sin(np.pi*np.arange(1,nx+1)/(2*(nx+1)))
    ky = 2/dy*np.sin(np.pi*np.arange(1,ny+1)/(2*(ny+1)))
    u = idstn(dstn(f, type=1, norm="ortho")/(b+ax*kx**2+ay*ky[:,None]**2), type=1, norm="ortho")
    err = np.abs(u-exact)
    norm = np.linalg.norm(exact)
    rel = np.linalg.norm(err)/norm if norm else 0.
    k = (ny-1)//2
    residual = (b*u -ax*np.diff(np.pad(u,((0,0),(1,1))),n=2,axis=1)/dx**2
                -ay*np.diff(np.pad(u,((1,1),(0,0))),n=2,axis=0)/dy**2 - f)
    resid = np.max(abs(residual))/max(np.max(abs(f)),1.e-16)
    return dict(x=x,y=y,xlabel="x (归一化)",ylabel="y (归一化)",
                fields={"数值场":u,"理论场":exact,"绝对误差":err,"源项":f},
                series={"横向坐标":x,"近中线数值解":u[k],"近中线解析解":exact[k]},
                metrics={"相对二范数误差 (%)":100*rel,"归一化残差":resid, "剖面位置 y":y[k]},
                checks={"方程残差":bool(resid < 1.e-8),"二范数误差小于 1%":bool(rel<.01)},
                limits=["无量纲、矩形域、齐次 Dirichlet 边界。支持三个正弦源项叠加，未开放任意方程执行。"])


def phase(p):
    # NIST PFHub benchmark 1a. Periodic finite differences diagonalized by FFT.
    # Flux mobility and energy parameters are fixed by the benchmark.
    n, steps, dt = p["n"],p["steps"],p["dt"]
    h = 200/n
    x = (np.arange(n)+.5)*h
    X,Y = np.meshgrid(x,x)
    c = .5+.01*(np.cos(.105*X)*np.cos(.11*Y)
               +(np.cos(.13*X)*np.cos(.087*Y))**2
               +np.cos(.025*X-.15*Y)*np.cos(.07*X-.02*Y))
    alpha, beta, rho, kappa, M, S = .3,.7,5.,2.,5.,1.
    eig = (2*np.sin(np.pi*np.arange(n)/n)/h)**2
    k2 = eig[None,:n//2+1]+eig[:,None]
    denom = 1+dt*M*k2*(kappa*k2+S)
    def measure(u):
        grad2 = (np.roll(u,1,axis=1)-u)**2+(np.roll(u,1,axis=0)-u)**2
        return float(np.sum(h*h*rho*(u-alpha)**2*(u-beta)**2+.5*kappa*grad2))
    t = dt*np.arange(steps+1)
    energy, avg = [measure(c)], [c.mean()]
    for _ in range(steps):
        df = 2*rho*(c-alpha)*(c-beta)*(2*c-alpha-beta)
        c = irfft2((rfft2(c)-dt*M*k2*rfft2(df-S*c))/denom,s=(n,n))
        if not np.all(np.isfinite(c)) or c.min() < 0 or c.max() > 1:
            raise ValueError("相场超出物理范围，需细化网格或缩短步长。")
        energy.append(measure(c))
        avg.append(c.mean())
    drift = float(np.max(np.abs(np.asarray(avg)-avg[0])))
    return dict(x=x,y=x,xlabel="x (基准单位)",ylabel="y (基准单位)",
                fields={"溶质分数":c},
                series={"时间 (基准单位)":t,"离散自由能":np.asarray(energy),"平均溶质分数":np.asarray(avg)},
                metrics={"初始自由能":energy[0],"终点自由能":energy[-1],"最大平均分数偏移":drift,
                         "终点对比度":np.ptp(c),"界面网格数估计":4.47/h},
                checks={"总溶质量守恒":bool(drift<1.e-9),
                        "离散自由能不升":bool(np.max(np.diff(energy))<=1.e-9),
                        "界面至少跨两格":bool(4.47/h >= 2.)},
                limits=["NIST PFHub 1a 周期方域相分离。时间和空间取基准单位，未与外部求解结果做逐点对标。",
                        "该模型未涉及电沉积。界面仅跨两格时需继续加密后才可用于定量比较。"])


MODELS = {
    "thermal":dict(title="极耳电流与软包温升",scope="二维薄片导电与热扩散，单向耦合。",solve=thermal,
                   params=dict(width_mm=["宽度","mm",100.,1.,2000.],length_mm=["长度","mm",140.,1.,2000.],
                               tab_center_mm=["极耳中心距左边","mm",25.,0.,2000.],tab_width_mm=["极耳宽度","mm",20.,.01,2000.],
                               foil_um=["箔厚","μm",15.,1.,500.],sigma_MS_m=["导电率","MS/m",35.,.01,100.],
                               current_A=["单箔总电流","A",5.,.001,1000.],cell_mm=["热板厚度","mm",2.,.01,100.],
                               heat_capacity_MJ_m3K=["体积热容","MJ/(m³·K)",2.5,.1,10.],
                               k_W_mK=["面内导热率","W/(m·K)",15.,.01,800.],h_W_m2K=["每面换热系数","W/(m²·K)",10.,0.,1e4],
                               background_W_m2=["额外面热源","W/m²",25.,0.,1e5],ambient_C=["环境及初温","°C",25.,-100.,200.],
                               seconds=["持续时间","s",300.,.01,1e5],nx=["横向网格","1",60,8,180],ny=["纵向网格","1",84,8,180])),
    "poisson":dict(title="各向异性反应扩散",scope="二维稳态屏蔽泊松方程与解析解。",solve=poisson,
                   params=dict(lx=["宽度","1",1.,.01,100.],ly=["长度","1",1.,.01,100.],
                               ax=["x 扩散系数","1",1.,.001,100.],ay=["y 扩散系数","1",2.,.001,100.],
                               reaction=["一阶反应系数","1",.5,0.,100.],
                               f11=["源项振幅 (1,1)","1",1.,-100.,100.],
                               f21=["源项振幅 (2,1)","1",.5,-100.,100.],
                               f13=["源项振幅 (1,3)","1",-.25,-100.,100.],
                               nx=["x 内节点数","1",63,6,240],ny=["y 内节点数","1",63,6,240])),
    "phase":dict(title="周期相场分解",scope="PFHub 1a 守恒相场方程，基准单位。",solve=phase,
                 params=dict(n=["每边网格数","1",128,48,256],dt=["时间步长","基准单位",.2,.001,1.],
                             steps=["迭代步数","1",300,2,1600]))
}
