"""Independent reduced models of morphological stability, imbibition and stack load."""
import numpy as np
from scipy.optimize import brentq
from scipy.constants import physical_constants
F = physical_constants["Faraday constant"][0]


def centres(width, n):
    return width * (np.arange(n) + .5) / n


def growth(p):
    # Steady primary current approximation, a moving mean plane and one Fourier mode.
    J, kappa = p["current_A_m2"], p["conductivity_S_m"]
    q = 2*np.pi / (p["wavelength_um"]*1e-6)
    vol = p["vol_cm3_mol"]*1e-6
    v = vol*J/F
    a0, L = p["height_nm"]*1e-9, p["gap_um"]*1e-6
    ratio = 1 - kappa*p["gamma_J_m2"]*vol*q*q/(F*J)
    # integrating coth over the changing planar gap, without large exp(qL)
    def log_sinh(z):
        return z + np.log(-np.expm1(-2*z)) - np.log(2)
    def log_amplitude(t):
        return np.log(a0) + ratio*(log_sinh(q*L)-log_sinh(q*(L-v*t)))
    def limit(t):
        return log_amplitude(t) - np.log(.1*min(L-v*t, 1/q))

    if limit(0) >= 0:
        raise ValueError("初始起伏超出线性扰动范围，需满足 q·a₀ 和 a₀/L 均小于 0.1")
    requested = p["seconds"]
    end = min(requested, .9*L/v)
    if limit(end) >= 0:
        end = brentq(limit, 0, end, xtol=1.e-14)
    t = np.linspace(0, end, 101)
    gap = L-v*t
    amp = np.exp(log_amplitude(t))
    x = centres(p["wavelength_um"], 96)
    h = amp[:, None]*np.cos(q*x[None, :]*1e-6)
    j = J*(1+ratio*q*h/np.tanh(q*gap[:, None]))
    limits = ["仅线性单模扰动。未计浓差、反应动力学、塑性和断裂，无法推断实际枝晶或穿刺时间。"]
    if end < requested:
        limits.append("达到小扰动上限或剩余间隙仅 10%，已提前终止。")
    return dict(x=x, y=t, xlabel="横向位置 (μm)", ylabel="时间 (s)",
                fields={"相对平均面的起伏 (nm)": h*1e9, "线性电流密度 (A/m²)": j},
                series={"时间 (s)": t, "起伏振幅 (nm)": amp*1e9, "平均沉积 (μm)": v*t*1e6},
                metrics={"模拟终点 (s)": end, "振幅倍率": amp[-1]/a0,
                         "初始增长率 (1/s)": v*q*ratio/np.tanh(q*L),
                         "终点振幅 (nm)": amp[-1]*1e9},
                checks={"平均电流守恒": bool(np.allclose(j.mean(1), J, rtol=1e-10, atol=1e-12)),
                        "电流扰动幅度小于均值的 20%": bool(np.max(np.abs(j/J-1)) < .2),
                        "线性近似内": bool(np.max(amp*np.maximum(q, 1/gap)) <= .100001)},
                limits=limits)


def wetting_columns(p):
    # Equal-area independent columns with a common porosity and different throat radii.
    nx, ny = p["nx"], p["ny"]
    L = p["length_mm"]*1e-3
    x = centres(p["width_mm"], nx)
    y = centres(p["length_mm"], ny)
    r = p["radius_nm"]*1e-9*(1+p["modulation"]*np.cos(2*np.pi*x/p["width_mm"]))
    cosine = np.cos(np.deg2rad(p["angle_deg"])) if p["angle_deg"] != 90 else 0.
    dp = p["pressure_kPa"]*1000 + 2*p["gamma_mN_m"]*1e-3*cosine/r
    c = r*r*np.maximum(dp, 0)/(4*p["resistance_factor"]*p["viscosity_mPas"]*1e-3)
    t = np.linspace(0, p["seconds"], 101)
    return x,y,r,c,t,L


def wetting(p):
    x,y,r,c,t,L = wetting_columns(p)
    ny = p["ny"]
    front = np.minimum(np.sqrt(t[:, None]*c[None, :]), L)
    # Exact cut-cell average for a sharp meniscus.
    def fill(u):
        return np.clip(u[None, :]*ny/L-np.arange(ny)[:, None], 0, 1)
    ids = np.arange(0, len(t), 5)
    frames = np.asarray([fill(front[i]) for i in ids])
    saturation = front.mean(axis=1)/L
    return dict(x=x, y=y, xlabel="横向位置 (mm)", ylabel="距进液面 (mm)",
                fields={"液相饱和度": frames[-1], "毛细管等效半径 (nm)": np.tile(r*1e9, (ny, 1))},
                frames={"label": "液相饱和度", "times": t[ids].tolist(), "values": frames},
                series={"时间 (s)": t, "平均前沿 (mm)": front.mean(1)*1000,
                        "平均饱和度 (%)": saturation*100,
                        "单位入口面积吸液量 (μL/cm²)": 1e5*p["porosity"]*front.mean(1)},
                metrics={"终点饱和度 (%)": 100*saturation[-1],
                         "最短前沿 (mm)": front[-1].min()*1000,
                         "已贯通列 (%)": 100*np.mean(front[-1] >= L),
                         "未启动列 (%)": 100*np.mean(c == 0)},
                checks={"吸液量与面积积分一致": bool(np.allclose(frames.mean((1, 2)), saturation[ids])),
                        "前沿单调": bool((np.diff(front, axis=0) >= 0).all())},
                limits=["Washburn 独立毛细管束，阻力因子为额外水力阻力比。忽略横向交换、气体滞留、重力和惯性。"])


def pressure(p):
    # Rigid plates / unilateral parallel springs. The rigid stack displacement
    # adjusts at every RK stage to preserve the imposed mean force.
    nx, ny = p["nx"], p["ny"]
    x, y = centres(p["width_mm"], nx), centres(p["length_mm"], ny)
    rough = (p["relief_um"]*np.cos(2*np.pi*x[None,:]/p["width_mm"])
             *np.cos(2*np.pi*y[:,None]/p["length_mm"]))
    d, E, eps, pressure = p["thickness_um"], p["modulus_MPa"], p["porosity"], p["pressure_MPa"]
    current = p["current_A_m2"]
    speed = p["vol_cm3_mol"]/F  # μm/s per A/m², monovalent
    def state(h):
        z = rough+h
        target = pressure*d/E
        lo, hi = -z.max(), target-z.min()+1.e-10
        a = brentq(lambda b: np.maximum(b+z, 0).mean()-target, lo, hi, xtol=2.e-14)
        strain = np.maximum(0, a+z)/d
        if strain.max() >= min(.3, eps*.95):
            raise ValueError("局部压缩超过线性范围或接近闭孔，需核对预紧力、模量和形貌。")
        sigma = E*strain
        porosity = (eps-strain)/(1-strain)
        Rsep = (1-strain)*d*1e-6/(p["conductivity_S_m"]*porosity**p["bruggeman"])
        Rint = p["r0_ohm_cm2"]*1e-4/(1+sigma/p["pstar_MPa"])
        G = np.where(strain > 1e-12, 1/(Rsep+Rint), 0.)
        j = current*G/G.mean()
        return j, sigma, porosity

    def integrate(n, record):
        dt = p["seconds"]/n
        h = np.zeros_like(rough)
        series, frames, times = [], [], []
        for i in range(n+1):
            j, sigma, porosity = state(h)
            if record and (i % max(1, n//20) == 0 or i == n):
                frames.append(h.copy())
                times.append(dt*i)
            if record:
                series.append([dt*i, sigma.max(), h.mean(), j.std()/current*100,
                               np.abs(sigma.mean()/pressure-1), np.abs(j.mean()/current-1)])
            if i == n:
                break
            # Explicit midpoint. Repeat independently at half dt for a defect estimate.
            jmid = state(h+dt*speed*j/2)[0]
            h = h+dt*speed*jmid
        return h, j, sigma, porosity, np.asarray(series).T, frames, times

    n = p["steps"]
    coarse = integrate(n, False)[0]
    h, j, sigma, porosity, s, frames, times = integrate(2*n, True)
    dt_error = np.max(np.abs(h-coarse))/h.mean()
    return dict(x=x, y=y, xlabel="横向位置 (mm)", ylabel="纵向位置 (mm)",
                fields={"沉积增厚 (μm)": h, "接触压力 (MPa)": sigma, "孔隙率": porosity,
                        "电流密度 (A/m²)": j},
                frames={"label": "沉积增厚 (μm)", "times": times, "values": np.asarray(frames)},
                series={"时间 (s)": s[0], "峰值压力 (MPa)": s[1],
                        "平均沉积 (μm)": s[2], "电流变异系数 (%)": s[3]},
                metrics={"峰值压力 (MPa)": sigma.max(), "平均沉积 (μm)": h.mean(),
                         "电流变异系数 (%)": s[3,-1], "无接触面积 (%)": 100*np.mean(j == 0),
                         "半步厚度差/均值 (%)": dt_error*100},
                checks={"面力平衡": bool(s[4].max() < 1e-8), "电流守恒": bool(s[5].max() < 1e-10),
                        "沉积物料平衡": bool(abs(h.mean()/(speed*current*p["seconds"])-1) < 1e-9),
                        "半步厚度差不足均值的 1%": bool(dt_error < .01)},
                limits=["刚压板、独立弹簧柱和单价金属致密沉积。无接触列设为不导通，接触阻抗规律需标定。",
                        "力与电流每步反馈，未解横向应力、蠕变、界面断裂或盐浓度。"])


MODELS = {
    "growth": dict(title="沉积微扰稳定性", scope="小振幅线性模型，不能预测穿刺。", solve=growth,
        params=dict(current_A_m2=["沉积电流密度","A/m²",10.,.01,500],
                    wavelength_um=["起伏波长","μm",8.,.1,1000],
                    height_nm=["初始振幅","nm",10.,.001,1000],
                    gap_um=["初始极间距","μm",20.,.1,1000],
                    conductivity_S_m=["均匀电导率","S/m",.1,.0001,10],
                    gamma_J_m2=["界面能","J/m²",.2,0.,10],
                    vol_cm3_mol=["单价金属摩尔体积","cm³/mol",13.,1.,100],
                    seconds=["沉积时长","s",1200.,.01,1e5])),
    "wetting": dict(title="毛细浸润与局部缺液", scope="平行管束的前沿和体积，忽略困气。", solve=wetting,
        params=dict(width_mm=["横向尺寸","mm",25.,.001,500], length_mm=["浸润路径","mm",12.,.001,500],
                    radius_nm=["平均等效半径","nm",150.,1.,1e5], modulation=["半径相对起伏","1",.6,0.,.98],
                    gamma_mN_m=["液体表面张力","mN/m",25.,.01,200],
                    angle_deg=["接触角","°",35.,0.,180],
                    pressure_kPa=["外加压差","kPa",0.,-100.,1000],
                    viscosity_mPas=["动力黏度","mPa·s",2.,.01,1000],
                    resistance_factor=["水力阻力因子","1",2.,1.,1000],
                    porosity=["孔隙率","1",.45,.01,1.],
                    seconds=["浸润时间","s",300.,1e-6,1e6],
                    nx=["横向网格","1",80,8,180],ny=["纵向网格","1",64,8,180])),
    "pressure": dict(title="预紧力与沉积反馈", scope="恒载压缩柱模型，仅适用小应变。", solve=pressure,
        params=dict(width_mm=["横向尺寸","mm",30.,.1,1000], length_mm=["纵向尺寸","mm",25.,.1,1000],
                    relief_um=["初始表面起伏振幅","μm",.2,0.,10.],
                    thickness_um=["隔膜厚度","μm",18.,1.,200],
                    modulus_MPa=["等效压缩模量","MPa",35.,.01,1e4],
                    pressure_MPa=["平均预紧力/面积","MPa",.8,.001,100],
                    conductivity_S_m=["电解液电导率","S/m",.8,.001,10],
                    porosity=["初始孔隙率","1",.45,.01,.95],
                    bruggeman=["传输幂指数","1",1.5,.1,5.],
                    r0_ohm_cm2=["零压接触面阻","Ω·cm²",1.,0.,1e4],
                    pstar_MPa=["接触压力特征值","MPa",1.,.001,100],
                    current_A_m2=["沉积电流密度","A/m²",10.,.001,200],
                    vol_cm3_mol=["单价金属摩尔体积","cm³/mol",13.,1.,100],
                    seconds=["沉积时长","s",600.,.01,1e5],
                    steps=["粗网格时间步数","1",40,10,300],
                    nx=["横向网格","1",48,8,128],ny=["纵向网格","1",40,8,128]))
}
