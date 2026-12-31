"""Electroanalytical forward models. No parameter inference at load or solve time."""
from functools import lru_cache
import numpy as np
from scipy.constants import physical_constants, R
from scipy.optimize import brentq
from scipy.special import expit
from scipy.signal import fftconvolve
F = physical_constants["Faraday constant"][0]


def eis(p):
    if p["fmin_Hz"] >= p["fmax_Hz"]:
        raise ValueError("最低频率必须小于最高频率。")
    f = np.geomspace(p["fmin_Hz"], p["fmax_Hz"], p["points"])
    iw = 2j*np.pi*f
    z = np.sqrt(iw*p["tau_s"])
    zw = p["rd_ohm"]*np.tanh(z)/z
    zf = p["rct_ohm"] + zw
    zpar = zf/(1+iw*p["cdl_mF"]*1e-3*zf)
    Z = p["rs_ohm"] + zpar
    current = zpar/zf + zpar*iw*p["cdl_mF"]*1e-3
    k = int(np.argmax(-Z.imag))
    metrics = {"直流极限 (Ω)": p["rs_ohm"]+p["rct_ohm"]+p["rd_ohm"],
               "高频极限 (Ω)": p["rs_ohm"], "窗内负虚部最大值对应频率 (Hz)": f[k]}
    checks = {"被动阻抗": bool((Z.real >= p["rs_ohm"]-1e-12).all() and (Z.imag <= 1e-12).all()),
              "支路电流平衡": bool(np.max(np.abs(current-1)) < 1e-9)}
    notes = ["小信号线性模型。Zim_ohm 拟合列使用 Im(Z)，Nyquist 纵轴使用 −Im(Z)。第 10 章采用阳极正号，不能把伏安法换号规则直接套到阻抗上。"]
    if k in (0, len(f)-1):
        notes.append("最大值落在频率边界。该频点不能视为已解析的弧顶，需扩展频窗。")
    else:
        metrics["窗内虚部峰频率 (Hz)"] = f[k]
    if p["rd_ohm"] == 0:
        radius = p["rct_ohm"]/2
        # Compute the circle around zero series resistance to avoid cancellation.
        checks["无扩散半圆恒等式"] = bool(np.max(abs(abs(zpar-radius)-radius)) <= 1e-9*radius)
        metrics["理想单弧理论峰频率 (Hz)"] = 1/(2*np.pi*p["rct_ohm"]*p["cdl_mF"]*1e-3)
        notes.append("扩散电阻为零。仅在理想单弧条件下按 Rct 与 Cdl 计算理论峰频率。")
    else:
        notes.append("有限长度透射边界扩散在低频趋于有限实阻，与第 10 章半无限扩散的适用区间不同。全谱最大值不能直接换算电荷转移电阻。")
    return dict(series={"频率 (Hz)": f, "Z′ (Ω)": Z.real, "−Z″ (Ω)": -Z.imag,
                        "阻抗模值 (Ω)": np.abs(Z), "相角 (°)": np.angle(Z, deg=True),
                        "Im(Z) (Ω)": Z.imag}, metrics=metrics, checks=checks, limits=notes)


def cv(p):
    # Abel convolution on piecewise linear surface concentrations.
    n, v, w = p["steps"], p["scan_mV_s"]*1e-3, p["window_mV"]*1e-3
    T = 273.15+p["temperature_C"]
    thermal = R*T/F
    e = np.linspace(w, -w, n+1)
    E = np.r_[e, e[-2::-1]]
    dt = (w*2/n)/v
    ox = expit(E/thermal)
    D, c = p["diffusion_m2_s"], p["concentration_mM"]
    kernel = 2*np.diff(np.sqrt(np.arange(len(E))*dt))
    slope = np.diff(ox)/dt
    factor = F*c*np.sqrt(D/np.pi)
    j = np.r_[0., factor*fftconvolve(slope, kernel)[:2*n]]
    # Continue the pre-switch history with the surface held at its turning value.
    # The background is zeroed on the outward scan for display only. This is a
    # model decomposition, never an inferred baseline for measured data.
    tail = np.zeros_like(j)
    tail[n:] = factor*fftconvolve(slope[:n], kernel)[n-1:2*n]
    corr = j-tail
    ired = int(np.argmin(j[:n+1]))
    iox = n + int(np.argmax(j[n:]))
    ipc = -j[ired]
    expected = .4463*F*c*np.sqrt(D*v/thermal)
    err = abs(ipc/expected-1)
    metrics = {"还原峰 (mA/cm²)": .1*j[ired], "氧化峰 (mA/cm²)": .1*j[iox],
               "峰间距 (mV)": 1000*(E[iox]-E[ired]), "首峰公式偏差 (%)": 100*err,
               "还原峰电势 (V)": E[ired]+p["formal_V"], "氧化峰电势 (V)": E[iox]+p["formal_V"],
               "还原峰至换向电位差 (mV)": (E[ired]-E[n])*1000}
    order = 0 < ired < n < iox < 2*n and j[iox] > 0
    # The local resolution flag is a numerical policy, not a textbook threshold.
    checks = {"窗口半宽不低于 6 RT/F": bool(w/thermal >= 6),
              "单步电势不超过 0.1 RT/F": bool(2*w/n <= .1*thermal),
              "首峰与可逆峰值公式相差不足 1%": bool(err < .01),
              "扫描峰序正确": bool(order)}
    notes = ["一电子可逆溶液氧化还原，平面半无限扩散且两态扩散系数相同。不含吸附、电容或插层。",
             "氧化正、还原负。与 Bard 和 Faulkner 第二版第 6 章对照时取反一次。模型忽略未补偿电阻。",
             "氧化峰与峰间距取原始电流极值。正扫延续项在换向前显示为零，换向起按固定表面浓度延续正扫历史。校正只适用于本合成模型。"]
    if all(checks.values()):
        half = np.flatnonzero(-j[:ired+1] >= ipc/2)[0]
        half_E = np.interp(ipc/2, -j[half-1:half+1], E[half-1:half+1])
        metrics["还原峰至半峰电位差 (mV)"] = 1000*(half_E-E[ired])
        metrics["原始峰幅比 (1)"] = j[iox]/ipc
        metrics["校正氧化峰 (mA/cm²)"] = .1*max(corr[n:])
        metrics["校正峰幅比 (1)"] = max(corr[n:])/ipc
        # Eq. (6.5.4) uses magnitudes and is an empirical cross-check only.
        if abs(T-298.15)<1e-8 and E[ired]-E[n] >= .035:
            metrics["Nicholson 估计峰幅比 (1)"] = (j[iox]+.485*abs(j[n]))/ipc+.086
        notes.append("不能用零线原始峰幅比判定可逆性。校正峰幅比受模型对称性约束，实测另需扣除充电背景。")
    else:
        notes.append("扫描窗口、峰序或离散精度未通过，峰位仅为窗内极值，不报告诊断峰幅比。")
    return dict(series={"时间 (s)": np.arange(len(E))*dt, "电势 (V)": E+p["formal_V"],
                        "电流密度 (mA/cm²)": j*.1, "表面氧化态分数": ox,
                        "正扫延续项 (mA/cm²)": tail*.1, "扣除延续项后的电流密度 (mA/cm²)": corr*.1},
                metrics=metrics, checks=checks, limits=notes)


@lru_cache(maxsize=8)
def _roots(n):
    k = np.arange(1, n+1)
    return np.array([brentq(lambda x: x*np.cos(x)-np.sin(x), i*np.pi, (i+.5)*np.pi)
                     for i in k])


def particle(p):
    # Single active material vs an ideal Li reference. Exact constant-flux
    # eigenfunction response of a sphere, integrated over each volume shell.
    pulse = "rest_s" in p
    T, a = p["temperature_C"]+273.15, p["radius_um"]*1e-6
    factor = 1000/R*(1/T-1/298.15)
    D = p["diffusivity_25C"]*np.exp(-factor*p["ea_diff_kJ_mol"])
    j0 = p["j0_25C"]*np.exp(-factor*p["ea_reaction_kJ_mol"])
    asr = p["asr_25C"]*1e-4*np.exp(factor*p["ea_ohmic_kJ_mol"])
    J, x0, dur = p["current_A_m2"], p["x0"], p["seconds"]
    rate = J/(36000*p["capacity_mAh_cm2"])
    td = a*a/D
    flux = rate*td/3
    root = _roots(p["modes"])
    lam = root**2
    n = p["nr"]
    r = np.linspace(0, 1, n+1)
    weight = np.diff(r**3)/3
    poly = np.diff((r**5-r**3)/10)/weight
    z = np.outer(r, root)
    primitive = (np.sin(z)-z*np.cos(z))/(lam*np.sin(root))
    primitive[-1] = 0.0  # sin(μ) - μ cos(μ) = 0 by construction.
    average_modes = np.diff(primitive, axis=0)/weight[:, None]
    def step(t, shells=False):
        t = np.atleast_1d(t)
        decay = 2*np.exp(-t[:, None]*lam[None,:]/td)/lam
        if shells:
            s = t[:,None]*rate+flux*(poly-decay@average_modes.T)
        else:
            s = t*rate+flux*(.2-decay.sum(1))
        s[t == 0] = 0
        return s

    def voltage(x, j):
        ueq = (p["plateau_V"]+p["ocv_slope_V"]*(.5-x)
               + p["mixing"]*R*T/F*np.log((1-x)/x))
        eta = 2*R*T/F*np.arcsinh(j/(4*j0*np.sqrt(x*(1-x))))
        return ueq - eta - j*asr

    end = dur
    if voltage(x0, J) <= p["cutoff_V"]:
        raise ValueError("一加载即低于截止电压，请核对电流、温度和阻抗参数。")
    def margin(t):
        xs = min(x0 + step(t)[0], 1.-1e-12)
        return min(1.-1e-7-xs, voltage(xs, J)-p["cutoff_V"])
    if margin(dur) < 0:
        end = brentq(margin, 0., dur, xtol=1e-11)
        if pulse:
            raise ValueError("该脉冲内达到截止电压或表面饱和，请缩短脉冲或核对参数。")
    if end <= 1.e-9 or (end/p["samples"])*lam[-1]/td < 15:
        raise ValueError("球扩散早期模态不足，请增加 modes 或减少 samples，核对扩散系数和截止电压。")
    t = np.linspace(0, end, p["samples"]+1)
    if pulse:
        rest = np.linspace(0, p["rest_s"], p["samples"]+1)[1:]
        if rest[0]*lam[-1]/td < 15:
            raise ValueError("静置初期模态不足，请增加 modes 或减少 samples。")
        t = np.r_[t, end+rest]
    elapsed = np.maximum(0., t-end)
    j = np.where(t <= end, J, 0.)
    surface = x0 + step(t)-step(elapsed)
    x = x0 + step(t, True)-step(elapsed, True)
    avg = x@(3*weight)
    if np.min(surface) <= 0 or np.max(surface) >= 1:
        raise ValueError("表面占位超出范围，请核对参数和截止电压。")
    V = voltage(surface, j)
    limits = ["球形单颗粒相对理想锂参比，正极均一。参数化 OCV 和表观阻抗仅供验证方法，未解两相边界、负极动力学或盐传输。"]
    if end < dur:
        limits.append("触及截止电压或表面饱和，提前结束。")
    pulse_metrics = {}
    if pulse:
        x_end = surface[p["samples"]]
        # Same surface composition on both sides of the ideal current interrupt.
        jump = voltage(x_end, 0.)-voltage(x_end, J)
        pulse_metrics = {"瞬时欧姆回升 (mV)": 1000*J*asr,
                         "模型瞬时动力学回升 (mV)": 1000*(jump-J*asr),
                         "断流后瞬时电压 (V)": voltage(x_end, 0.),
                         "静置扩散回升 (mV)": 1000*(V[-1]-voltage(x_end, 0.))}
        limits.append("断流点按加载侧记录，断流后瞬时值在指标中单列。模型无双电层，电荷转移项瞬时消失。实测首个静置点还可能包含电容与扩散响应，不得全算作欧姆降。")
    return dict(x=a*1e6*(r[:-1]+r[1:])*.5, y=t, xlabel="半径 (μm)", ylabel="时间 (s)",
                fields={"球壳锂占位分数": x},
                series={"时间 (s)": t, "端电压 (V)": V, "电流密度 (A/m²)": j, "表面占位": surface,
                        "平均占位": avg, "放电面容量 (mAh/cm²)": J*np.minimum(t, end)/36000},
                metrics={"面容量 (mAh/cm²)": end*J/36000, "加载终点 (s)": end,
                         "加载最低电压 (V)": V.min(), "终点电压 (V)": V[-1], "固相扩散系数 (m²/s)": D, **pulse_metrics},
                checks={"固相物料守恒": bool(np.max(np.abs(avg-x0-rate*np.minimum(t,end))) < 1.e-8),
                        "占位分数有效": bool(x.min() > 0 and x.max() < 1),
                        "端电压满足截止约束": bool(V.min() >= p["cutoff_V"]-1e-7)},
                limits=limits)


BASE_PARTICLE = dict(
    temperature_C=["温度","°C",-20.,-50.,80],
    radius_um=["颗粒半径","μm",1.5,.01,100.],
    diffusivity_25C=["25°C 固相扩散系数","m²/s",1e-15,1e-20,1e-9],
    ea_diff_kJ_mol=["扩散活化能","kJ/mol",30.,0.,100.],
    j0_25C=["25°C 半占位几何交换电流密度","A/m²",20.,.001,1e5],
    ea_reaction_kJ_mol=["反应活化能","kJ/mol",25.,0.,100.],
    asr_25C=["25°C 欧姆面阻","Ω·cm²",10.,0.,1e4],
    ea_ohmic_kJ_mol=["欧姆电导活化能","kJ/mol",15.,0.,100.],
    capacity_mAh_cm2=["占位 0 至 1 的理论面容量","mAh/cm²",3.,.001,100.],
    x0=["初始锂占位","1",.10,.001,.99],
    plateau_V=["半占位电压","V",3.42,.01,6.],
    ocv_slope_V=["OCV 线性斜率绝对值","V",.08,0.,5.],
    mixing=["对数混合系数","1",.4,0.,10.],
    current_A_m2=["放电电流密度","A/m²",20.,.01,500.],
    cutoff_V=["放电截止电压","V",2.5,0.,6.],
    seconds=["恒流时长上限","s",4500.,.01,1e5],
    nr=["半径壳层数","1",60,5,160], modes=["本征模态数","1",160,20,800],
    samples=["每段采样间隔数","1",120,10,500])

MODELS = {
    "discharge":dict(title="LFP 对锂低温放电",scope="参数化电压与球扩散，未含两相相变。",params=BASE_PARTICLE,solve=particle),
    "gitt":dict(title="GITT 单脉冲",scope="恒流嵌锂后静置，未反演扩散系数。",
                params=dict(BASE_PARTICLE,temperature_C=["温度","°C",25.,-50.,80.],
                            seconds=["脉冲时长","s",300.,.01,1e5],
                            rest_s=["静置时长","s",900.,.01,1e5]),solve=particle),
    "eis":dict(title="EIS 有限扩散阻抗",scope="透射边界 Randles 电路的频域响应。", solve=eis,
               params=dict(rs_ohm=["串联电阻","Ω",.02,.0,1e6],rct_ohm=["电荷转移电阻","Ω",.045,1e-8,1e6],
                           rd_ohm=["扩散电阻","Ω",.1,0.,1e6],tau_s=["扩散时间","s",12.,1e-8,1e8],
                           cdl_mF=["双电层电容","mF",20.,1e-6,1e6],fmin_Hz=["最低频率","Hz",1e-4,1e-8,1e8],
                           fmax_Hz=["最高频率","Hz",1e5,1e-8,1e8],points=["频率点数","1",161,8,3000])),
    "cv":dict(title="可逆循环伏安",scope="溶液一电子可逆反应，首峰用 Randles–Ševčík 公式验证。",solve=cv,
              params=dict(temperature_C=["温度","°C",25.,-50,100],formal_V=["条件电势","V",.2,-6.,6.],
                          scan_mV_s=["扫描速率","mV/s",50.,.001,1e5],window_mV=["电位窗口半宽","mV",250.,10.,1000],
                          diffusion_m2_s=["共同扩散系数","m²/s",1e-9,1e-15,1e-7],
                          concentration_mM=["总浓度","mmol/L",1.,.001,1e4],
                          steps=["单程时间步数","1",1000,30,5000]))
}
