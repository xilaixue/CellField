"""Small, auditable calibration models. No fitted value is a material default."""
import numpy as np
from scipy.optimize import least_squares

# (columns, outputs, unknowns, fixed parameters, physically positive unknowns, scope)
MODELS = {
    "eis": (
        ["f_Hz"], ["Zre_ohm", "Zim_ohm"], ["Rs_ohm", "Rct_ohm", "C_F"], [],
        ["Rs_ohm", "Rct_ohm", "C_F"],
        "Rs + (Rct ∥ C) 单弧等效电路。虚部按 Im(Z) 录入。无扩散、感抗或常相位元件。"),
    "thermal": (
        ["t_s"], ["T_K"], ["G_W_K", "C_J_K"], ["T0_K", "Tamb_K", "P_W"],
        ["G_W_K", "C_J_K"],
        "单热容、常环境、恒功率阶跃。拟合总热导和热容，不能分离多个散热路径。"),
    "profile": (
        ["x_um"], ["h_um"], ["base_um", "peak_um", "center_um", "sigma_um"], [],
        ["peak_um", "sigma_um"],
        "已分割并标定的非负沉积高度，一维高斯单峰描述。峰宽不是晶粒尺寸或枝晶生长速率。"),
    "gitt": (
        ["t_s"], ["U_V"], ["U0_V", "D_m2_s"], ["J_mol_m2_s", "slope_V_m3_mol", "L_m"],
        ["D_m2_s"],
        "单脉冲早期半无限平板近似，通量正方向为嵌入。需要去掉电荷转移瞬态、已知表面通量和局部平衡斜率。"),
    "discharge": (
        ["j_A_m2", "Ueq_V"], ["U_V"], ["R_ohm_m2", "j0_A_m2"], ["T_K"],
        ["R_ohm_m2", "j0_A_m2"],
        "单电子对称 Butler–Volmer 与欧姆串联。正电流表示放电，需独立 OCV，限窄 SOC 窗口多电流数据。"),
}


def finite(v, key):
    if type(v) not in (int, float) or not np.isfinite(float(v)):
        raise ValueError(f"{key} 需要有限数值")
    return float(v)


def pair(bounds, key):
    if not isinstance(bounds, list) or len(bounds) != 2:
        raise ValueError(f"{key} 需要 [下限, 上限]")
    a, b = [finite(v, key) for v in bounds]
    if a >= b or not np.isfinite(b - a):
        raise ValueError(f"{key} 上下限无效")
    return a, b


def exact(obj, expected, label):
    if not isinstance(obj, dict) or set(obj) != set(expected):
        raise ValueError(f"{label} 必须恰含 {', '.join(expected) or '空对象'}")


def matrix(rows, columns):
    if not rows:
        raise ValueError("缺少数据行")
    for row in rows:
        exact(row, columns, "数据列")
    a = np.array([[float(r[c]) for c in columns] for r in rows])
    if not np.all(np.isfinite(a)):
        raise ValueError("输入包含非有限值")
    return a


def _predict(kind, x, p, k):
    v = x[:, 0]
    if kind == "eis":
        z = p["Rs_ohm"] + p["Rct_ohm"] / (1 + 2j*np.pi*v*p["Rct_ohm"]*p["C_F"])
        return np.column_stack((z.real, z.imag))
    if kind == "thermal":
        steady = k["Tamb_K"] + k["P_W"] / p["G_W_K"]
        y = k["T0_K"] - (steady-k["T0_K"])*np.expm1(-v*p["G_W_K"]/p["C_J_K"])
    elif kind == "profile":
        y = p["base_um"] + p["peak_um"]*np.exp(-.5*((v-p["center_um"])/p["sigma_um"])**2)
    elif kind == "gitt":
        y = p["U0_V"] + 2*k["J_mol_m2_s"]*k["slope_V_m3_mol"]*np.sqrt(v/(np.pi*p["D_m2_s"]))
    else:
        y = (x[:, 1] - v*p["R_ohm_m2"]
             - (2*8.31446261815324*k["T_K"]/96485.33212331)*np.arcsinh(v/(2*p["j0_A_m2"])))
    return y[:, None]


def fit(kind, rows, settings, holdout=None):
    """Fit in scaled coordinates, do not refit after assessing a holdout."""
    inputs, outputs, names, constants, positive, scope = MODELS[kind]
    exact(settings, ["bounds", "fixed", "max_holdout_rmse"], "拟合设置")
    b, k = settings["bounds"], settings["fixed"]
    exact(b, names, "拟合范围")
    exact(k, constants, "独立已知参数")
    k = {c: finite(k[c], c) for c in constants}
    threshold = finite(settings["max_holdout_rmse"], "max_holdout_rmse")
    if threshold < 0:
        raise ValueError("容差不得为负")
    if any(v <= 0 for key, v in k.items() if key.endswith("_K") or key == "L_m"):
        raise ValueError("绝对温度、特征长度必须为正")
    if kind == "gitt" and (k["J_mol_m2_s"] == 0 or k["slope_V_m3_mol"] == 0):
        raise ValueError("零通量或零斜率下无法辨识扩散系数")
    xdim = len(inputs)

    def xy(data):
        a = matrix(data, inputs + outputs)
        if kind in ("discharge", "gitt", "thermal") and np.min(a[:, 0]) < 0:
            raise ValueError("时间和放电电流密度不得为负")
        if kind == "eis" and np.min(a[:, 0]) <= 0:
            raise ValueError("频率须为正")
        if kind == "thermal" and np.min(a[:, -1]) <= 0:
            raise ValueError("绝对温度须为正")
        if kind == "profile" and np.min(a[:, -1]) < 0:
            raise ValueError("高度不得为负")
        return a[:, :xdim], a[:, xdim:]

    x, y = xy(rows)
    if kind == "eis" and np.all(y[:, 1] >= 0):
        raise ValueError("此单弧模型要求有符号 Im(Z)。训练集无负虚部，请核对是否导入了 −Im(Z)、感抗数据或无可辨识电容的谱，禁止自动翻转。")
    if len(x) < len(names)+2:
        raise ValueError("训练数据至少应比未知数多两行")
    if holdout is not None:
        xh, yh = xy(holdout)
        if len(xh) < 2:
            raise ValueError("留出集至少两行")
        if set(map(tuple, np.hstack((x, y)))) & set(map(tuple, np.hstack((xh, yh)))):
            raise ValueError("训练集和留出集含完全相同的数据行，请人工核验独立性")

    lo, hi = np.array([pair(b[n], n) for n in names]).T
    logmask = np.array([n in positive for n in names])
    if np.any(lo[logmask] <= 0) or (kind == "profile" and b["base_um"][0] < 0):
        raise ValueError("正参量须给严格正下限，基线高度不得为负")
    lo[logmask], hi[logmask] = np.log(lo[logmask]), np.log(hi[logmask])

    def decode(z):
        vals = lo + z*(hi-lo)
        vals[logmask] = np.exp(vals[logmask])
        return dict(zip(names, vals.tolist()))

    def residual(z):
        return (_predict(kind, x, decode(z), k)-y).ravel()

    rng = np.random.default_rng(42)
    starts = [np.full(len(names), .5), *rng.uniform(.1, .9, (4, len(names)))]
    if kind == "profile":
        starts[0][2] = np.clip((x[np.argmax(y[:, 0]), 0]-lo[2])/(hi[2]-lo[2]), .001, .999)
    scale = max(float(np.std(y)), 1e-10)
    fits = [least_squares(lambda z: residual(z)/scale, start, bounds=(0, 1),
                          max_nfev=1200, ftol=1.e-12, xtol=1.e-12, gtol=1.e-12)
            for start in starts]
    if not any(o.success for o in fits):
        raise ValueError("数值拟合未收敛，请检查模型和边界")
    opt = min((o for o in fits if o.success), key=lambda o: o.cost)
    p = decode(opt.x)
    s = np.linalg.svd(opt.jac, compute_uv=False)
    cond = float(s[0]/s[-1]) if s[-1] > 0 else None
    if cond is not None and not np.isfinite(cond):
        cond = None
    rank = int(np.count_nonzero(s > s[0]*1.e-6))
    warnings = []
    if rank != len(names):
        warnings.append("尺度化雅可比列近相关或秩不足，参数不可可靠分离")
    edge = [n for n, u in zip(names, opt.x) if u < 1.e-4 or u > 1-1.e-4]
    if edge:
        warnings.append("参数触及拟合边界 " + ", ".join(edge))
    if any(np.max(abs(o.x-opt.x)) > .05 and o.cost <= 1.01*opt.cost+1.e-12
           for o in fits if o.success):
        warnings.append("多起点出现近似等价参数解")
    diagnostics = {}
    if kind == "gitt":
        tmax = max(x[:, 0].max(), xh[:, 0].max() if holdout is not None else 0)
        fo = float(tmax*p["D_m2_s"]/k["L_m"]**2)
        diagnostics["D_tmax_over_L2"] = fo
        if fo > .01:
            warnings.append("D·tmax/L² 大于本工具的 0.01 筛查阈值，请重新选取短时窗口")
    if kind == "eis":
        peak = 1/(2*np.pi*p["Rct_ohm"]*p["C_F"])
        diagnostics["arc_peak_Hz"] = peak
        diagnostics["input_imaginary_convention"] = "Im(Z)"
        if np.any(y[:, 1] > 0) or (holdout is not None and np.any(yh[:, 1] > 0)):
            warnings.append("检测到正虚部，需复核符号、噪声和感抗。单弧 RC 无法解释感抗支路")
        if not x.min() < peak < x.max():
            warnings.append("训练频率未跨越拟合弧顶")
    if kind == "discharge" and len(np.unique(x[:, 0])) < 2:
        warnings.append("单一电流无法分离欧姆与电荷转移极化")
    if kind == "thermal" and k["P_W"] == 0:
        warnings.append("纯冷却只能辨识热导与热容之比")

    def report(a, target):
        pred = _predict(kind, a, p, k)
        err = pred-target
        return {"n": len(a), "rmse": float(np.sqrt(np.mean(err**2))),
                "component_rmse": dict(zip(outputs, np.sqrt(np.mean(err**2, axis=0)).tolist())),
                "max_abs": float(np.max(abs(err))), "prediction": pred.tolist()}

    held = report(xh, yh) if holdout is not None else None
    if held and held["rmse"] > threshold:
        warnings.append("留出集误差超限")
    return {"model": kind, "scope": scope, "settings": settings, "output_order": outputs,
            "fit_candidates": p, "training": report(x, y), "holdout": held,
            "local_rank": rank, "dimension": len(names), "scaled_condition": cond,
            "scaled_singular_values": s.tolist(), "diagnostics": diagnostics, "flags": warnings,
            "status": "needs_review" if warnings else ("candidate_only" if not held else "screen_passed"),
            "use": "仅供人工复核，不写入材料库。局部雅可比和留出误差不能证明机理唯一或外推有效。"}
