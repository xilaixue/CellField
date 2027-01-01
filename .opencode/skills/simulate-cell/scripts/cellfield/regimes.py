"""Physics triage for CellField. SI inputs, explicit assumptions, no model calls."""
from math import asinh, isclose, isfinite, log10, pi, sqrt

from .engine import digest, normal

# Engineering screens, never statistical confidence bounds. See references/selection.md.
CREEPING = .1
TRANSITION = 2300
TURBULENT = 4000


def check_keys(d, allowed):
    if not isinstance(d, dict):
        raise ValueError("需要 JSON 对象")
    extra = set(d) - set(allowed.split())
    if extra:
        raise ValueError("未知字段，请核对名称和 SI 单位 " + ", ".join(sorted(extra)))


def number(x, key, low=0, high=None, inclusive=False):
    if (type(x) not in (int, float) or not isfinite(x)
            or (x < low if inclusive else x <= low)
            or (high is not None and x > high)):
        raise ValueError(f"{key} 不是允许范围内的有限数值，请核对量纲和上下限")
    return float(x)


def bounds(v, key, zero=False):
    a = v if isinstance(v, list) else [v, v]
    if len(a) != 2:
        raise ValueError(key + " 需要数值或 [最小值, 最大值]")
    x, y = [number(n, key, inclusive=zero) for n in a]
    if y < x:
        raise ValueError(key + " 上下限顺序错误")
    return x, y


def flag(d, k):
    if type(d[k]) is not bool:
        raise ValueError(k + " 需要 true 或 false")
    return d[k]


def choice(d, k, options):
    if d[k] not in options.split():
        raise ValueError(k + " 仅支持 " + options)
    return d[k]


def label(v):
    if isinstance(v, (list, tuple)):
        return label(v[0]) if v[0] == v[-1] else label(v[0])+"–"+label(v[-1])
    return f"{v:.5g}"


class Review:
    def __init__(self, request):
        self.request = request
        self.questions = []
        self.reasons = []
        self.models = []
        self.groups = {}
        self.actions = []
        self.hold = False
        self.pipe_parameters = None

    def need(self, data, fields, topic):
        missing = [k for k in fields.split() if data.get(k) is None]
        if missing:
            self.questions.append(topic+"，请补充 "+"、".join(missing))
        return bool(missing)

    def warn(self, s):
        self.hold = True
        self.reasons.append(s)

    def route(self, domain, model, why, check, backend="规划建议，需匹配外部求解器"):
        self.models.append(dict(domain=domain, model=model, reason=why, backend=backend))
        self.actions.append(check)

    def gas(self, d, u, length, tol):
        if self.need(d, "sound_m_s mean_free_path_m density_change_pct",
                     "气体需要声速、最大分子平均自由程和工况内最大相对密度变化百分数"):
            return
        ma = u[1]/number(d["sound_m_s"], "sound_m_s")
        kn = number(d["mean_free_path_m"], "mean_free_path_m")/length[0]
        variation = number(d["density_change_pct"], "density_change_pct", inclusive=True)
        self.groups.update(Ma_max=ma, Kn_max=kn, density_change_pct=variation)
        if kn >= .1:
            self.warn("气体稀薄效应显著，停止常规连续介质求解，复核过渡或分子流模型。")
        elif kn >= .01:
            self.warn("气体可能出现滑移，需复核滑移壁面及适用边界。")
        if ma >= .3 or variation >= min(5., tol):
            self.warn("核对可压缩性或变密度模型。低马赫数也可能存在显著温差或压降。")

    def flow(self, d, tol):
        check_keys(d, "geometry fluid target rho_kg_m3 mu_Pa_s speed_m_s flow_m3_s diameter_m "
                   "height_m width_m length_m pore_diameter_m porosity newtonian steady frequency_Hz "
                   "fully_developed disturbed roughness_m sound_m_s mean_free_path_m density_change_pct "
                   "saturated permeability_m2 beta_1_m gamma_N_m angle_deg vented pressure_Pa "
                   "elevation_m resistance_known")
        if self.need(d, "geometry fluid target", "先确认几何、介质和目标量"):
            return
        g = choice(d, "geometry", "round_pipe duct porous external interface")
        fluid = choice(d, "fluid", "air gas electrolyte liquid")
        target = choice(d, "target", "pressure mean_field fluctuations wetting_time")
        if g == "round_pipe" and any(d.get(k) is not None for k in
                "saturated vented pressure_Pa gamma_N_m porosity pore_diameter_m height_m width_m permeability_m2 beta_1_m angle_deg elevation_m resistance_known".split()):
            raise ValueError("单相圆管不接受孔隙、气液界面或其他几何参数。请拆分工况或选择相应几何。")
        need = {"round_pipe":"diameter_m", "duct":"height_m width_m", "external":"length_m",
                "porous":"pore_diameter_m porosity saturated", "interface":"length_m"}[g]
        miss = self.need(d, need+" rho_kg_m3 mu_Pa_s newtonian steady",
                         "提供工况物性、几何、牛顿性与时间特征，黏度须用 Pa·s")
        if d.get("flow_m3_s") is not None and d.get("speed_m_s") is not None:
            raise ValueError("流速和体积流量只选一项，避免两个来源不一致")
        if d.get("flow_m3_s") is None:
            miss |= self.need(d, "speed_m_s", "提供特征流速或其范围，孔隙介质填表观速度")
        if miss:
            return
        rho = bounds(d["rho_kg_m3"], "rho_kg_m3")
        mu = bounds(d["mu_Pa_s"], "mu_Pa_s")
        area = None
        if g == "round_pipe":
            L = bounds(d["diameter_m"], "diameter_m")
            area = [pi*x*x/4 for x in L]
        elif g == "duct":
            h, w = (number(d[k], k) for k in ("height_m", "width_m"))
            L = (2*h*w/(h+w),)*2
            area = [h*w]*2
        elif g == "porous":
            L = bounds(d["pore_diameter_m"], "pore_diameter_m")
        else:
            L = bounds(d["length_m"], "length_m")
        if d.get("flow_m3_s") is not None:
            if area is None:
                raise ValueError("该几何不能从流量唯一确定流速，请提供 speed_m_s")
            q = bounds(d["flow_m3_s"], "flow_m3_s", True)
            speed = q[0]/area[1], q[1]/area[0]
            # Preserve Q and D correlation. V*D is proportional to 1/D, not D.
            ul = speed[0]*L[1], speed[1]*L[0]
        else:
            speed = bounds(d["speed_m_s"], "speed_m_s", True)
            ul = speed[0]*L[0], speed[1]*L[1]
        if g == "porous":
            eps = number(d["porosity"], "porosity", high=1)
            if eps == 1:
                raise ValueError("孔隙率必须小于 1")
            self.groups["superficial_m_s"] = speed
            speed = tuple(v/eps for v in speed)
            ul = tuple(v/eps for v in ul)
        re = (rho[0]*ul[0]/mu[1], rho[1]*ul[1]/mu[0])
        if not all(isfinite(v) and v>0 for v in L) or not all(isfinite(v) for v in (*speed,*re)):
            raise ValueError("几何或物性超出可计算范围，请复核 SI 单位")
        if g=="round_pipe":
            # Treat a rounding error at a cutoff as equality, consistently with the documented intervals.
            for cutoff in (CREEPING,2000,TRANSITION,TURBULENT):
                re = tuple(float(cutoff) if isclose(v,cutoff,rel_tol=1e-12) else v for v in re)
        self.groups.update(length_m=L, speed_m_s=speed)
        self.groups["Re_pore" if g=="porous" else "Re"] = re
        newtonian, steady = flag(d, "newtonian"), flag(d, "steady")
        if fluid in ("gas","air"):
            self.gas(d, speed, L, tol)
        if not newtonian:
            self.warn("单一动力黏度只给表观 Re。需提供流变曲线、剪切范围与相应广义雷诺数。")
            self.route("flow","rheology","先确认剪切相关本构，再决定流态。","以多剪切速率数据复核本构。")
            return
        if not steady:
            if g == "round_pipe" and d.get("frequency_Hz") is not None:
                frequency = number(d["frequency_Hz"], "frequency_Hz")
                wo = .5*L[1]*sqrt(2*pi*frequency*rho[1]/mu[0])
                self.groups["Wo_max"] = wo
                self.reasons.append("Wo 表示脉动惯性尺度，低 Re 不保证可用稳态解。")
            self.warn("非稳态工况需保留时间项并核对波形、瞬时速度范围和时间步。")
        elif d.get("frequency_Hz") is not None:
            raise ValueError("稳态与脉动频率互相矛盾")
        if target == "wetting_time" and g not in ("porous","interface"):
            self.warn("浸润时间涉及移动气液界面，不能从单相流态估计。")
        if g == "porous":
            if speed[1] == 0:
                self.questions.append("孔内可能存在毛细驱动。请提供非零的表观速度上界或先测量吸液速率。")
            self.porous(d, re, rho, mu, speed, L, tol)
            return
        if g == "interface":
            if not self.need(d, "gamma_N_m", "气液界面需要表面张力与相间物性"):
                self.groups["Ca_max"] = mu[1]*speed[1]/number(d["gamma_N_m"],"gamma_N_m")
            self.warn("界面形变、气体排出与接触线运动独立于圆管流态判断。")
            self.route("flow","two_phase","跟踪相界面，需给两相物性、润湿边界和排气路径。",
                       "比较界面跟踪或相场解的网格依赖，检查各相体积守恒。")
            return
        if speed[1] == 0:
            self.warn("给定流速为零。请先确认压差、浮力、自然对流或毛细驱动，不能依此断定静止。")
            self.route("flow","check_driving_force","零强迫速度不排除其他驱动力。","补充驱动力，必要时迭代更新速度尺度。")
            return
        if g != "round_pipe":
            self.warn("矩形通道的水力直径或外流长度仅用于量纲分析，不能直接套圆管转捩阈值。")
            self.route("flow","geometry_specific","需按外流边界层、局部构件或通道宽高比选取判据。",
                       "核对几何对应的转捩数据、入口条件和局部分离。")
            return
        if self.need(d,"disturbed fully_developed","圆管需确认入口扰动、弯头等影响及流动是否充分发展"):
            return
        if flag(d,"disturbed"):
            self.warn("入口扰动、弯头或强粗糙度可改变转捩，直管门槛仅作参考。")
        if not flag(d,"fully_developed"):
            self.warn("流动尚未充分发展，需考虑入口段和实际边界。")
        if re[0] <= TURBULENT and re[1] >= TRANSITION:
            self.warn("Re 区间与 2300–4000 重叠。不能把单一流态外推到全工况。")
            self.route("flow","transition_envelope","分段比较层流、转捩及湍流假设，记录目标量包络。",
                       "复核入口湍流度、发展长度和粗糙度。用压降或流场实测缩小不确定性。")
            return
        if re[1] < TRANSITION:
            if re[1] < CREEPING:
                model, why = "stokes","Re 上界远小于 1，可试略去对流惯性。"
                if not steady:
                    model = "unsteady_stokes"
                if tol <= 1.0:
                    self.actions.append("容差严格，先以保留惯性的层流算例核对目标量偏差。")
            else:
                model, why = "laminar_ns","保留惯性解层流 Navier–Stokes，无需湍流闭合。"
                if re[0] < CREEPING:
                    self.reasons.append("速度范围跨过蠕动筛查线，保留惯性覆盖两端。")
                if re[1] >= 2000:
                    self.warn("接近圆管转捩区下界，需要扰动与流态敏感性检查。")
            if target == "fluctuations":
                self.warn("需要时间依赖的激励与边界，稳态低 Re 无法提供瞬时波动。")
        elif target == "fluctuations":
            model, why = "scale_resolving","目标为波动统计，先定义频带和统计收敛标准，再评估 LES 等方案。"
        elif target == "pressure":
            model, why = "turbulent_friction","只求充分发展直管的平均沿程压降，优先校核摩阻关联式。"
        else:
            model, why = "rans","先求平均场并复核湍流闭合、近壁处理与入口条件。"
        if target == "pressure":
            props = "length_m" + (" roughness_m" if model=="turbulent_friction" else "")
            self.need(d, props, "沿程压降需要直管长度，湍流另需等效砂粒粗糙度")
            if d.get("length_m") is not None:
                length = number(d["length_m"], "length_m")
                rough = number(d.get("roughness_m",0), "roughness_m", inclusive=True)
                if rough/L[0] > .05 or re[1] > 1e8:
                    self.warn("超出本工具沿程摩阻关联式筛查范围，需要专门校准。")
                if any(a != b for a,b in (rho,mu,speed,L)):
                    self.warn("范围输入先分工况，不能用一个沿程压降代表整个区间。")
                if not self.questions and not self.hold:
                    self.pipe_parameters = rho[0], mu[0], speed[0], L[0], length, rough
        self.route("flow", model, why, "检查质量守恒、压降和目标量对网格、时间步与模型假设的敏感性。",
                   "内置直管平均压降" if self.pipe_parameters else "流态建议，未执行 CFD")

    def porous(self,d,re,rho,mu,u,L,tol):
        self.reasons.append("以表观速度除孔隙率估算孔内速度，使用孔径计算 Re_pore。禁止沿用管流阈值。")
        if flag(d,"saturated"):
            if d["target"] == "wetting_time":
                self.warn("完全饱和与干孔浸润时间的目标冲突。需说明初始饱和度。")
            if d["target"] not in ("mean_field","pressure"):
                self.warn("只支持饱和介质平均渗流或压降判断。")
            if self.need(d,"permeability_m2 beta_1_m","判断非达西压降需要渗透率及 Forchheimer 系数或压降试验"):
                return
            K = number(d["permeability_m2"],"permeability_m2")
            beta = number(d["beta_1_m"], "beta_1_m",inclusive=True)
            ratio = rho[1]*beta*K*self.groups["superficial_m_s"][1]/mu[0]
            rel = 100*ratio/(1+ratio)
            self.groups.update(Forchheimer_ratio_max=ratio, quadratic_fraction_pct=rel)
            linear = re[1]<1 and rel <= min(5.,tol/2)
            self.route("flow","darcy" if linear else "darcy_forchheimer",
                       "按拟合压降式的二次项占比和孔 Re 判断能否省略惯性阻力。",
                       "在最大流量处检查线性与二次压降，确认渗透率与系数使用同一表观速度定义。")
            if d["target"] == "fluctuations" or re[1] >= 10:
                self.warn("需检查代表性体积、孔尺度非线性与系数标定范围，平均通量不能给出局部波动。")
            return
        if self.need(d,"gamma_N_m angle_deg vented pressure_Pa elevation_m resistance_known",
                     "浸润还需要表面张力、接触角、是否排气、外压差、最大垂向高度和阻力标定情况"):
            return
        from math import cos,radians
        gamma = number(d["gamma_N_m"],"gamma_N_m")
        angle = number(d["angle_deg"],"angle_deg",0,180,True)
        dp = number(d["pressure_Pa"],"pressure_Pa", -1e12,1e12)
        elev = number(d["elevation_m"],"elevation_m",inclusive=True)
        theta = cos(radians(angle)) if angle!=90 else 0.
        driving = sorted(dp+4*gamma*theta/x for x in L)
        ca = mu[1]*u[1]/gamma
        gravity = rho[1]*9.80665*elev
        self.groups.update(Ca_max=ca, driving_Pa=driving, hydrostatic_bound_Pa=gravity)
        if not flag(d,"vented"):
            self.warn("存在困气或背压，需两相饱和度、排气与气体压缩模型。")
        if not flag(d,"resistance_known"):
            self.questions.append("请确认等效孔径与阻力因子来自同工况标定。")
        if driving[0] <= 0 or gravity >= min(.05,tol/100)*driving[0]:
            self.warn("驱动压差可能不足或重力不可忽略，需分辨液柱、外压与毛细压。")
        if re[1] >= CREEPING or ca >= .01:
            self.warn("需复核早期惯性、动态接触角或黏性效应，简化管束可能失效。")
        if d["fluid"] not in ("liquid","electrolyte") or d["target"]!="wetting_time":
            self.warn("管束模型只估计液体浸润前沿与时间，不能代替局部速度场和两相压降。")
        simple = not self.hold and not self.questions
        self.route("flow","washburn" if simple else "two_phase_porous",
                   "仅在可排气、近似恒定接触角、毛细管束且横向交换可忽略时简化。",
                   "对照实测吸液量、前沿位置和残余气体，检查早期速度上界。",
                   "内置 wetting 需另建工程" if simple else "需两相模型或补齐假设验证")


    def heat(self, d, tol):
        fields = "h_W_m2K k_W_mK volume_m3 area_m2 uniform target"
        check_keys(d,fields)
        if self.need(d, fields, "传热需要换热系数、导热率、体积、有效换热面积、均匀性与输出目标"):
            return
        h,k,V,A = [number(d[n], n) for n in fields.split()[:4]]
        bi = h*(V/A)/k
        self.groups.update(Bi=bi, thermal_length_m=V/A)
        mean = choice(d, "target", "average hotspot")=="average"
        uniform = flag(d,"uniform")
        lumped = bi < .1 and mean and uniform
        if lumped and tol <= 1:
            self.actions.append("高精度温升需用带空间分辨的传热算例核对集中热容近似。")
        self.route("heat","lumped" if lumped else "spatial_heat",
                   "温度近似均匀且只求平均值，可先用集中热容。" if lumped else
                   "存在空间梯度、非均匀热源或热点目标，需保留空间传热。",
                   "核对热量收支、方向导热率、接触热阻与实测温度。Bi 不能单独保证温度误差。",
                   "单热容拟合或匹配薄箔时采用 thermal，其他几何另建模型")

    def transport(self, d, tol):
        fields = "speed_m_s length_m diffusivity_m2_s species"
        check_keys(d, fields)
        if self.need(d, fields, "传质需要沿输运方向的速度、长度、有效扩散系数和物种类别"):
            return
        u = bounds(d["speed_m_s"],"speed_m_s",True)
        L = number(d["length_m"],"length_m")
        D = bounds(d["diffusivity_m2_s"],"diffusivity_m2_s")
        p = u[0]*L/D[1], u[1]*L/D[0]
        self.groups["Pe_mass"] = p
        species = choice(d,"species","neutral dilute_ion concentrated_ion")
        keep = p[1]>=.1
        name = {"neutral":"diffusion","dilute_ion":"nernst_planck",
                "concentrated_ion":"concentrated_solution"}[species]
        if p[0]<.1<=p[1]:
            self.reasons.append("Pe 范围跨过对流筛查线，保留对流并核对两端。")
        if species!="neutral":
            self.reasons.append("低 Pe 仅提示对流较弱。离子仍需检查电迁移、电荷守恒和活度。")
        self.route("transport",name+("_advection" if keep else ""),
                   "保留对流和扩散，检查边界层与数值耗散。" if keep else "可先试略去对流并对照完整通量。",
                   "检查通量守恒和峰值浓差，浓溶液须核对传递数与热力学因子。",
                   "选型建议，现有隔膜近似不含任意速度场")

    def kinetics(self, d, tol):
        fields = "j_A_m2 j0_A_m2 symmetric concentration_controlled"
        check_keys(d,fields)
        if self.need(d,fields,"反应动力学需同一面积口径下的电流与交换电流密度、对称性及浓差限制"):
            return
        j = bounds(d["j_A_m2"],"j_A_m2",True)
        j0 = bounds(d["j0_A_m2"],"j0_A_m2")
        x = .5*j[1]/j0[0]
        symmetric = flag(d,"symmetric")
        limited = flag(d,"concentration_controlled")
        if limited or not symmetric:
            self.route("kinetics","coupled_kinetics","不满足对称且界面浓度已知的前提，需核对传质与反应系数。",
                       "核对界面浓度与正反向电流，禁止套用对称小信号近似。")
            return
        error = 100*(x/asinh(x)-1) if x else 0.
        self.groups.update(j_over_2j0_max=x, linear_eta_error_pct=error)
        self.route("kinetics","linear_bv" if error<=min(1.,tol/2) else "symmetric_bv",
                   "比较线性与完整对称 Butler–Volmer 的活化过电势。该偏差只针对活化项。",
                   "复核交换电流密度、界面浓度及温度。","内置电化学模型保留完整对称式，不会静默改动模型")

    def accuracy(self, d, tol, purpose):
        # Like-for-like comparisons only. A screening budget does not certify accuracy.
        fields = "quantity unit scale coarse fine alternate residual_ok conservation_ok"
        check_keys(d, fields+" measured measurement_uncertainty")
        if self.need(d,fields,"精度复核需指定目标量、同一单位、正归一尺度、两级离散值、对照模型值及残差和守恒结论"):
            return
        if not all(isinstance(d[k],str) and d[k].strip() for k in ("quantity","unit")):
            raise ValueError("请注明同一目标量及单位")
        scale = number(d["scale"],"scale")
        def val(k):
            return number(d[k],k,-1e100,1e100)
        fine = val("fine")
        grid, physics = [100*abs(val(k)-fine)/scale for k in ("coarse","alternate")]
        self.groups.update(grid_change_pct=grid,model_change_pct=physics)
        if not flag(d,"residual_ok") or not flag(d,"conservation_ok"):
            self.warn("残差或守恒未通过，先查单位、边界和方程收敛，暂停精度判定。")
        if grid > tol/2:
            self.warn("离散变化超过半数容差预算，先独立加密网格与缩短时间步。")
        if physics > tol/2:
            self.warn("模型差异超过半数容差预算，复核被忽略的物理项，必要时升级模型。")
        if purpose=="validation" or "measured" in d or "measurement_uncertainty" in d:
            if self.need(d,"measured measurement_uncertainty","验收需要独立同工况实测值及同单位的不确定度"):
                return
            uncertainty = number(d["measurement_uncertainty"],"measurement_uncertainty",inclusive=True)
            discrepancy = 100*(abs(fine-val("measured"))+uncertainty)/scale
            self.groups["measurement_screen_pct"] = discrepancy
            if discrepancy > tol:
                self.warn("实测差值加不确定度超过容差，停止外推，复核输入与模型。")
        if not self.hold and not self.questions:
            self.actions.append("本组筛查在预算内，保留较低成本模型候选。两级差值不构成误差上界。")

    def evaluate(self):
        req = self.request
        check_keys(req, "purpose tolerance_pct flow heat transport kinetics evidence decision source")
        self.need(req,"purpose tolerance_pct","请确认用途与目标量允许误差百分数，接近零时用明确的正参考尺度")
        purpose = choice(req,"purpose","screen design validation") if req.get("purpose") is not None else None
        tol = number(req["tolerance_pct"],"tolerance_pct",high=100) if req.get("tolerance_pct") is not None else None
        suggested = None
        if "evidence" in req and not isinstance(req["evidence"],dict):
            raise ValueError("evidence 需要 JSON 对象")
        if "decision" in req:
            decision = req["decision"]
            check_keys(decision,"quantity unit gap scale")
            if not self.need(decision,"quantity unit gap scale","请提供待区分的最小差距和同单位正尺度"):
                if not all(isinstance(decision[k],str) and decision[k].strip() for k in ("quantity","unit")):
                    raise ValueError("请指定决策指标和单位")
                gap = number(decision["gap"],"gap",inclusive=True)
                scale = number(decision["scale"],"scale")
                if gap == 0:
                    self.warn("两方案无可分辨差距，不能依据该目标排序。")
                else:
                    suggested = min(100.,25.*gap/scale)
                    self.reasons.append(f"按每个方案最多占最小差距的四分之一，建议相对预算 {suggested:.5g}%。请核对该工程约定。")
                    if tol and tol>suggested:
                        self.warn("已有容差可能不足以区分两方案，请先确认更严的决策预算。")
                if "evidence" in req and any(k in req["evidence"] and req["evidence"][k]!=decision[k] for k in ("unit","scale","quantity")):
                    raise ValueError("对照与决策需要同一指标、单位和尺度")
        if not any(k in req for k in ("flow","heat","transport","kinetics")):
            self.questions.append("需要判断流动、传热、传质还是反应动力学，可多选。")
        for k in ("flow","heat","transport","kinetics"):
            if k in req:
                getattr(self,k)(req[k],tol or suggested or 1.)
        if purpose == "validation":
            self.actions.append("独立盲测与不确定度复核后再由人验收，禁止从数值自检直接外推。")
        elif purpose == "design":
            self.actions.append("先在极端工况比较两级物理模型及离散尺度，确认排序和指标不变。")
        elif purpose == "screen":
            self.actions.append("先筛查敏感参数和工况两端，仅在决策会改变时升级。")
        if "evidence" in req and tol and purpose:
            self.accuracy(req["evidence"],tol,purpose)
        elif purpose in ("validation","design"):
            if purpose=="validation" and "evidence" not in req:
                self.questions.append("验收需要独立实测、不确定度、加密与模型对照结果，请补充 evidence。")
            self.actions.append("尚未提供目标量对照结果。请先做小算例，不能宣称达到指定精度。")
        status = "needs_input" if self.questions else "needs_review" if self.hold else "candidate"
        if status != "candidate":
            self.pipe_parameters = None
            for entry in self.models:
                if entry["backend"]=="内置直管平均压降":
                    entry["backend"]="待复核，暂不执行直管压降"
        if "source" in req and (not isinstance(req["source"],str) or not req["source"].strip()):
            raise ValueError("source 需注明物性与工况出处")
        if tol is None and suggested is None:
            self.reasons.append("缺少容差，临时按 1% 严格筛查，不形成最终选择或批准。")
        summary = ["**建模前判断**", "　".join(k+" = "+label(v) for k,v in self.groups.items())]
        summary += [m["model"]+"　"+m["reason"]+"（"+m["backend"]+"）" for m in self.models]
        summary += self.reasons+self.questions+self.actions
        return normal(dict(schema="cellfield.chat.v1", kind="assessment", calculated=False, files=[],
                           status=status, digest=digest(req), questions=self.questions, indicators=self.groups,
                           candidates=self.models, cautions=self.reasons, next_steps=self.actions,
                           purpose=purpose, tolerance_pct=tol, suggested_pct=suggested, accuracy_certified=False,
                           pipe_estimate_available=self.pipe_parameters is not None, markdown="\n\n".join(summary)))


def assess(request):
    return Review(request).evaluate()


def pressure_loss(request, confirmed_digest=None, demo=False):
    """Uniform straight-pipe major loss only. No entrance, elevation or fitting losses."""
    review = Review(request)
    result = review.evaluate()
    if review.pipe_parameters is None:
        raise ValueError("当前条件不能直接估算沿程压降，请先查看 assess 的缺项和适用范围。")
    if not demo and (str(request.get("source") or "").strip().lower() in ("","demo","synthetic demonstration","?","unknown","tbd","n/a","待定","示例") or confirmed_digest!=result["digest"]):
        raise ValueError("请注明工况和物性来源，再由工程师确认同一版 assess 摘要。")
    rho,mu,u,d,L,rough = review.pipe_parameters
    re = rho*u*d/mu
    iterations = 0
    span = 0.
    if re < TRANSITION:
        f = 64/re
        law = "Hagen–Poiseuille"
    else:
        # Monotone Colebrook root in x=1/sqrt(f_D). Relative pressure interval
        # is the relative interval of friction factor, not a model error estimate.
        left, right = 1., 30.
        def residual(x):
            return x+2*log10(rough/(3.7*d)+2.51*x/re)
        if residual(left)*residual(right)>0:
            raise ValueError("无法包围 Colebrook 根，停止计算。")
        for iterations in range(1,81):
            mid = (left+right)/2
            if mid in (left,right):
                raise ValueError("目标精度超出数值分辨率，请复核误差预算。")
            if residual(mid) > 0:
                right = mid
            else:
                left = mid
            span = 100*((right/left)**2-1)
            if span <= min(.01, request["tolerance_pct"]/10):
                break
        else:
            raise ValueError("未达到迭代精度。")
        f = (2/(left+right))**2
        law = "Darcy–Weisbach / Colebrook"
    dp = f*(L/d)*rho*u**2/2
    if dp <= 0 or not isfinite(dp):
        raise ValueError("压降超出数值范围，请复核 SI 单位与正向流速。")
    result.update(mode="demo" if demo else "study", formula=law,
                  pressure_loss_Pa=dp, darcy_factor=f,
                  iterations=iterations, numerical_bracket_pct=span,
                  scope="恒物性充分发展圆管平均沿程压降，不含入口、局部构件与高差。迭代精度不代表预测误差。")
    result["kind"]="pipe_estimate"
    result["schema"]="cellfield.pipe.v1"
    result["calculated"]=True
    result["markdown"] += "\n\n沿程压降 %.6g Pa，%s。%s"%(result["pressure_loss_Pa"],law,result["scope"])
    return normal(result)
