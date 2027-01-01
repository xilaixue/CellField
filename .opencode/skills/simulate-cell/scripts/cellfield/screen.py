"""Offline user entry points and example inputs for model selection."""
import argparse
from pathlib import Path

from .engine import dumps, readjson
from .regimes import assess, pressure_loss, check_keys, number, flag


def cases():
    pipe = dict(geometry="round_pipe", fluid="electrolyte", target="pressure",
                rho_kg_m3=1200., mu_Pa_s=.002, speed_m_s=.2, diameter_m=.002,
                length_m=1., newtonian=True, steady=True, fully_developed=True, disturbed=False)
    air = dict(pipe, fluid="air", diameter_m=.01, speed_m_s=12., rho_kg_m3=1.2,
               mu_Pa_s=1.8e-5, sound_m_s=343., mean_free_path_m=6.8e-8,
               density_change_pct=1., roughness_m=1e-6)
    medium = dict(geometry="porous",fluid="electrolyte",target="wetting_time",newtonian=True,
                  steady=True,rho_kg_m3=1200.,mu_Pa_s=.002,speed_m_s=1e-5,
                  pore_diameter_m=[1.2e-7,4.8e-7],porosity=.45,saturated=False,
                  gamma_N_m=.025,angle_deg=35.,vented=True,pressure_Pa=0.,
                  elevation_m=0.,resistance_known=True)
    def case(**args):
        return dict(purpose="screen", tolerance_pct=5., source="synthetic demonstration", **args)
    return {
        "creeping":case(flow=dict(pipe, diameter_m=.0001, speed_m_s=.0002)),
        "electrolyte":case(flow=pipe),
        "transition":case(flow=dict(air,speed_m_s=[3.,7.])),
        "air":case(flow=air),
        "air_field":case(flow=dict(air,target="mean_field")),
        "air_eddies":case(flow=dict(air,target="fluctuations")),
        "pulsed":case(flow=dict(pipe, speed_m_s=1e-5,steady=False,frequency_Hz=500.)),
        "wetting":case(flow=medium),
        "trapped":case(flow=dict(medium,vented=False)),
        "saturated":case(flow={**{k:medium[k] for k in ("geometry","fluid","rho_kg_m3","mu_Pa_s",
                         "newtonian","steady","porosity","pore_diameter_m","speed_m_s")},
                         "target":"pressure","saturated":True,"permeability_m2":1e-14,"beta_1_m":5e6}),
        "coupled":case(flow=medium, heat=dict(h_W_m2K=15.,k_W_mK=.5,volume_m3=1e-5,
                       area_m2=.02,uniform=False,target="hotspot"),
                       transport=dict(speed_m_s=1e-5,length_m=2e-5,diffusivity_m2_s=1e-10,
                                      species="concentrated_ion"),
                       kinetics=dict(j_A_m2=20.,j0_A_m2=5.,symmetric=True,concentration_controlled=False)),
        "ranking":dict(purpose="design", decision=dict(quantity="平均压降",unit="Pa",scale=3200.,gap=64.),
                       flow=pipe,source="synthetic demonstration"),
        "refine":dict(purpose="design",tolerance_pct=2.,flow=pipe,source="synthetic demonstration",
                      evidence=dict(quantity="平均压降",unit="Pa",scale=3200.,coarse=3060.,fine=3200.,
                                    alternate=3210.,residual_ok=True,conservation_ok=True)),
    }


def wetting_review(p, context):
    """Bind the actual wetting parameters to an independently supplied operating envelope."""
    check_keys(context, "rho_kg_m3 superficial_upper_m_s vented resistance_known newtonian "
                        "quasi_steady no_lateral_exchange elevation_m tolerance_pct source")
    if any(context.get(k) is None for k in wetting_fields()):
        missing = [k for k in wetting_fields() if context.get(k) is None]
        raise ValueError("浸润假设缺项，需要 "+"、".join(missing))
    if not flag(context,"no_lateral_exchange"):
        raise ValueError("横向交换不可忽略，不能使用独立管束。")
    if not isinstance(context["source"],str) or context["source"].strip().lower() in (
            "", "demo","示例","unknown","?","tbd","待定","n/a","synthetic demonstration"):
        raise ValueError("请提供浸润输入与边界假设的独立来源。")
    if p["porosity"]>=1:
        raise ValueError("浸润工程需给出小于 1 的实际孔隙率。")
    speed = number(context["superficial_upper_m_s"],"superficial_upper_m_s")
    radius = p["radius_nm"]*1e-9
    d = dict(geometry="porous",fluid="electrolyte",target="wetting_time",saturated=False,
             newtonian=context["newtonian"], steady=context["quasi_steady"],
             rho_kg_m3=context["rho_kg_m3"],mu_Pa_s=p["viscosity_mPas"]*1e-3,
             speed_m_s=speed,porosity=p["porosity"],
             pore_diameter_m=[2*radius*(1+sign*p["modulation"]) for sign in (-1,1)],
             gamma_N_m=p["gamma_mN_m"]*1e-3,angle_deg=p["angle_deg"],pressure_Pa=p["pressure_kPa"]*1000,
             elevation_m=context["elevation_m"],vented=context["vented"],resistance_known=context["resistance_known"])
    review=assess(dict(purpose="design",source=context["source"],tolerance_pct=context["tolerance_pct"],flow=d))
    if review["status"] != "candidate":
        return review
    # An upper bound cannot be lower than a resolved interval average. Only
    # check the first positive sample. Washburn has no finite speed at t=0.
    from .aux_mechanics import wetting_columns
    x,y,r,c,t,L = wetting_columns(p)
    dt=float(t[1]-t[0])
    resolved=min((float(c.max())*dt)**.5,L)*p["porosity"]/dt
    review["indicators"].update(first_interval_s=dt, fastest_column_mean_m_s=resolved)
    note=(f"管束在首个输出时段 {dt:.5g} s 内，最快一列的平均表观速度约为 {resolved:.5g} m/s。"
          "此项只用于交叉核对，初始瞬态另需证明。")
    review["markdown"]+="\n\n"+note
    if resolved > speed*(1+1e-12):
        review["status"]="needs_review"
        msg=note+" 超出提供的速度上界，请复核初期惯性、标定与测量时间窗。"
        review["cautions"].append(msg)
        review["markdown"]+="\n\n"+msg
    return review


def wetting_fields():
    return dict.fromkeys(("rho_kg_m3","superficial_upper_m_s","vented","resistance_known",
                          "newtonian","quasi_steady","no_lateral_exchange","elevation_m","tolerance_pct","source"))


def main(argv):
    p = argparse.ArgumentParser(description="模型适用性与精度预算复核")
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("path",nargs="?")
    g.add_argument("--demo",choices=sorted(cases()))
    g.add_argument("--example",choices=sorted(cases()),help="仅打印合成示例输入")
    g.add_argument("--list",action="store_true")
    p.add_argument("--pressure",action="store_true",help="符合条件时估算充分发展圆管沿程压降")
    p.add_argument("--confirmed-digest")
    p.add_argument("--out",type=Path)
    a = p.parse_args(argv)
    if a.confirmed_digest and not a.pressure:
        p.error("确认摘要只适用于 --pressure")
    if a.pressure and (a.example or a.list):
        p.error("--pressure 只支持输入文件或 --demo")
    if a.list:
        result = dict(examples=sorted(cases()))
    elif a.example:
        result = cases()[a.example]
    else:
        configuration = cases()[a.demo] if a.demo else readjson(a.path)
        if a.pressure:
            result = pressure_loss(configuration, a.confirmed_digest, demo=bool(a.demo))
        else:
            result = assess(configuration)
            result["mode"] = "demo" if a.demo else "study"
    code = {"needs_input":2,"needs_review":3}.get(result.get("status"),0)
    data = dumps(result,indent=2)
    if a.out:
        with a.out.open("x",encoding="utf-8") as f:
            f.write(data+"\n")
        print(dumps(dict(path=str(a.out),exit=code)))
    else:
        print(data)
    return code
