"""Approved batch adapter. Never synthesize a user's base or sweep approval."""
from copy import deepcopy
import hashlib
import json


def _digest(obj):
    s = json.dumps(obj, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(s.encode("utf-8")).hexdigest()


def evaluate(config, spec, *, plan=False, approval=None, engine=None):
    from .analysis import _spec, design
    from .fit import finite
    if engine is None:
        from . import engine
    errors = engine.validate(config)
    if errors:
        raise ValueError(f"基础工程未通过校验 {errors}")
    factors, targets, _, _ = _spec(spec)
    if config.get("mode") not in ("demo", "study"):
        raise ValueError("需显式指定工程模式")
    for k in factors:
        if k not in config["params"]:
            raise ValueError(f"{k} 不是基础工程参数")
        if type(config["params"][k]) is bool:
            raise ValueError(f"{k} 不是连续参数")
    points = design(spec)
    signature = _digest({"version": 1, "input": config, "design": spec, "points": points})
    info = {"model": config["model"], "mode": config["mode"], "settings": spec,
            "n_cases": len(points), "design_digest": signature, "base_digest": _digest(config)}
    if plan:
        return {**info, "status": "plan_only", "preview": points[:3],
                "notice": "未运行求解。请核对工程、单位、设计范围、目标、运行规模和实验约束。研究模式须用户单独确认此批次。"}
    if config["mode"] == "study" and approval != signature:
        raise ValueError("请先使用 --plan 展示批次，取得用户确认后以 --approval 传入对应的 design_digest")
    if approval is not None and approval != signature:
        raise ValueError("批次确认与当前设计不一致")

    def trial(point):
        one = deepcopy(config)
        one["params"].update(point)
        if one["mode"] == "study":
            # The separately confirmed plan covers exactly these deterministic points.
            for k in point:
                one["sources"][k] = "DOE 批次 " + signature + " 设计取值，非测量值。基准 " + one["sources"][k]
            one["approval"] = engine.digest(one)
        return one

    for idx, point in enumerate(points, 1):
        err = engine.validate(trial(point))
        if err:
            raise ValueError(f"第 {idx} 个设计点未通过参数检查 {err}")
    rows = []
    for idx, point in enumerate(points, 1):
        result = engine.run(trial(point))
        if not result["checks"] or not all(result["checks"].values()):
            bad = [k for k, v in result["checks"].items() if not v]
            raise ValueError(f"设计点 {idx} 数值自检未通过 {bad}。整批不用于排序")
        metrics = result["metrics"]
        missing = [k for k in targets if k not in metrics]
        if missing:
            raise ValueError(f"目标名称不匹配 {missing}。可用指标 {list(metrics)}")
        rows.append({**point, **{k: finite(float(metrics[k]), k) for k in targets}})
    return {**info, "status": "evaluated", "points": rows, "study_plan_confirmed": config["mode"] == "study",
            "scope": "按模型内置检查筛除异常批次。仍须独立检查网格、步长、实验数据和适用条件。"}
