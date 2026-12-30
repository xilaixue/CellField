"""Local inverse modeling, curve checks, DOE, variance analysis and next-point selection."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import cholesky, cho_solve, solve_triangular
from scipy.spatial.distance import cdist
from scipy.special import ndtr
from scipy.stats import qmc
from .fit import MODELS, exact, finite, fit, matrix, pair


def compare(predictions, reference, settings):
    """Align predictions to all supplied reference observations, never extrapolate."""
    exact(settings, ["x", "y", "x_unit", "y_unit", "source", "max_rmse", "max_abs"], "对标设置")
    x, y = settings["x"], settings["y"]
    for k in ("x", "y", "x_unit", "y_unit", "source"):
        if not isinstance(settings[k], str) or not settings[k].strip():
            raise ValueError(f"{k} 不能为空")
    if x == y or any(finite(settings[k], k) < 0 for k in ("max_rmse", "max_abs")):
        raise ValueError("坐标与响应应为不同列，容差不得为负")
    data = []
    for rows in (predictions, reference):
        a = matrix(rows, [x, y])
        a = a[np.argsort(a[:, 0])]
        if len(a) < 2 or np.any(np.diff(a[:, 0]) <= 0):
            raise ValueError("曲线需至少两点且横坐标唯一，循环或多段曲线请先分段")
        data.append(a)
    pred, ref = data
    if pred[0, 0] > ref[0, 0] or pred[-1, 0] < ref[-1, 0]:
        raise ValueError("参照曲线超出仿真域，拒绝外推或删除点")
    aligned = np.interp(ref[:, 0], *pred.T)
    diff = aligned-ref[:, 1]
    rmse, peak = float(np.sqrt(np.mean(diff**2))), float(np.max(np.abs(diff)))
    return {"settings": settings, "n": len(diff), "rmse": rmse, "max_abs": peak,
            "bias": float(diff.mean()), "mae": float(abs(diff).mean()),
            "passed": rmse <= settings["max_rmse"] and peak <= settings["max_abs"],
            "columns": [x, "reference", "prediction", "prediction_minus_reference"],
            "aligned": np.column_stack((ref, aligned, diff)).tolist(),
            "scope": "按参照横坐标对仿真值线性插值，每个点等权。仅判定该曲线在给定单位和工况的误差。"}
            

def _spec(spec):
    exact(spec, ["factors", "objectives", "n", "seed", "method"], "设计设置")
    a, b = spec["factors"], spec["objectives"]
    if not isinstance(a, dict) or not 1 <= len(a) <= 32 or not isinstance(b, dict) or not 1 <= len(b) <= 12:
        raise ValueError("设计需 1–32 个连续自变量、1–12 个目标")
    if set(a) & set(b) or any(v not in ("min", "max") for v in b.values()):
        raise ValueError("变量不得重名，目标方向为 min 或 max")
    if any(not isinstance(k, str) or not k or k[0] in "=+-@" or not k.isprintable()
           or k != k.strip() for k in (*a, *b)):
        raise ValueError("列名不合法")
    n, seed, method = spec["n"], spec["seed"], spec["method"]
    if type(seed) is not int or not 0 <= seed < 2**32 or type(n) is not int or not 2 <= n <= 65536:
        raise ValueError("使用 32 位非负整数种子和 2–65536 个基样本")
    if method not in ("lhs", "jansen") or (method == "jansen" and n & (n-1)):
        raise ValueError("method 应为 lhs 或 jansen。jansen 的 n 应为 2 的整数幂")
    if n*(2+len(a) if method == "jansen" else 1) > 100000:
        raise ValueError("设计总行数超过 100000，请减小 n 或维数")
    lo, hi = np.array([pair(a[k], k) for k in a]).T
    return list(a), list(b), lo, hi


def design(spec):
    """Uniform independent continuous factors. Rows of a Jansen design are ordered."""
    keys, _, lo, hi = _spec(spec)
    d, n, seed = len(keys), spec["n"], spec["seed"]
    if spec["method"] == "lhs":
        u = qmc.LatinHypercube(d, seed=seed).random(n)
    else:
        ab = qmc.Sobol(2*d, seed=seed, scramble=True).random_base2(n.bit_length()-1)
        a, b = np.split(ab, 2, axis=1)
        chunks = [a, b]
        for j in range(d):
            cross = a.copy()
            cross[:, j] = b[:, j]
            chunks.append(cross)
        u = np.vstack(chunks)
    return [dict(zip(keys, row)) for row in (lo+u*(hi-lo)).tolist()]


def run_design(spec, fn):
    """fn maps one finite design row to an objective dict. Abort on any invalid row."""
    keys, targets, _, _ = _spec(spec)
    results = []
    for row in design(spec):
        point = fn(dict(row))
        exact(point, targets, "求解器目标")
        results.append({**row, **{k: finite(float(point[k]), k) for k in targets}})
    return results


def sensitivity(spec, rows):
    """Jansen estimators. Preserve noisy out-of-unit-range estimates to flag undersampling."""
    keys, targets, lo, hi = _spec(spec)
    n, d = spec["n"], len(keys)
    if spec["method"] != "jansen":
        raise ValueError("Sobol 分析只能使用对应的 jansen 设计")
    a = matrix(rows, keys+targets)
    expected = matrix(design(spec), keys)
    if len(expected) != len(a) or np.any(np.abs((a[:, :d]-expected)/(hi-lo)) > 1e-8):
        raise ValueError("设计点、精度或顺序不一致，请使用同版本生成的完整设计并按原行次序回填")
    out, flags = {}, []
    if n < 128:
        flags.append("基样本少于 128，仅作流程检查")
    for idx, target in enumerate(targets):
        v = a[:, d+idx]
        combined = v[:2*n]
        var = float(np.var(combined, ddof=1))
        if var <= 0 or np.ptp(combined) == 0:
            raise ValueError(f"{target} 无变化，无法计算方差贡献")
        indices = {}
        for j, k in enumerate(keys):
            cross = v[(j+2)*n:(j+3)*n]
            total = float(np.mean((v[:n]-cross)**2)/(2*var))
            first = 1-float(np.mean((v[n:2*n]-cross)**2)/(2*var))
            indices[k] = {"S1": first, "ST": total}
            if min(first, total) < -.02 or max(first, total) > 1.02 or first > total+.02:
                flags.append(f"{target}/{k} 估计越界或次序异常，增加样本并换种子复核")
        out[target] = {"mean": float(np.mean(combined)), "sd": float(np.sqrt(var)),
                       "quantiles_05_50_95": np.quantile(combined, [.05, .5, .95]).tolist(),
                       "indices": indices}
    return {"settings": spec, "summary": out, "n_evaluations": len(a), "flags": flags,
            "scope": "仅适用相互独立的均匀连续输入。输出分位数反映输入范围传播，不能作为置信区间。请加倍 n 并复核排名。"}
            

def optimize(spec, rows):
    """Observed Pareto set and a single GP expected-improvement proposal."""
    keys, targets, lo, hi = _spec(spec)
    data = matrix(rows, keys+targets)
    m, d = len(rows), len(keys)
    if m > 512 or m < max(d+2, 4):
        raise ValueError("贝叶斯建议需要 max(4, 维数+2) 至 512 行已计算结果")
    x = (data[:, :d]-lo)/(hi-lo)
    if np.any((x < 0) | (x > 1)) or len(np.unique(x, axis=0)) < m:
        raise ValueError("设计越界或出现重复设计点，请核验并单独处理重复试验")
    if np.linalg.matrix_rank(x-x.mean(axis=0)) < d:
        raise ValueError("设计未独立覆盖所有因子，请增加独立设计点")
    dirs = np.array([1 if spec["objectives"][k] == "max" else -1 for k in targets])
    values = data[:, d:]*dirs
    pareto = [i for i, v in enumerate(values)
              if not np.any(np.all(values >= v, axis=1) & np.any(values > v, axis=1))]
    if np.any(values.std(axis=0) == 0):
        raise ValueError("目标无变化，请先补充观测或移除该目标")
    z = ((values-values.mean(axis=0))/values.std(axis=0)).mean(axis=1)
    if z.std() < 1.e-10:
        raise ValueError("等权折中目标无变化，请与用户确认优化偏好")
    z /= z.std()
    # Candidate length scales via marginal likelihood of a unit-variance RBF model.
    dist2 = cdist(x, x, metric="sqeuclidean")
    candidates = []
    for ell in (.08, .16, .32, .64, 1.28):
        k = np.exp(-dist2/(2*ell**2)) + np.eye(m)*1.e-7
        chol = cholesky(k, lower=True)
        alpha = cho_solve((chol, True), z)
        nll = float(.5*z@alpha+np.log(np.diag(chol)).sum())
        candidates.append((nll, ell, chol, alpha))
    _, ell, chol, alpha = min(candidates, key=lambda a: a[0])
    proposal = qmc.Sobol(d, seed=spec["seed"], scramble=True).random_base2(12)
    d2 = cdist(x, proposal, metric="sqeuclidean")
    kernel = np.exp(-d2/(2*ell**2))
    mu = alpha@kernel
    coeff = solve_triangular(chol, kernel, lower=True)
    sd = np.sqrt(np.maximum(1-(coeff**2).sum(axis=0), 1.e-15))
    gain = mu-z.max()
    ei = gain*ndtr(gain/sd)+sd*np.exp(-.5*(gain/sd)**2)/np.sqrt(2*np.pi)
    ei[d2.min(axis=0) <= 1.e-12] = -np.inf
    best = int(ei.argmax())
    return {"settings": spec, "pareto_rows_1based": [i+1 for i in pareto],
            "pareto": [dict(zip(keys+targets, data[i].tolist())) for i in pareto],
            "next_design_only": dict(zip(keys, (lo+proposal[best]*(hi-lo)).tolist())),
            "expected_improvement_standardized": float(ei[best]), "rbf_length_scaled": ell,
            "training_points": m, "posterior_mean_standardized": float(mu[best]),
            "posterior_sd_standardized": float(sd[best]),
            "conditional_loo_rmse": float(np.sqrt(np.mean((alpha/np.diag(
                cho_solve((chol, True), np.eye(m))))**2))),
            "scope": "仅提出一个连续候选点。目标按方向标准化后等权平均。请先核验偏好、物理约束和实验可行性，未自动执行。"}
            

def _json_obj(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"JSON 重复字段 {key}")
        out[key] = value
    return out


def main(argv=None):
    cli = argparse.ArgumentParser(prog="analyze", description="局部拟合、曲线对标、试验设计及全局灵敏度")
    sub = cli.add_subparsers(dest="action", required=True)
    for action in ("fit", "compare", "doe", "optimize", "sensitivity", "evaluate-design"):
        parser = sub.add_parser(action)
        if action == "fit":
            parser.add_argument("model", choices=MODELS)
            parser.add_argument("observations")
            parser.add_argument("--holdout")
        elif action == "compare":
            parser.add_argument("prediction")
            parser.add_argument("reference")
        elif action == "evaluate-design":
            parser.add_argument("base")
            parser.add_argument("--plan", action="store_true")
            parser.add_argument("--approval")
        parser.add_argument("settings")
        if action in ("optimize", "sensitivity"):
            parser.add_argument("observations")
        if action in ("doe", "evaluate-design"):
            parser.add_argument("--table", help="导出因子设计 CSV")
        parser.add_argument("--out", help="JSON 文件，默认标准输出")
    args = cli.parse_args(argv)
    provenance = {}

    def read(field):
        data = Path(getattr(args, field)).read_bytes()
        provenance[field] = hashlib.sha256(data).hexdigest()
        return data.decode("utf-8-sig")

    def get_rows(field):
        reader = csv.DictReader(io.StringIO(read(field)), strict=True)
        if (not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames)
                or any(not name.strip() for name in reader.fieldnames)):
            raise ValueError("CSV 缺少列名或存在重复列名")
        return list(reader)

    try:
        settings = json.loads(read("settings"), object_pairs_hook=_json_obj)
        with np.errstate(over="raise", divide="raise", invalid="raise"):
            if args.action == "fit":
                report = fit(args.model, get_rows("observations"), settings,
                             get_rows("holdout") if args.holdout else None)
            elif args.action == "compare":
                report = compare(get_rows("prediction"), get_rows("reference"), settings)
            elif args.action in ("doe", "evaluate-design"):
                if args.table and (Path(args.table).exists() or
                                   (args.out and Path(args.out).exists())):
                    raise ValueError("输出文件已存在，禁止覆盖")
                if args.action == "evaluate-design":
                    from .fit_design import evaluate
                    base = json.loads(read("base"), object_pairs_hook=_json_obj)
                    if args.plan and args.table:
                        raise ValueError("只预览时请勿指定 --table")
                    report = evaluate(base, settings, plan=args.plan, approval=args.approval)
                else:
                    points = design(settings)
                    report = {"settings": settings, "n_designs": len(points), "points": points}
                if args.table:
                    points = report.pop("points")
                    if args.out and Path(args.table).resolve() == Path(args.out).resolve():
                        raise ValueError("输出表与报告不得同名")
                    with open(args.table, "x", encoding="utf-8-sig", newline="") as file:
                        writer = csv.DictWriter(file, fieldnames=list(points[0]))
                        writer.writeheader()
                        writer.writerows(points)
                    report["table"] = args.table
            else:
                fn = optimize if args.action == "optimize" else sensitivity
                report = fn(settings, get_rows("observations"))
        import scipy
        report.update(action=args.action, inputs_sha256=provenance,
                      numpy=np.__version__, scipy=scipy.__version__)
        content = json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False)
        if args.out:
            with open(args.out, "x", encoding="utf-8") as file:
                file.write(content+"\n")
        else:
            print(content)
        if report.get("passed") is False or report.get("status") == "needs_review" or report.get("flags"):
            return 3
        return 0
    except (ValueError, KeyError, TypeError, ArithmeticError, csv.Error, OSError, np.linalg.LinAlgError) as error:
        print(json.dumps({"status": "needs_input", "reason": str(error)}, ensure_ascii=False), file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
