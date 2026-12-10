"""Rebuild the public finite-certificate ledger from archived exact fractions."""
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal, localcontext
import argparse
import json

ROOT = Path(__file__).resolve().parents[1]
FIELDS = ("s_A", "ell_A", "U", "epsilon0", "epsilon1", "d0", "B_L")


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def dec(value, digits=12):
    v = F(value)
    with localcontext() as ctx:
        ctx.prec = digits
        return str(Decimal(v.numerator)/Decimal(v.denominator))


def ledger():
    specs = [
        ("legacy/full_backend/periodic.json", 2, "complete physical-window matrix", "P2", True, None),
        ("legacy/stage15/core/finite_example.json", 3, "restricted rank-one dual", "R3-new", False, None),
        ("legacy/infinite_su2/data/finite_examples.json", 3, "restricted rank-one dual", "R3-old", False, None),
        ("legacy/data/certificates.json", 3, "fixed-parameter rank-one dual witness", "R3-initial", False, "finite"),
    ]
    rows = []
    for source, dimension, kind, prefix, whole, selector in specs:
        raw = json.loads((ROOT/source).read_text(encoding="utf-8"))
        if selector:
            raw = raw[selector]
        entries = [raw] if isinstance(raw, dict) else raw
        for idx, x in enumerate(entries, 1):
            x = dict(x)
            if "B_L" not in x:
                x["B_L"] = x["B"]
            y = {k: str(x[k]) for k in FIELDS}
            require(F(y["epsilon0"]) >= 0 and F(y["epsilon1"]) >= 0, "negative cutoff error")
            d0 = F(y["U"])-F(y["ell_A"])+F(y["epsilon0"])
            low = F(y["s_A"])-2*F(y["U"])-F(y["epsilon0"])-F(y["epsilon1"])
            high = F(x["Lambda"])-2*d0
            require(d0 == F(y["d0"]), "d0 mismatch: "+source)
            require(min(low, high) == F(y["B_L"]), "two-branch mismatch: "+source)
            require(F(x["low"]) == low and F(x["high"]) == high, "branch data mismatch")
            if whole:
                require(x["dimension"] == 63 and x["matrix_entries_verified"] == 3969,
                        "complete-window dimensions")
                require(x["dual_PSD_inertia"] == [0, 0, 63], "full dual inertia")
                require(F(x["t0"]) < 1 and F(x["tLambda"]) < 1, "separate projection tails")
            row = {"id": f"{prefix}-{idx}", "spatial_dimension": dimension,
                   "L": x["L"], "r": x["r"], "N": x["N"], "Lambda": str(x["Lambda"]),
                   "method": kind, "source": source, "exact": y,
                   "decimal_display_only": {k: dec(v, 20) for k, v in y.items()},
                   "positive_lower_bound": F(y["B_L"]) > 0,
                   "status": "positive certificate" if F(y["B_L"]) > 0 else "no positive gap from this certificate",
                   "full_physical_matrix_assembled": whole,
                   "physical_window_dimension": 63 if whole else None,
                   "restricted_optimization_variables": 2 if kind == "restricted rank-one dual" else None,
                   "restricted_scalar_inequalities": None if whole else 3,
                   "improved_projection_budget": x.get("improved"),
                   "optimization_claim": "exact restricted optimum" if kind == "restricted rank-one dual" else "feasible exact dual witness; no optimum claimed"}
            rows.append(row)
    return {"schema_version": 1, "energy_units": "G=H/kappa", "rows": rows,
            "scope": "Finite exact arithmetic; 3D full operator PSD requires the linked analytic proof"}


def markdown(data):
    out = ["# 有限证书汇总账本", "",
           "[解释与计算规模](../docs/RESULTS.md) · [准确分数 JSON](finite_certificates.json)", "",
           "小数仅用于阅读，认证值以 JSON 中的准确分数为准。二维完整矩阵和三维受限对偶分开标记。", "",
           "| ID | 空间维数 | L | r | N | Lambda | 计算类型 | 结果 |",
           "| --- | ---: | ---: | --- | ---: | --- | --- | --- |"]
    for x in data["rows"]:
        if x["full_physical_matrix_assembled"]:
            name = "完整 63 维物理矩阵"
        elif x["method"] == "restricted rank-one dual":
            name = "2变量/3标量受限对偶"
        else:
            name = "固定参数见证（"+("改进投影预算" if x["improved_projection_budget"] else "旧投影预算")+"）"
        status = "正下界" if x["positive_lower_bound"] else "未得正下界"
        out.append(f"| {x['id']} | {x['spatial_dimension']} | {x['L']} | {x['r']} | {x['N']} | {x['Lambda']} | {name} | {status} |")
    out += ["", "## 总能与误差预算", "",
            "| ID | s_A | ell_A | U | epsilon_0 | epsilon_1 | d_0 | B_L |",
            "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for x in data["rows"]:
        out.append("| "+x["id"]+" | "+" | ".join(dec(x["exact"][k]) for k in FIELDS)+" |")
    out += ["", "## 原始来源", ""]
    for x in data["rows"]:
        out.append(f"- {x['id']}: [{x['source']}](../{x['source']})。")
    out += ["", "此表汇总所链接原始账本的16行。开放方格的装配基准、二维CLI粗二分日志、高阶未展开的尺寸计划和解析谱区间另保留在legacy中，不作为这里的额外完整周期实例。", ""]
    return "\n".join(out)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    data = ledger()
    files = {"results/finite_certificates.json": json.dumps(data, ensure_ascii=False, indent=2)+"\n",
             "results/finite_certificates.md": markdown(data)}
    for name, content in files.items():
        path = ROOT/name
        if args.check:
            require(path.read_text(encoding="utf-8") == content, "generated table changed: "+name)
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(content, encoding="utf-8")
    print(json.dumps({"status": "PASS", "rows": len(data["rows"]),
                      "positive_rows": sum(x["positive_lower_bound"] for x in data["rows"]),
                      "negative_rows_preserved": sum(not x["positive_lower_bound"] for x in data["rows"]),
                      "mode": "check" if args.check else "write"}))


if __name__ == "__main__":
    main()
