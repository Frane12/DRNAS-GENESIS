#!/usr/bin/env python3
"""Audit only archived diagnostics and reporting AST; never execute the NS solver.

Run with no arguments beside unified_original.py and unified_corrected.py, or
provide --original, --corrected, --trace (repeatable), and --output paths.
Trace directories must include their original summary.json beside trace.json.
"""
import argparse
import ast
import copy
import hashlib
import json
from pathlib import Path
import py_compile

import numpy as np


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dump(node):
    return ast.dump(node, include_attributes=False)


def is_out_assignment(node):
    return isinstance(node, ast.Assign) and any(
        isinstance(t, ast.Name) and t.id == "out" for t in node.targets
    )


def summary_nodes(tree):
    start = next(
        i for i, node in enumerate(tree.body)
        if isinstance(node, ast.Assign) and any(
            isinstance(t, ast.Name) and t.id == "t" for t in node.targets
        )
    )
    end = next(
        i for i, node in enumerate(tree.body) if i >= start
        and isinstance(node, ast.Assign) and any(
            isinstance(t, ast.Subscript)
            and isinstance(t.value, ast.Name) and t.value.id == "out"
            and isinstance(t.slice, ast.Constant)
            and t.slice.value == "tail_screen_pass"
            for t in node.targets
        )
    )
    nodes = tree.body[start:end+1]
    forbidden = {"nl", "rhs", "diag", "quantile", "fft", "phys", "rfftn", "irfftn"}
    for node in nodes:
        for item in ast.walk(node):
            if isinstance(item, ast.Call) and isinstance(item.func, ast.Name):
                assert item.func.id not in forbidden, item.func.id
    return nodes


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original", type=Path, default=here/"unified_original.py")
    parser.add_argument("--corrected", type=Path, default=here/"unified_corrected.py")
    parser.add_argument("--trace", type=Path, action="append")
    parser.add_argument("--output", type=Path, default=here/"sign_audit.json")
    args = parser.parse_args()
    traces = args.trace or [
        here.parent/"audit_runs"/"trace_151243219061"/"trace.json",
        here.parent/"audit_runs"/"trace_151243219105"/"trace.json",
    ]
    original = ast.parse(args.original.read_text())
    corrected = ast.parse(args.corrected.read_text())
    original_functions = {n.name:n for n in original.body if isinstance(n, ast.FunctionDef)}
    corrected_functions = {n.name:n for n in corrected.body if isinstance(n, ast.FunctionDef)}
    function_checks = {
        name:dump(node) == dump(corrected_functions[name])
        for name, node in original_functions.items()
    }
    assert all(function_checks.values()), function_checks
    loop_original = next(n for n in original.body if isinstance(n, ast.For)
                         and isinstance(n.target, ast.Name) and n.target.id == "i")
    loop_corrected = next(n for n in corrected.body if isinstance(n, ast.For)
                          and isinstance(n.target, ast.Name) and n.target.id == "i")
    assert dump(loop_original) == dump(loop_corrected)

    # Reverse only the declared reporting edits, then compare the entire AST.
    normalized = copy.deepcopy(corrected)
    normalized.body = [n for n in normalized.body
                       if not (isinstance(n, ast.FunctionDef)
                               and n.name == "reserve_sign_summary")]
    out_node = next(n for n in normalized.body if is_out_assignment(n))
    out_node.value.keywords = [k for k in out_node.value.keywords
                              if k.arg not in {"schema_version", "reserve_sign_policy"}]
    original_negative = next(k for n in ast.walk(original) if isinstance(n, ast.Call)
                             for k in n.keywords if k.arg == "negative_reserve_samples")
    replacements = 0
    for node in ast.walk(normalized):
        if not isinstance(node, ast.Call):
            continue
        for index, keyword in enumerate(node.keywords):
            if keyword.arg is None and isinstance(keyword.value, ast.Call):
                fun = keyword.value.func
                if isinstance(fun, ast.Name) and fun.id == "reserve_sign_summary":
                    node.keywords[index] = copy.deepcopy(original_negative)
                    replacements += 1
    assert replacements == 1
    assert dump(normalized) == dump(original), "An undeclared code change was found"
    py_compile.compile(str(args.corrected), doraise=True)

    # Compile only the added pure helper and summary blocks. No solver imports,
    # grid construction, initial conditions, or integration loop are executed.
    helper_tree = ast.Module(body=[copy.deepcopy(corrected_functions["reserve_sign_summary"])],
                             type_ignores=[])
    helper_env = {}
    exec(compile(ast.fix_missing_locations(helper_tree), str(args.corrected), "exec"), helper_env)
    helper = helper_env["reserve_sign_summary"]
    blocks = {
        "original":compile(ast.fix_missing_locations(ast.Module(
            body=copy.deepcopy(summary_nodes(original)), type_ignores=[])),
            str(args.original), "exec"),
        "corrected":compile(ast.fix_missing_locations(ast.Module(
            body=copy.deepcopy(summary_nodes(corrected)), type_ignores=[])),
            str(args.corrected), "exec"),
    }
    results = []
    new_cut_keys = (
        "raw_negative_reserve_samples", "positive_reserve_samples",
        "near_zero_reserve_samples", "max_reserve_sign_tolerance",
    )
    for trace_path in traces:
        trace_path = trace_path.resolve()
        summary_path = trace_path.with_name("summary.json")
        input_hashes = {"trace":sha256(trace_path), "summary":sha256(summary_path)}
        rows = json.loads(trace_path.read_text())
        recorded = json.loads(summary_path.read_text())
        reports = {}
        for label, block in blocks.items():
            env = {k:recorded[k] for k in ("n", "dt", "T", "nu", "case", "seed", "hstar")}
            env.update(np=np, rows=rows, cuts=rows[0]["cuts"], reserve_sign_summary=helper)
            exec(block, env)
            reports[label] = env["out"]
        old, new = reports["original"], reports["corrected"]
        assert old == recorded, "Archived summary did not replay exactly"
        reverted = copy.deepcopy(new)
        reverted.pop("schema_version")
        reverted.pop("reserve_sign_policy")
        for before, after in zip(old["cuts"], reverted["cuts"]):
            for key in new_cut_keys:
                after.pop(key)
            after["negative_reserve_samples"] = before["negative_reserve_samples"]
        assert reverted == old, "A non-sign summary metric changed"
        cuts = []
        for index, (before, after) in enumerate(zip(old["cuts"], new["cuts"])):
            assert (after["negative_reserve_samples"] + after["positive_reserve_samples"]
                    + after["near_zero_reserve_samples"] == len(rows))
            assert after["raw_negative_reserve_samples"] == before["negative_reserve_samples"]
            first = rows[0]["cuts"][index]
            cuts.append({
                "K":after["K"],
                "samples":len(rows),
                **{k:after[k] for k in new_cut_keys},
                "negative_reserve_samples":after["negative_reserve_samples"],
                "removed_raw_negative_samples":(after["raw_negative_reserve_samples"]
                                                - after["negative_reserve_samples"]),
                "t0_D":first["D"],
                "t0_tolerance":1e-12+1e-10*max(abs(first["J"]), abs(first["d"])),
                "t0_sign_counts":helper([first]),
                "min_D_unchanged":after["min_D"],
                "signed_work_unchanged":after["signed_work"],
                "positive_work_unchanged":after["positive_work"],
                "max_defects_unchanged":after["max_defects"],
            })
        assert sha256(trace_path) == input_hashes["trace"]
        assert sha256(summary_path) == input_hashes["summary"]
        by_k = {c["K"]:c for c in cuts}
        assert by_k[6.0]["t0_sign_counts"]["raw_negative_reserve_samples"] == 1
        assert by_k[6.0]["t0_sign_counts"]["negative_reserve_samples"] == 0
        assert by_k[6.0]["t0_sign_counts"]["near_zero_reserve_samples"] == 1
        if recorded["nu"] == .001:
            assert by_k[2.0]["negative_reserve_samples"] == 7
            assert abs(by_k[2.0]["min_D_unchanged"] + 11.029023437500005) < 1e-12
        results.append({
            "trace_path":str(trace_path), "summary_path":str(summary_path),
            "input_sha256":input_hashes,
            "n":recorded["n"], "nu":recorded["nu"], "case":recorded["case"],
            "archived_summary_reproduced_exactly":True,
            "all_non_sign_summary_metrics_unchanged":True,
            "input_files_unchanged":True,
            "cuts":cuts,
        })
    output = {
        "schema_version":2,
        "scope":"Postprocessing of archived samples only; no new DNS executed",
        "reserve_sign_policy":{
            "atol":1e-12, "rtol":1e-10,
            "tolerance":"atol+rtol*max(abs(J),abs(d))",
            "note":"Sign inside tolerance is unresolved. This reporting tolerance is not a rigorous error bound; raw values and integrals are retained.",
        },
        "source_files":{
            "original":{"path":str(args.original.resolve()), "sha256":sha256(args.original)},
            "corrected":{"path":str(args.corrected.resolve()), "sha256":sha256(args.corrected)},
            "audit":{"path":str(Path(__file__).resolve()), "sha256":sha256(Path(__file__))},
        },
        "ast_checks":{
            "all_original_functions_unchanged":function_checks,
            "integration_loop_unchanged":True,
            "whole_module_unchanged_except_declared_reporting_edits":True,
        },
        "py_compile_pass":True,
        "cases":results,
    }
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False)+"\n")
    print(json.dumps({
        "output":str(args.output.resolve()),
        "ast_and_compile_pass":True,
        "cases":[{"n":c["n"], "nu":c["nu"], "cuts":[
            {k:v for k,v in cut.items() if k in {
                "K", "raw_negative_reserve_samples", "negative_reserve_samples",
                "near_zero_reserve_samples", "min_D_unchanged",
            }} for cut in c["cuts"]]} for c in results],
    }, indent=2))


if __name__ == "__main__":
    main()
