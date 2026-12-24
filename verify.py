#!/usr/bin/env python3
"""Zero-dependency verifier for PC-015537 (axial heating partition in 3D RMHD)."""

import gzip
import hashlib
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
MANIFEST_PATH = os.path.join(DATA_DIR, "manifest.json")

EXPECTED_L = (3, 5, 8, 12)
EXPECTED_ETA = (0.001, 0.003)
SEVEN_SIXTHS = 7.0 / 6.0


def fail(msg):
    print(f"FAIL: {msg}", file=sys.stderr)
    sys.exit(1)


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def load_verified_manifest():
    if not os.path.isfile(MANIFEST_PATH):
        fail(f"missing manifest: {MANIFEST_PATH}")
    with open(MANIFEST_PATH, "r", encoding="utf-8") as f:
        manifest = json.load(f)
    if manifest.get("problem_id") != "PC-015537":
        fail(f"unexpected manifest problem_id: {manifest.get('problem_id')}")
    files = manifest.get("files")
    if not isinstance(files, list) or len(files) != 10:
        fail(f"expected 10 files in manifest, got {len(files) if isinstance(files, list) else 'non-list'}")

    payloads = {}
    for entry in files:
        fname = entry["file"]
        fpath = os.path.join(DATA_DIR, fname)
        if not os.path.isfile(fpath):
            fail(f"missing data file: {fname}")
        comp = open(fpath, "rb").read()
        if len(comp) != entry["compressed_bytes"]:
            fail(f"{fname}: compressed byte count mismatch ({len(comp)} != {entry['compressed_bytes']})")
        chash = sha256_bytes(comp)
        if chash != entry["compressed_sha256"]:
            fail(f"{fname}: compressed SHA-256 mismatch ({chash} != {entry['compressed_sha256']})")
        try:
            raw = gzip.decompress(comp)
        except Exception as exc:
            fail(f"{fname}: gzip decompress failed: {exc}")
        if len(raw) != entry["uncompressed_bytes"]:
            fail(f"{fname}: uncompressed byte count mismatch ({len(raw)} != {entry['uncompressed_bytes']})")
        rhash = sha256_bytes(raw)
        if rhash != entry["uncompressed_sha256"]:
            fail(f"{fname}: uncompressed SHA-256 mismatch ({rhash} != {entry['uncompressed_sha256']})")
        payloads[entry["uncompressed_name"]] = raw
    return payloads


def main():
    payloads = load_verified_manifest()
    print(f"manifest: OK ({len(payloads)} files SHA-256 and byte-count verified)")

    prob = json.loads(payloads["problem.json"].decode("utf-8"))
    if prob.get("id") != "PC-015537" or prob.get("no") != 15537:
        fail(f"unexpected problem metadata: id={prob.get('id')} no={prob.get('no')}")

    # Verify solver contains the IF-SSPRK3 integrating-factor structure yielding 7/6 linear damping
    cpp = payloads["solve.cpp"].decode("utf-8")
    for snippet in (
        "apply_diff(Omega.data(), cfg.nu,  dt, true);",
        "apply_diff(A.data(),     cfg.eta, dt, false);",
        "0.75 * A0[off + i][0] + 0.25 * a1r",
        "(1.0/3.0) * e_a1 * A0[off + i][0] + (2.0/3.0) * e_ah * (A[off + i][0] + dt * rhsA[off + i][0])",
    ):
        if snippet not in cpp:
            fail(f"solve.cpp missing expected IF-SSPRK3 code snippet: {snippet}")
    print("solver_source: OK (solve.cpp IF-SSPRK3 integrating-factor structure confirmed)")

    records = {}
    for task_id in range(8):
        name = f"results_{task_id}.json"
        if name not in payloads:
            fail(f"missing shard payload: {name}")
        d = json.loads(payloads[name].decode("utf-8"))
        if d.get("pc") != "PC-15537":
            fail(f"{name}: unexpected pc={d.get('pc')}")
        if d.get("task_id") != task_id:
            fail(f"{name}: task_id mismatch ({d.get('task_id')} != {task_id})")
        if d.get("status") != "ok":
            fail(f"{name}: status is not ok ({d.get('status')})")

        pr = d["params"]
        st = d["stats"]
        q = d["q_per_slab"]
        nheat = d["nheat"]

        exp_eta = EXPECTED_ETA[task_id // 4]
        exp_L = EXPECTED_L[task_id % 4]
        if pr["nx"] != 96 or pr["ny"] != 96 or pr["nz"] != 64:
            fail(f"{name}: unexpected grid {pr['nx']}x{pr['ny']}x{pr['nz']}")
        if abs(pr["L"] - exp_L) > 1e-12:
            fail(f"{name}: L={pr['L']} != expected {exp_L}")
        if abs(pr["eta"] - exp_eta) > 1e-12 or abs(pr["nu"] - exp_eta) > 1e-12:
            fail(f"{name}: eta={pr['eta']}, nu={pr['nu']} != expected {exp_eta}")
        if abs(pr["Pm"] - 1.0) > 1e-12:
            fail(f"{name}: Pm={pr['Pm']} != 1.0")
        if abs(pr["Rm_axial"] - exp_L / exp_eta) > 1e-4:
            fail(f"{name}: Rm_axial={pr['Rm_axial']} != {exp_L / exp_eta}")
        if pr["t_end"] < 160.0 - 1e-9 or abs(pr["t_stat"] - 35.0) > 1e-12:
            fail(f"{name}: unexpected time window t_end={pr['t_end']} t_stat={pr['t_stat']}")
        if abs(pr["v_p"] - 0.05) > 1e-12 or abs(pr["tau_c"] - 30.0) > 1e-12 or pr["seed"] != 155315:
            fail(f"{name}: unexpected driver/seed parameters")
        if nheat != 251 or len(q) != 64:
            fail(f"{name}: unexpected nheat={nheat} or len(q_per_slab)={len(q)}")
        if not all(isinstance(v, (int, float)) and math.isfinite(v) and v >= 0.0 for v in q):
            fail(f"{name}: invalid q_per_slab values")

        # Exact consistency checks between q_per_slab, stats, and time_series
        q_sum = sum(q)
        if abs(q_sum - st["Q_mean"]) > 1e-10:
            fail(f"{name}: sum(q_per_slab)={q_sum:.12e} != Q_mean={st['Q_mean']:.12e}")
        if abs((st["Q_eta_mean"] + st["Q_nu_mean"]) - st["Q_mean"]) > 1e-10:
            fail(f"{name}: Q_eta + Q_nu != Q_mean")
        if abs((st["Q_eta_mean"] / st["Q_mean"]) - st["ohmic_fraction"]) > 1e-9:
            fail(f"{name}: ohmic_fraction mismatch")

        ts = d["time_series"]
        if not ts or abs(ts[-1]["t"] - 160.0) > 1e-9:
            fail(f"{name}: time_series did not reach t=160.0")
        win = [r for r in ts if r["t"] >= pr["t_stat"] - 1e-12]
        if len(win) != nheat:
            fail(f"{name}: stationary window count {len(win)} != nheat {nheat}")
        Q_ts = sum(r["Q_eta"] + r["Q_nu"] for r in win) / len(win)
        Qe_ts = sum(r["Q_eta"] for r in win) / len(win)
        Qn_ts = sum(r["Q_nu"] for r in win) / len(win)
        S_ts = sum(r["S_in"] for r in win) / len(win)
        dt_win = win[-1]["t"] - win[0]["t"]
        dEdt_ts = ((win[-1]["Ek"] + win[-1]["Em"]) - (win[0]["Ek"] + win[0]["Em"])) / dt_win
        eb_ts = abs(S_ts - Q_ts - dEdt_ts) / Q_ts

        for label, a, b in (
            ("Q_mean", Q_ts, st["Q_mean"]),
            ("Q_eta_mean", Qe_ts, st["Q_eta_mean"]),
            ("Q_nu_mean", Qn_ts, st["Q_nu_mean"]),
            ("S_in_mean", S_ts, st["S_in_mean"]),
            ("dEdt_window", dEdt_ts, st["dEdt_window"]),
            ("energy_balance_rel_err", eb_ts, st["energy_balance_rel_err"]),
        ):
            if abs(a - b) > 1e-7:
                fail(f"{name}: recomputed {label}={a:.12e} != stored {b:.12e}")

        # IF-SSPRK3 effective damping diagnostic: S_in / (Q + dE/dt) ~ 7/6
        sin_ratio = st["S_in_mean"] / (st["Q_mean"] + st["dEdt_window"])
        if abs(sin_ratio - SEVEN_SIXTHS) > 0.015:
            fail(f"{name}: S_in/(Q+dEdt)={sin_ratio:.6f} deviates from 7/6={SEVEN_SIXTHS:.6f} by > 0.015")

        # Axial heating partition metrics (trapezoidal dz weights already in q_per_slab)
        nz = len(q)
        L = pr["L"]
        dz = L / (nz - 1)
        qd = [q[j] / (0.5 * dz if (j == 0 or j == nz - 1) else dz) for j in range(nz)]
        f_end1 = (q[0] + q[-1]) / q_sum
        f_10pct = sum(q[j] for j in range(nz) if (j * dz / L <= 0.10 + 1e-12) or (j * dz / L >= 0.90 - 1e-12)) / q_sum
        q_edge = 0.5 * (qd[0] + qd[-1])
        q_mid = 0.5 * (qd[nz // 2 - 1] + qd[nz // 2])
        edge_to_mid = q_edge / q_mid

        records[(exp_eta, exp_L)] = {
            "task_id": task_id,
            "L": exp_L,
            "eta": exp_eta,
            "Q_mean": st["Q_mean"],
            "ohmic": st["ohmic_fraction"],
            "f_end1": f_end1,
            "f_10pct": f_10pct,
            "edge_to_mid": edge_to_mid,
            "sin_ratio": sin_ratio,
        }

    # Monotonicity checks across L and eta
    for eta in EXPECTED_ETA:
        seq = [records[(eta, L)] for L in EXPECTED_L]
        for key in ("f_end1", "f_10pct", "edge_to_mid"):
            if not all(seq[i][key] < seq[i + 1][key] for i in range(len(seq) - 1)):
                fail(f"eta={eta}: {key} not strictly increasing with L: {[r[key] for r in seq]}")
        if not all(seq[i]["ohmic"] > seq[i + 1]["ohmic"] for i in range(len(seq) - 1)):
            fail(f"eta={eta}: ohmic_fraction not strictly decreasing with L")

    for L in EXPECTED_L:
        lo = records[(0.001, L)]
        hi = records[(0.003, L)]
        for key in ("f_end1", "f_10pct", "edge_to_mid"):
            if not (lo[key] < hi[key]):
                fail(f"L={L}: {key} did not increase from eta=0.001 to 0.003")
        if not (lo["ohmic"] > hi["ohmic"]):
            fail(f"L={L}: ohmic_fraction did not decrease from eta=0.001 to 0.003")

    mean_sr = sum(r["sin_ratio"] for r in records.values()) / len(records)
    print("results: OK (8/8 shards, t_end=160.0, nheat=251, exact time-series & slab-sum consistency)")
    print(f"if_ssprk3_damping: OK (mean S_in/(Q+dE/dt) = {mean_sr:.6f}, theoretical 7/6 = {SEVEN_SIXTHS:.6f}, diff = {mean_sr - SEVEN_SIXTHS:+.6f})")
    print("table: task  L    eta     Q_mean      ohmic   f_end1  f_10pct  edge/mid  S/(Q+dE/dt)")
    for eta in EXPECTED_ETA:
        for L in EXPECTED_L:
            r = records[(eta, L)]
            print(
                f"       {r['task_id']:4d}  {r['L']:2d}  {r['eta']:.3f}  "
                f"{r['Q_mean']:.6e}  {r['ohmic']:.4f}  {r['f_end1']:.4f}   "
                f"{r['f_10pct']:.4f}    {r['edge_to_mid']:6.2f}     {r['sin_ratio']:.6f}"
            )
    print("monotonicity: OK (f_end1, f_10pct, edge/mid strictly increase with L and eta; ohmic decreases)")
    print("PASS: PC-015537 verification succeeded")


if __name__ == "__main__":
    main()
