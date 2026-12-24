#!/usr/bin/env python3
"""Zero-dependency verifier for PC-015537 (revised exact IF-SSPRK3 RMHD suite)."""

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
    if not isinstance(files, list) or len(files) != 38:
        fail(f"expected 38 files in manifest, got {len(files) if isinstance(files, list) else 'non-list'}")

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


def check_pure_diffusion_integrator(cpp, unit_txt):
    # Confirm exact IF-SSPRK3 Stage-2 structure in archived C++ source
    for snippet in (
        "static void if_ssprk3_step(",
        "double e_oi = std::exp(+ho);",
        "double e_ai = std::exp(+ha);",
        "e_oh * (0.75 * Omega0[off + i][0] + 0.25 * Omega_v1[off + i][0])",
        "e_ah * (0.75 * A0[off + i][0] + 0.25 * A_v1[off + i][0])",
        "+ 0.25 * dt * e_ai * rhsA[off + i][0];",
        "(1.0 / 3.0) * e_a1 * A0[off + i][0]",
        "+ (2.0 / 3.0) * e_ah * (A[off + i][0] + dt * rhsA[off + i][0]);",
    ):
        if snippet not in cpp:
            fail(f"solve.cpp missing expected exact IF-SSPRK3 snippet: {snippet}")
    if "UNIT_TEST result: PASS" not in unit_txt:
        fail("archived unit_test_diffusion.txt did not pass")

    # Independent pure-Python verification of exact IF-SSPRK3 pure-diffusion damping exp(-h)
    # across modes spanning h in [1e-6, 4.0], plus comparison against old buggy scheme
    test_h = (1e-6, 1e-4, 1e-2, 0.1, 0.5, 1.0, 2.0, 3.638331, 4.0)
    max_err_1 = 0.0
    max_err_20 = 0.0
    max_buggy_formula_err = 0.0
    for h in test_h:
        # Exact scheme (v1-form and direct E(-dt/2)*(u1 + dt*L(u1)) form with L=0)
        u0 = 1.37 - 0.81j
        v1 = u0
        u1 = math.exp(-h) * v1
        u2 = math.exp(-0.5 * h) * (0.75 * u0 + 0.25 * v1)
        u3 = (1.0 / 3.0) * math.exp(-h) * u0 + (2.0 / 3.0) * math.exp(-0.5 * h) * u2
        exact = u0 * math.exp(-h)
        max_err_1 = max(max_err_1, abs(u3 - exact) / abs(exact))

        u2_dir = 0.75 * math.exp(-0.5 * h) * u0 + 0.25 * math.exp(+0.5 * h) * u1
        u3_dir = (1.0 / 3.0) * math.exp(-h) * u0 + (2.0 / 3.0) * math.exp(-0.5 * h) * u2_dir
        max_err_1 = max(max_err_1, abs(u3_dir - exact) / abs(exact))

        # 20-step pure diffusion
        u = u0
        for _ in range(20):
            v1s = u
            u2s = math.exp(-0.5 * h) * (0.75 * u + 0.25 * v1s)
            u = (1.0 / 3.0) * math.exp(-h) * u + (2.0 / 3.0) * math.exp(-0.5 * h) * u2s
        exact20 = u0 * math.exp(-20.0 * h)
        max_err_20 = max(max_err_20, abs(u - exact20) / abs(exact20))

        # Verify old buggy scheme damps by (5/6)e^{-h} + (1/6)e^{-2h}
        u2_old = math.exp(-0.5 * h) * (0.75 * u0 + 0.25 * u1)
        u3_old = (1.0 / 3.0) * math.exp(-h) * u0 + (2.0 / 3.0) * math.exp(-0.5 * h) * u2_old
        ref_old = u0 * ((5.0 / 6.0) * math.exp(-h) + (1.0 / 6.0) * math.exp(-2.0 * h))
        max_buggy_formula_err = max(max_buggy_formula_err, abs(u3_old - ref_old) / abs(ref_old))

    if max_err_1 > 1e-13 or max_err_20 > 1e-12 or max_buggy_formula_err > 1e-13:
        fail(f"pure diffusion check failed: err1={max_err_1:.3e} err20={max_err_20:.3e} old={max_buggy_formula_err:.3e}")
    return max_err_1, max_err_20, max_buggy_formula_err


def profile_metrics(q, L):
    nz = len(q)
    dz = L / (nz - 1)
    q_sum = sum(q)
    qd = [q[j] / (0.5 * dz if (j == 0 or j == nz - 1) else dz) for j in range(nz)]
    f_end1 = (q[0] + q[-1]) / q_sum
    f_10pct = sum(q[j] for j in range(nz) if (j * dz / L <= 0.10 + 1e-12) or (j * dz / L >= 0.90 - 1e-12)) / q_sum
    q_edge = 0.5 * (qd[0] + qd[-1])
    q_mid = 0.5 * (qd[nz // 2 - 1] + qd[nz // 2]) if (nz % 2 == 0) else qd[nz // 2]
    return f_end1, f_10pct, q_edge / q_mid


def integrate_interval_fraction(q, L, z_a, z_b):
    nz = len(q)
    dz = L / (nz - 1)
    q_sum = sum(q)
    qd = [q[j] / (0.5 * dz if (j == 0 or j == nz - 1) else dz) for j in range(nz)]
    total = 0.0
    for j in range(nz - 1):
        x0 = j * dz
        x1 = (j + 1) * dz
        lo = max(x0, z_a)
        hi = min(x1, z_b)
        if hi > lo:
            t0 = (lo - x0) / dz
            t1 = (hi - x0) / dz
            y0 = qd[j] * (1.0 - t0) + qd[j + 1] * t0
            y1 = qd[j] * (1.0 - t1) + qd[j + 1] * t1
            total += 0.5 * (y0 + y1) * (hi - lo)
    return total / q_sum


def interp_profile(vals, L, z):
    nz = len(vals)
    dz = L / (nz - 1)
    u = max(0.0, min(float(nz - 1), z / dz))
    j = min(nz - 2, int(u))
    t = u - j
    return vals[j] * (1.0 - t) + vals[j + 1] * t


def verify_run_consistency(name, d, expected_t_end=160.0, expected_t_stat=35.0):
    if d.get("pc") != "PC-15537":
        fail(f"{name}: unexpected pc={d.get('pc')}")
    if d.get("status") != "ok":
        fail(f"{name}: status is not ok ({d.get('status')})")
    if d.get("method") != "3D_RMHD_pseudospectral_2d_fd_z_exact_IF_SSPRK3":
        fail(f"{name}: unexpected method={d.get('method')}")

    pr = d["params"]
    st = d["stats"]
    q = d["q_per_slab"]
    qe = d["q_eta_per_slab"]
    qn = d["q_nu_per_slab"]
    Sz = d["Sz_per_slab"]
    nz = pr["nz"]
    if len(q) != nz or len(qe) != nz or len(qn) != nz or len(Sz) != nz:
        fail(f"{name}: slab array length mismatch")
    if abs(pr["t_end"] - expected_t_end) > 1e-6 or abs(pr["t_stat"] - expected_t_stat) > 1e-12:
        fail(f"{name}: unexpected time window t_end={pr['t_end']} t_stat={pr['t_stat']}")
    if not all(isinstance(v, (int, float)) and math.isfinite(v) and v >= 0.0 for v in q):
        fail(f"{name}: invalid q_per_slab values")
    for j in range(nz):
        if abs((qe[j] + qn[j]) - q[j]) > 1e-10:
            fail(f"{name}: slab {j} qe+qn != q")

    q_sum = sum(q)
    qe_sum = sum(qe)
    qn_sum = sum(qn)
    for label, a, b in (
        ("sum(q_per_slab)", q_sum, st["Q_mean"]),
        ("sum(q_eta_per_slab)", qe_sum, st["Q_eta_mean"]),
        ("sum(q_nu_per_slab)", qn_sum, st["Q_nu_mean"]),
        ("Q_nu_bnd_mean", qn[0] + qn[-1], st["Q_nu_bnd_mean"]),
        ("Sz[0]-Sz[-1]", Sz[0] - Sz[-1], st["S_in_mean"]),
    ):
        if abs(a - b) > 1e-9:
            fail(f"{name}: {label}={a:.12e} != stored {b:.12e}")

    ts = d["time_series"]
    if not ts or abs(ts[-1]["t"] - expected_t_end) > 1e-6:
        fail(f"{name}: time_series did not reach t={expected_t_end}")
    win = [r for r in ts if r["t"] >= pr["t_stat"] - 1e-12]
    if len(win) != d["nheat"]:
        fail(f"{name}: stationary window count {len(win)} != nheat {d['nheat']}")
    Q_ts = sum(r["Q_eta"] + r["Q_nu"] for r in win) / len(win)
    Qe_ts = sum(r["Q_eta"] for r in win) / len(win)
    Qn_ts = sum(r["Q_nu"] for r in win) / len(win)
    Qnb_ts = sum(r["Q_nu_bnd"] for r in win) / len(win)
    S_ts = sum(r["S_in"] for r in win) / len(win)
    dt_win = win[-1]["t"] - win[0]["t"]
    dEdt_ts = ((win[-1]["Ek"] + win[-1]["Em"]) - (win[0]["Ek"] + win[0]["Em"])) / dt_win
    eb_ts = abs(S_ts - Q_ts - dEdt_ts) / Q_ts
    sr_ts = S_ts / (Q_ts + dEdt_ts)

    for label, a, b in (
        ("Q_mean", Q_ts, st["Q_mean"]),
        ("Q_eta_mean", Qe_ts, st["Q_eta_mean"]),
        ("Q_nu_mean", Qn_ts, st["Q_nu_mean"]),
        ("Q_nu_bnd_mean", Qnb_ts, st["Q_nu_bnd_mean"]),
        ("S_in_mean", S_ts, st["S_in_mean"]),
        ("dEdt_window", dEdt_ts, st["dEdt_window"]),
        ("energy_balance_rel_err", eb_ts, st["energy_balance_rel_err"]),
        ("S_in_over_Q_plus_dEdt", sr_ts, st["S_in_over_Q_plus_dEdt"]),
    ):
        if abs(a - b) > 1e-7:
            fail(f"{name}: recomputed {label}={a:.12e} != stored {b:.12e}")


def main():
    payloads = load_verified_manifest()
    print(f"manifest: OK ({len(payloads)} files SHA-256 and byte-count verified)")

    prob = json.loads(payloads["problem.json"].decode("utf-8"))
    if prob.get("id") != "PC-015537" or prob.get("no") != 15537:
        fail(f"unexpected problem metadata: id={prob.get('id')} no={prob.get('no')}")

    cpp = payloads["solve.cpp"].decode("utf-8")
    unit_txt = payloads["unit_test_diffusion.txt"].decode("utf-8")
    err1, err20, err_old = check_pure_diffusion_integrator(cpp, unit_txt)
    print(
        f"pure_diffusion: OK (exact IF-SSPRK3: 1-step max_rel_err={err1:.3e}, "
        f"20-step={err20:.3e}; old buggy formula match={err_old:.3e}; C++ unit test PASS)"
    )

    # 1. Corrected 8 baseline runs
    records = {}
    baseline_data = {}
    for task_id in range(8):
        name = f"results_{task_id}.json"
        d = json.loads(payloads[name].decode("utf-8"))
        verify_run_consistency(name, d, 160.0, 35.0)
        pr = d["params"]
        st = d["stats"]
        exp_eta = EXPECTED_ETA[task_id // 4]
        exp_L = EXPECTED_L[task_id % 4]
        if pr["nx"] != 96 or pr["ny"] != 96 or pr["nz"] != 64:
            fail(f"{name}: unexpected grid")
        if abs(pr["L"] - exp_L) > 1e-12 or abs(pr["eta"] - exp_eta) > 1e-12 or abs(pr["nu"] - exp_eta) > 1e-12:
            fail(f"{name}: parameter mismatch")
        if abs(pr["rho_ratio"] - 1.0) > 1e-12 or pr["seed"] != 155315:
            fail(f"{name}: expected uniform baseline seed=155315")
        if abs(st["S_in_over_Q_plus_dEdt"] - 1.0) > 0.01:
            fail(f"{name}: S_in/(Q+dE/dt)={st['S_in_over_Q_plus_dEdt']:.6f} deviates from 1.0 by > 0.01")

        q = d["q_per_slab"]
        qe = d["q_eta_per_slab"]
        qn = d["q_nu_per_slab"]
        q_nb = [qe[j] + (0.0 if j in (0, len(q) - 1) else qn[j]) for j in range(len(q))]
        fe, f10, em = profile_metrics(q, exp_L)
        fe_nb, f10_nb, em_nb = profile_metrics(q_nb, exp_L)
        records[(exp_eta, exp_L)] = {
            "task_id": task_id,
            "L": exp_L,
            "eta": exp_eta,
            "Q_mean": st["Q_mean"],
            "ohmic": st["ohmic_fraction"],
            "f_end1": fe,
            "f_10pct": f10,
            "edge_to_mid": em,
            "fe_nb": fe_nb,
            "f10_nb": f10_nb,
            "em_nb": em_nb,
            "qnb_frac": st["Q_nu_bnd_mean"] / st["Q_mean"],
            "sin_ratio": st["S_in_over_Q_plus_dEdt"],
            "max_hh": pr["max_h_half_used"],
        }
        baseline_data[task_id] = d

    # Exact monotonicity checks
    for eta in EXPECTED_ETA:
        seq = [records[(eta, L)] for L in EXPECTED_L]
        for key in ("f_10pct", "edge_to_mid", "f10_nb"):
            if not all(seq[i][key] < seq[i + 1][key] for i in range(len(seq) - 1)):
                fail(f"eta={eta}: {key} not strictly increasing with L")
        if not all(seq[i]["ohmic"] > seq[i + 1]["ohmic"] for i in range(len(seq) - 1)):
            fail(f"eta={eta}: ohmic_fraction not strictly decreasing with L")
    seq003 = [records[(0.003, L)] for L in EXPECTED_L]
    for key in ("f_end1", "em_nb"):
        if not all(seq003[i][key] < seq003[i + 1][key] for i in range(len(seq003) - 1)):
            fail(f"eta=0.003: {key} not strictly increasing with L")
    for L in EXPECTED_L:
        lo, hi = records[(0.001, L)], records[(0.003, L)]
        for key in ("f_end1", "f_10pct", "edge_to_mid", "f10_nb", "em_nb"):
            if not (lo[key] < hi[key]):
                fail(f"L={L}: {key} did not increase from eta=0.001 to 0.003")
        if not (lo["ohmic"] > hi["ohmic"]):
            fail(f"L={L}: ohmic_fraction did not decrease from eta=0.001 to 0.003")

    mean_sr = sum(r["sin_ratio"] for r in records.values()) / len(records)
    max_sr_dev = max(abs(r["sin_ratio"] - 1.0) for r in records.values())
    print(f"baseline: OK (8/8 shards, exact energy balance mean S_in/(Q+dE/dt)={mean_sr:.6f}, max|dev|={max_sr_dev:.6f})")
    print("table: task  L    eta     Q_mean      ohmic   f_end1  f_10pct  edge/mid  Qnb/Q   S/(Q+dE/dt)  no_bnd_f10  no_bnd_e/m")
    for eta in EXPECTED_ETA:
        for L in EXPECTED_L:
            r = records[(eta, L)]
            print(
                f"       {r['task_id']:4d}  {r['L']:2d}  {r['eta']:.3f}  "
                f"{r['Q_mean']:.6e}  {r['ohmic']:.4f}  {r['f_end1']:.4f}   "
                f"{r['f_10pct']:.4f}    {r['edge_to_mid']:6.2f}  {r['qnb_frac']:.4f}     "
                f"{r['sin_ratio']:.6f}      {r['f10_nb']:.4f}      {r['em_nb']:6.2f}"
            )
    fe0 = records[(0.001, 3)]["f_end1"]
    fe1 = records[(0.001, 5)]["f_end1"]
    print(f"monotonicity: OK (f_10pct, edge/mid strictly rise and ohmic drops with L & eta; f_end1 tied within {fe0 - fe1:.6f} at eta=0.001 L=3 vs 5)")

    # 2. Multi-seed non-overlap across all 4 corners (3 independent seeds each)
    corner_specs = [(0, 3, 0.001), (3, 12, 0.001), (4, 3, 0.003), (7, 12, 0.003)]
    seed_stats = {}
    for tid, L, eta in corner_specs:
        tag = f"L{L}_e00{int(eta * 1000)}"
        vals = []
        for fn in (f"results_{tid}.json", f"s2_{tid}_{tag}.json", f"s3_{tid}_{tag}.json"):
            d = json.loads(payloads[fn].decode("utf-8"))
            verify_run_consistency(fn, d, 160.0, 35.0)
            if abs(d["stats"]["S_in_over_Q_plus_dEdt"] - 1.0) > 0.02:
                fail(f"{fn}: energy balance deviation > 0.02")
            fe, f10, em = profile_metrics(d["q_per_slab"], L)
            vals.append((d["stats"]["ohmic_fraction"], fe, f10, em))
        seed_stats[tid] = vals
    # Verify zero interval overlap along t0 < t4 < t3 < t7 for f_10pct, edge/mid, and reverse for ohmic
    for idx, label, asc in ((2, "f_10pct", True), (3, "edge/mid", True), (0, "ohmic", False)):
        order = (0, 4, 3, 7)
        for a, b in zip(order, order[1:]):
            va = [v[idx] for v in seed_stats[a]]
            vb = [v[idx] for v in seed_stats[b]]
            if asc and not (max(va) < min(vb)):
                fail(f"seed overlap for {label}: task {a} max={max(va):.4f} >= task {b} min={min(vb):.4f}")
            if (not asc) and not (min(va) > max(vb)):
                fail(f"seed overlap for {label}: task {a} min={min(va):.4f} <= task {b} max={max(vb):.4f}")
    print("seeds: OK (3 independent seeds x 4 corners; zero min-max overlap in f_10pct, edge/mid, and ohmic)")

    # 3. Convergence suite (axial, horizontal, joint 3D, time-step; plus honest audit of refz_0_L3_e001)
    clean_conv = (
        "refz_1_L5_e001.json",
        "refz_3_L12_e001.json",
        "refz_4_L3_e003.json",
        "refz_7_L12_e003.json",
        "refxy_0_L3_e001.json",
        "refxy_3_L12_e001.json",
        "refxy_4_L3_e003.json",
        "refxy_7_L12_e003.json",
        "refxyz_7_L12_e003.json",
        "reft_7_L12_e003.json",
    )
    for fn in clean_conv:
        d = json.loads(payloads[fn].decode("utf-8"))
        verify_run_consistency(fn, d, 160.0, 35.0)
        if abs(d["stats"]["S_in_over_Q_plus_dEdt"] - 1.0) > 0.02:
            fail(f"{fn}: S_in/(Q+dE/dt)={d['stats']['S_in_over_Q_plus_dEdt']:.4f} > 2% from 1.0")
    # Also verify integrity of diagnosed refz_0_L3_e001 boundary-ringing runs
    for fn in ("refz_0_L3_e001.json", "refz_0_L3_e001_nz96.json", "refz_0_L3_e001_cfl0175.json"):
        d = json.loads(payloads[fn].decode("utf-8"))
        verify_run_consistency(fn, d, 160.0, 35.0)
    em_z7 = profile_metrics(json.loads(payloads["refz_7_L12_e003.json"].decode("utf-8"))["q_per_slab"], 12.0)[2]
    em_b7 = records[(0.003, 12)]["edge_to_mid"]
    if abs(em_z7 - em_b7) / em_b7 > 0.02:
        fail(f"task 7 axial convergence mismatch: {em_z7:.4f} vs {em_b7:.4f}")
    print(f"convergence: OK (10/10 clean refinements within 2% energy closure; task 7 edge/mid 64->{em_b7:.2f} vs 128->{em_z7:.2f}; 3 refz_0 odd-even diagnostic runs archived & verified)")

    # 4. Published-geometry mapping (50 Mm loop, VAL C / C7 h_ch=2.15 Mm, dTR=0.66 Mm from b=0.3 Mm)
    fch_e = 2.15 / 50.0
    ftr_e = 0.66 / 50.0
    print("solar_mapping_50Mm: task  L    eta     f_ch     f_TR      f_c   Fc/Fph(Sz)")
    for tid in (0, 3, 4, 7):
        d = baseline_data[tid]
        L = d["params"]["L"]
        z1 = fch_e * L
        z2 = (fch_e + ftr_e) * L
        q = d["q_per_slab"]
        Sz = d["Sz_per_slab"]
        fch = integrate_interval_fraction(q, L, 0.0, z1) + integrate_interval_fraction(q, L, L - z1, L)
        ftr = integrate_interval_fraction(q, L, z1, z2) + integrate_interval_fraction(q, L, L - z2, L - z1)
        fc = integrate_interval_fraction(q, L, z2, L - z2)
        fcp = (interp_profile(Sz, L, z2) - interp_profile(Sz, L, L - z2)) / (Sz[0] - Sz[-1])
        if abs((fch + ftr + fc) - 1.0) > 1e-12 or abs(fcp - fc) > 0.01:
            fail(f"task {tid}: solar mapping inconsistency sum={fch+ftr+fc:.6f} fcp={fcp:.4f} fc={fc:.4f}")
        print(f"                    {tid:4d}  {L:2d}  {d['params']['eta']:.3f}   {fch:.4f}   {ftr:.4f}   {fc:.4f}       {fcp:.4f}")

    # 5. Direct 3D stratified RMHD runs (L=10, 96x96x128, h_ch=0.5, w_tr=0.20)
    z1_s = 0.5 - 1.0986122887 * 0.20
    z2_s = 0.5 + 1.0986122887 * 0.20
    print("stratified_3d: run                      R   visc      f_ch     f_TR      f_c   Fc/Fph(Sz)  q/rho_peak_d  T_peak(K)  S/(Q+dE)")
    for fn, tend, tstat in (
        ("strat_R1_uniform.json", 200.0, 60.0),
        ("strat_R10_constnu.json", 200.0, 60.0),
        ("strat_R50_constnu.json", 200.0, 60.0),
        ("strat_R50_constmu.json", 200.0, 60.0),
        ("strat_R50_constmu_t400.json", 400.0, 80.0),
        ("strat_R50_constmu_e001.json", 240.0, 60.0),
    ):
        d = json.loads(payloads[fn].decode("utf-8"))
        verify_run_consistency(fn, d, tend, tstat)
        p = d["params"]
        L = p["L"]
        q = d["q_per_slab"]
        Sz = d["Sz_per_slab"]
        r0 = d["rho0_per_slab"]
        T_k = d["T_K_per_slab"]
        fch = integrate_interval_fraction(q, L, 0.0, z1_s) + integrate_interval_fraction(q, L, L - z1_s, L)
        ftr = integrate_interval_fraction(q, L, z1_s, z2_s) + integrate_interval_fraction(q, L, L - z2_s, L - z1_s)
        fc = integrate_interval_fraction(q, L, z2_s, L - z2_s)
        fcp = (interp_profile(Sz, L, z2_s) - interp_profile(Sz, L, L - z2_s)) / (Sz[0] - Sz[-1])
        if abs((fch + ftr + fc) - 1.0) > 1e-12 or abs(fcp - fc) > 0.02:
            fail(f"{fn}: stratified mapping mismatch fcp={fcp:.4f} fc={fc:.4f}")
        nz = len(q)
        dz = L / (nz - 1)
        qpn = [(q[j] / (0.5 * dz if j in (0, nz - 1) else dz)) / r0[j] for j in range(nz)]
        jp = max(range(nz), key=lambda j: qpn[j])
        d_peak = min(jp * dz, L - jp * dz)
        print(
            f"               {fn:25s} {p['rho_ratio']:4.1f} {p['visc_mode']:8s}  "
            f"{fch:.4f}   {ftr:.4f}   {fc:.4f}       {fcp:.4f}         {d_peak:.3f}   {T_k[jp]:.2e}    {d['stats']['S_in_over_Q_plus_dEdt']:.4f}"
        )

    print("PASS: PC-015537 verification succeeded")


if __name__ == "__main__":
    main()
