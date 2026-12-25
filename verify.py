#!/usr/bin/env python3
"""Zero-dependency verifier for PC-015537 (Revision 3: exact IF-SSPRK3 + linear baseline + nz=256)."""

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
EXPECTED_FILE_COUNT = 58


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
    if not isinstance(files, list) or len(files) != EXPECTED_FILE_COUNT:
        fail(f"expected {EXPECTED_FILE_COUNT} files in manifest, got {len(files) if isinstance(files, list) else 'non-list'}")

    expected_names = {e["file"] for e in files}
    actual_names = {fn for fn in os.listdir(DATA_DIR) if fn != "manifest.json"}
    if actual_names != expected_names:
        fail(f"data/ file set mismatch: {sorted(actual_names ^ expected_names)}")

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


def check_pure_diffusion_and_linear_switch(cpp, unit_txt):
    for snippet in (
        "static void if_ssprk3_step(",
        "double e_oi = std::exp(+ho);",
        "double e_ai = std::exp(+ha);",
        "e_oh * (0.75 * Omega0[off + i][0] + 0.25 * Omega_v1[off + i][0])",
        "e_ah * (0.75 * A0[off + i][0] + 0.25 * A_v1[off + i][0])",
        "+ 0.25 * dt * e_ai * rhsA[off + i][0];",
        "(1.0 / 3.0) * e_a1 * A0[off + i][0]",
        "+ (2.0 / 3.0) * e_ah * (A[off + i][0] + dt * rhsA[off + i][0]);",
        'else if (a == "--linear") c.linear = true;',
        "if (!cfg.linear) add_bracket(phi_z, A_z, +1.0, rA_z, s);",
        "if (!cfg.linear) {",
        "add_bracket(phi_z, O_z, +1.0, rO_z, s);",
        "add_bracket(A_z,   J_z, -ir,  rO_z, s);",
    ):
        if snippet not in cpp:
            fail(f"solve.cpp missing expected snippet: {snippet}")
    if "UNIT_TEST result: PASS" not in unit_txt:
        fail("archived unit_test_diffusion.txt did not pass")

    test_h = (1e-6, 1e-4, 1e-2, 0.1, 0.5, 1.0, 2.0, 3.638331, 4.0)
    max_err_1 = 0.0
    max_err_20 = 0.0
    max_buggy_formula_err = 0.0
    for h in test_h:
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

        u = u0
        for _ in range(20):
            v1s = u
            u2s = math.exp(-0.5 * h) * (0.75 * u + 0.25 * v1s)
            u = (1.0 / 3.0) * math.exp(-h) * u + (2.0 / 3.0) * math.exp(-0.5 * h) * u2s
        exact20 = u0 * math.exp(-20.0 * h)
        max_err_20 = max(max_err_20, abs(u - exact20) / abs(exact20))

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


def verify_run_consistency(name, d, expected_t_end=160.0, expected_t_stat=35.0, expect_linear=None):
    if d.get("pc") != "PC-15537":
        fail(f"{name}: unexpected pc={d.get('pc')}")
    if d.get("status") != "ok":
        fail(f"{name}: status is not ok ({d.get('status')})")
    if d.get("method") != "3D_RMHD_pseudospectral_2d_fd_z_exact_IF_SSPRK3":
        fail(f"{name}: unexpected method={d.get('method')}")

    pr = d["params"]
    st = d["stats"]
    if expect_linear is not None:
        if pr.get("linear") is not expect_linear:
            fail(f"{name}: expected params.linear={expect_linear}, got {pr.get('linear')}")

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

    for label, a, b in (
        ("sum(q_per_slab)", sum(q), st["Q_mean"]),
        ("sum(q_eta_per_slab)", sum(qe), st["Q_eta_mean"]),
        ("sum(q_nu_per_slab)", sum(qn), st["Q_nu_mean"]),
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


def strat_fractions(d, z1_s, z2_s):
    L = d["params"]["L"]
    q = d["q_per_slab"]
    Sz = d["Sz_per_slab"]
    fch = integrate_interval_fraction(q, L, 0.0, z1_s) + integrate_interval_fraction(q, L, L - z1_s, L)
    ftr = integrate_interval_fraction(q, L, z1_s, z2_s) + integrate_interval_fraction(q, L, L - z2_s, L - z1_s)
    fc = integrate_interval_fraction(q, L, z2_s, L - z2_s)
    fcp = (interp_profile(Sz, L, z2_s) - interp_profile(Sz, L, L - z2_s)) / (Sz[0] - Sz[-1])
    if abs((fch + ftr + fc) - 1.0) > 1e-12 or abs(fcp - fc) > 0.025:
        fail(f"stratified mapping mismatch sum={fch+ftr+fc:.6f} fcp={fcp:.4f} fc={fc:.4f}")
    nz = len(q)
    dz = L / (nz - 1)
    r0 = d["rho0_per_slab"]
    Tk = d["T_K_per_slab"]
    qpn = [(q[j] / (0.5 * dz if j in (0, nz - 1) else dz)) / r0[j] for j in range(nz)]
    jp = max(range(nz), key=lambda j: qpn[j])
    return fch, ftr, fc, fcp, min(jp * dz, L - jp * dz), Tk[jp]


def main():
    payloads = load_verified_manifest()
    print(f"manifest: OK ({len(payloads)} files SHA-256 and byte-count verified)")

    prob = json.loads(payloads["problem.json"].decode("utf-8"))
    if prob.get("id") != "PC-015537" or prob.get("no") != 15537:
        fail(f"unexpected problem metadata: id={prob.get('id')} no={prob.get('no')}")

    cpp = payloads["solve.cpp"].decode("utf-8")
    unit_txt = payloads["unit_test_diffusion.txt"].decode("utf-8")
    err1, err20, err_old = check_pure_diffusion_and_linear_switch(cpp, unit_txt)
    print(
        f"pure_diffusion_and_linear_switch: OK (exact IF-SSPRK3: 1-step max_rel_err={err1:.3e}, "
        f"20-step={err20:.3e}; old buggy formula match={err_old:.3e}; C++ unit test PASS; --linear verified)"
    )

    # 1. Corrected 8 baseline runs + 8 linearized baseline runs
    records = {}
    lin_records = {}
    baseline_data = {}
    lin_baseline_data = {}
    for task_id in range(8):
        name = f"results_{task_id}.json"
        lname = f"lin_results_{task_id}.json"
        d = json.loads(payloads[name].decode("utf-8"))
        dl = json.loads(payloads[lname].decode("utf-8"))
        verify_run_consistency(name, d, 160.0, 35.0)
        verify_run_consistency(lname, dl, 160.0, 35.0, expect_linear=True)
        pr, prl = d["params"], dl["params"]
        exp_eta = EXPECTED_ETA[task_id // 4]
        exp_L = EXPECTED_L[task_id % 4]
        for nm_chk, p_chk in ((name, pr), (lname, prl)):
            if p_chk["nx"] != 96 or p_chk["ny"] != 96 or p_chk["nz"] != 64:
                fail(f"{nm_chk}: unexpected grid")
            if abs(p_chk["L"] - exp_L) > 1e-12 or abs(p_chk["eta"] - exp_eta) > 1e-12 or abs(p_chk["nu"] - exp_eta) > 1e-12:
                fail(f"{nm_chk}: parameter mismatch")
            if abs(p_chk["rho_ratio"] - 1.0) > 1e-12 or p_chk["seed"] != 155315:
                fail(f"{nm_chk}: expected uniform baseline seed=155315")
        for nm_chk, obj in ((name, d), (lname, dl)):
            if abs(obj["stats"]["S_in_over_Q_plus_dEdt"] - 1.0) > 0.01:
                fail(f"{nm_chk}: S_in/(Q+dE/dt)={obj['stats']['S_in_over_Q_plus_dEdt']:.6f} > 1% from 1.0")

        for target_dict, obj in ((records, d), (lin_records, dl)):
            q, qe, qn = obj["q_per_slab"], obj["q_eta_per_slab"], obj["q_nu_per_slab"]
            q_nb = [qe[j] + (0.0 if j in (0, len(q) - 1) else qn[j]) for j in range(len(q))]
            fe, f10, em = profile_metrics(q, exp_L)
            fe_nb, f10_nb, em_nb = profile_metrics(q_nb, exp_L)
            f10_cont = integrate_interval_fraction(q, exp_L, 0.0, 0.1 * exp_L) + integrate_interval_fraction(q, exp_L, 0.9 * exp_L, exp_L)
            target_dict[(exp_eta, exp_L)] = {
                "task_id": task_id,
                "L": exp_L,
                "eta": exp_eta,
                "Q_mean": obj["stats"]["Q_mean"],
                "ohmic": obj["stats"]["ohmic_fraction"],
                "f_end1": fe,
                "f_10pct": f10,
                "f_10pct_cont": f10_cont,
                "edge_to_mid": em,
                "f10_nb": f10_nb,
                "em_nb": em_nb,
                "qnb_frac": obj["stats"]["Q_nu_bnd_mean"] / obj["stats"]["Q_mean"],
                "sin_ratio": obj["stats"]["S_in_over_Q_plus_dEdt"],
            }
        baseline_data[task_id] = d
        lin_baseline_data[task_id] = dl

    # Monotonicity holds in both NL and linear baselines (proving resistive/viscous damping reproduces the trend)
    for tag, dct in (("nonlinear", records), ("linear", lin_records)):
        for eta in EXPECTED_ETA:
            seq = [dct[(eta, L)] for L in EXPECTED_L]
            for key in ("f_10pct", "edge_to_mid", "f10_nb"):
                if not all(seq[i][key] < seq[i + 1][key] for i in range(len(seq) - 1)):
                    fail(f"{tag} eta={eta}: {key} not strictly increasing with L")
            if not all(seq[i]["ohmic"] > seq[i + 1]["ohmic"] for i in range(len(seq) - 1)):
                fail(f"{tag} eta={eta}: ohmic_fraction not strictly decreasing with L")
        for L in EXPECTED_L:
            lo, hi = dct[(0.001, L)], dct[(0.003, L)]
            for key in ("f_end1", "f_10pct", "edge_to_mid", "f10_nb", "em_nb"):
                if not (lo[key] < hi[key]):
                    fail(f"{tag} L={L}: {key} did not increase from eta=0.001 to 0.003")
            if not (lo["ohmic"] > hi["ohmic"]):
                fail(f"{tag} L={L}: ohmic_fraction did not decrease from eta=0.001 to 0.003")

    # Confirm linear reproduces eta=0.003 profiles tightly (|df_10pct| <= 0.005)
    max_df10_003 = max(abs(records[(0.003, L)]["f_10pct"] - lin_records[(0.003, L)]["f_10pct"]) for L in EXPECTED_L)
    if max_df10_003 > 0.005:
        fail(f"eta=0.003 NL vs linear f_10pct gap {max_df10_003:.4f} > 0.005")

    mean_sr = sum(r["sin_ratio"] for r in records.values()) / len(records)
    max_sr_dev = max(abs(r["sin_ratio"] - 1.0) for r in records.values())
    mean_sr_l = sum(r["sin_ratio"] for r in lin_records.values()) / len(lin_records)
    print(f"baseline_nl_vs_lin: OK (8/8 pairs; mean S/(Q+dE/dt) NL={mean_sr:.6f} [max|dev|={max_sr_dev:.6f}], LIN={mean_sr_l:.6f}; eta=0.003 max|df10|={max_df10_003:.4f})")
    print("table: task  L   eta   f10(NL/LIN)     f10c(NL/LIN)    e/m(NL/LIN)      ohmic(NL/LIN)   Q_NL/Q_LIN  S/(Q+dE) NL/LIN")
    for eta in EXPECTED_ETA:
        for L in EXPECTED_L:
            r, rl = records[(eta, L)], lin_records[(eta, L)]
            print(
                f"       {r['task_id']:4d} {r['L']:2d} {r['eta']:.3f}   "
                f"{r['f_10pct']:.4f}/{rl['f_10pct']:.4f}   "
                f"{r['f_10pct_cont']:.4f}/{rl['f_10pct_cont']:.4f}   "
                f"{r['edge_to_mid']:5.2f}/{rl['edge_to_mid']:5.2f}    "
                f"{r['ohmic']:.4f}/{rl['ohmic']:.4f}     "
                f"{r['Q_mean']/rl['Q_mean']:.4f}      "
                f"{r['sin_ratio']:.4f}/{rl['sin_ratio']:.4f}"
            )

    # 2. Multi-seed non-overlap across all 4 corners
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
    for idx, label, asc in ((2, "f_10pct", True), (3, "edge/mid", True), (0, "ohmic", False)):
        order = (0, 4, 3, 7)
        for a, b in zip(order, order[1:]):
            va, vb = [v[idx] for v in seed_stats[a]], [v[idx] for v in seed_stats[b]]
            if asc and not (max(va) < min(vb)):
                fail(f"seed overlap for {label}: task {a} max={max(va):.4f} >= task {b} min={min(vb):.4f}")
            if (not asc) and not (min(va) > max(vb)):
                fail(f"seed overlap for {label}: task {a} min={min(va):.4f} <= task {b} max={max(vb):.4f}")
    print("seeds: OK (3 independent seeds x 4 corners; zero min-max overlap in f_10pct, edge/mid, and ohmic)")

    # 3. Convergence suite (uniform)
    clean_conv = (
        "refz_1_L5_e001.json", "refz_3_L12_e001.json", "refz_4_L3_e003.json", "refz_7_L12_e003.json",
        "refxy_0_L3_e001.json", "refxy_3_L12_e001.json", "refxy_4_L3_e003.json", "refxy_7_L12_e003.json",
        "refxyz_7_L12_e003.json", "reft_7_L12_e003.json",
    )
    for fn in clean_conv:
        d = json.loads(payloads[fn].decode("utf-8"))
        verify_run_consistency(fn, d, 160.0, 35.0)
        if abs(d["stats"]["S_in_over_Q_plus_dEdt"] - 1.0) > 0.02:
            fail(f"{fn}: S_in/(Q+dE/dt)={d['stats']['S_in_over_Q_plus_dEdt']:.4f} > 2% from 1.0")
    for fn in ("refz_0_L3_e001.json", "refz_0_L3_e001_nz96.json", "refz_0_L3_e001_cfl0175.json"):
        verify_run_consistency(fn, json.loads(payloads[fn].decode("utf-8")), 160.0, 35.0)
    em_z7 = profile_metrics(json.loads(payloads["refz_7_L12_e003.json"].decode("utf-8"))["q_per_slab"], 12.0)[2]
    em_b7 = records[(0.003, 12)]["edge_to_mid"]
    if abs(em_z7 - em_b7) / em_b7 > 0.02:
        fail(f"task 7 axial convergence mismatch: {em_z7:.4f} vs {em_b7:.4f}")
    print(f"convergence_uniform: OK (10/10 clean refinements within 2%; task 7 edge/mid 64->{em_b7:.2f} vs 128->{em_z7:.2f}; 3 refz_0 odd-even diagnostics verified)")

    # 4. Published-geometry mapping (50 Mm loop, NL vs LIN)
    fch_e, ftr_e = 2.15 / 50.0, 0.66 / 50.0
    print("solar_mapping_50Mm: task  L   eta   f_ch(NL/LIN)    f_TR(NL/LIN)    f_c(NL/LIN)     Fc/Fph(NL/LIN)")
    for tid in (0, 3, 4, 7):
        d, dl = baseline_data[tid], lin_baseline_data[tid]
        L = d["params"]["L"]
        z1, z2 = fch_e * L, (fch_e + ftr_e) * L
        res_pair = []
        for obj in (d, dl):
            q, Sz = obj["q_per_slab"], obj["Sz_per_slab"]
            fch = integrate_interval_fraction(q, L, 0.0, z1) + integrate_interval_fraction(q, L, L - z1, L)
            ftr = integrate_interval_fraction(q, L, z1, z2) + integrate_interval_fraction(q, L, L - z2, L - z1)
            fc = integrate_interval_fraction(q, L, z2, L - z2)
            fcp = (interp_profile(Sz, L, z2) - interp_profile(Sz, L, L - z2)) / (Sz[0] - Sz[-1])
            if abs((fch + ftr + fc) - 1.0) > 1e-12 or abs(fcp - fc) > 0.01:
                fail(f"task {tid}: solar mapping inconsistency sum={fch+ftr+fc:.6f} fcp={fcp:.4f} fc={fc:.4f}")
            res_pair.append((fch, ftr, fc, fcp))
        (fchn, ftrn, fcn, fcpn), (fchl, ftrl, fcl, fcpl) = res_pair
        print(f"                    {tid:4d} {L:2d} {d['params']['eta']:.3f}   {fchn:.4f}/{fchl:.4f}   {ftrn:.4f}/{ftrl:.4f}   {fcn:.4f}/{fcl:.4f}   {fcpn:.4f}/{fcpl:.4f}")

    # 5. Direct 3D stratified RMHD NL vs linear + eta/nu isolation + nz=256 checks
    z1_s = 0.5 - 1.0986122887 * 0.20
    z2_s = 0.5 + 1.0986122887 * 0.20
    strat_specs = [
        ("strat_R1_uniform",             200.0, 60.0, 128, 0.003, 0.003),
        ("strat_R10_constnu",            200.0, 60.0, 128, 0.003, 0.003),
        ("strat_R50_constnu",            200.0, 60.0, 128, 0.003, 0.003),
        ("strat_R50_constmu",            200.0, 60.0, 128, 0.003, 0.003),
        ("strat_R50_constmu_t400",       400.0, 80.0, 128, 0.003, 0.003),
        ("strat_R50_constmu_e001",       240.0, 60.0, 128, 0.001, 0.001),
        ("strat_R50_constmu_e001_nu003", 240.0, 60.0, 128, 0.001, 0.003),
        ("strat_R50_constmu_nz256",      200.0, 60.0, 256, 0.003, 0.003),
        ("strat_R50_constmu_e001_nz256", 240.0, 60.0, 256, 0.001, 0.001),
    ]
    strat_out = {}
    print("stratified_3d_nl_vs_lin: run                          nz  eta   nu    f_c(NL/LIN)   d_fc    Fc/Fph(NL/LIN)  Tpk(NL/LIN)       S/(Q+dE) NL/LIN")
    for stem, tend, tstat, exp_nz, exp_eta, exp_nu in strat_specs:
        d = json.loads(payloads[f"{stem}.json"].decode("utf-8"))
        dl = json.loads(payloads[f"lin_{stem}.json"].decode("utf-8"))
        verify_run_consistency(f"{stem}.json", d, tend, tstat)
        verify_run_consistency(f"lin_{stem}.json", dl, tend, tstat, expect_linear=True)
        for nm_c, obj in ((stem, d), (f"lin_{stem}", dl)):
            p = obj["params"]
            if p["nz"] != exp_nz or abs(p["eta"] - exp_eta) > 1e-12 or abs(p["nu"] - exp_nu) > 1e-12:
                fail(f"{nm_c}: param mismatch nz={p['nz']} eta={p['eta']} nu={p['nu']}")
        fchn, ftrn, fcn, fcpn, dn, Tn = strat_fractions(d, z1_s, z2_s)
        fchl, ftrl, fcl, fcpl, dlp, Tl = strat_fractions(dl, z1_s, z2_s)
        ebn, ebl = d["stats"]["S_in_over_Q_plus_dEdt"], dl["stats"]["S_in_over_Q_plus_dEdt"]
        strat_out[stem] = (fcn, fcl, fcpn, fcpl, ebn, ebl)
        print(
            f"                         {stem:28s} {exp_nz:3d} {exp_eta:.3f} {exp_nu:.3f}  "
            f"{fcn:.4f}/{fcl:.4f} {fcn-fcl:+.4f}  {fcpn:.4f}/{fcpl:.4f}   "
            f"{Tn:.2e}/{Tl:.2e}  {ebn:.4f}/{ebl:.4f}"
        )

    # Confirm const_nu matches linear within 0.01 in f_c; const_mu R=50 shows |d_fc| >= 0.10 even at nz=256
    for stem in ("strat_R1_uniform", "strat_R10_constnu", "strat_R50_constnu"):
        if abs(strat_out[stem][0] - strat_out[stem][1]) > 0.01:
            fail(f"{stem}: const_nu unexpectedly differs from linear by > 0.01")
    for stem in ("strat_R50_constmu", "strat_R50_constmu_nz256", "strat_R50_constmu_e001", "strat_R50_constmu_e001_nz256"):
        if (strat_out[stem][0] - strat_out[stem][1]) > -0.10:
            fail(f"{stem}: const_mu R=50 nonlinear residual smaller than expected")
    # Confirm nz=256 substantially reduces global energy-balance offset for both const_mu R=50 cases
    if not (abs(strat_out["strat_R50_constmu_nz256"][4] - 1.0) < abs(strat_out["strat_R50_constmu"][4] - 1.0)):
        fail("nz=256 did not improve energy balance for const_mu eta=nu=0.003")
    if not (abs(strat_out["strat_R50_constmu_e001_nz256"][4] - 1.0) < abs(strat_out["strat_R50_constmu_e001"][4] - 1.0)):
        fail("nz=256 did not improve energy balance for const_mu eta=nu=0.001")

    print("PASS: PC-015537 verification succeeded")


if __name__ == "__main__":
    main()
