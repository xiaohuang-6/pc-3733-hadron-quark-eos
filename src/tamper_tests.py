#!/usr/bin/env python3
"""22 adversarial tamper tests for PC-003733 verification artifacts.

Copies required repo artifacts into a temporary directory, injects one targeted
corruption per test, and asserts that validate_repo() rejects EVERY tampered copy.
Pure Python stdlib only (<0.3s runtime anywhere).
"""
import hashlib
import json
import os
import shutil
import sys
import tempfile

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

if not __debug__:
    raise RuntimeError("Refusing to run under python -O (assertions disabled)")


def validate_repo(root):
    with open(os.path.join(root, "data", "thermo_proofs_results.json")) as f:
        th = json.load(f)
    with open(os.path.join(root, "data", "arb_eos_certifications.json")) as f:
        arb = json.load(f)
    with open(os.path.join(root, "data", "crossover_eos_results.json")) as f:
        eos = json.load(f)
    with open(os.path.join(root, "data", "errata_ledger.json")) as f:
        err = json.load(f)
    with open(os.path.join(root, "manifest.json")) as f:
        man = json.load(f)

    # Theorem 1
    t1 = th["theorem1_lse_crossover"]
    assert t1["grand_canonical_gradient_exact"] is True, "T1 gradient"
    assert t1["grand_canonical_hessian_rank1_exact"] is True, "T1 Hessian"
    assert t1["maxwell_symmetry_exact"] is True, "T1 Maxwell"
    assert t1["schur_det_identity_exact"] is True, "T1 Schur"
    assert t1["gamma_gt_0_unconditionally_convex"] is True, "T1 convexity"
    assert t1["maxwell_limit_cs2_T0_zero"] is True, "T1 cs2 T=0"
    assert t1["canonical_helmholtz_sign_verified"] is True, "T1 Helmholtz saddle"

    # Theorem 2
    t2 = th["theorem2_gamma_th_and_stability"]
    assert t2["dPdT_eq_minus_nB2_d_son_dnB"] is True, "T2 dPdT"
    assert t2["multi_species_FLT_exact_matches_jacobian"] is True, "T2 FLT"
    assert t2["ultrarelativistic_electron_Gamma_th_exact"] == "4/3", "T2 electron Gamma_th"
    assert t2["bcs_low_T_Gamma_th_limit"] == "n_B*Derivative(Delta(n_B), n_B)/Delta(n_B) + 1", "T2 BCS limit"
    assert t2["cv_schur_complement_3d_exact"] is True, "T2 CV Schur"
    assert t2["adiabatic_cs2_2d_exact"] is True, "T2 adiabatic cs2"
    assert t2["conformal_invariant_cs2_eq_1_over_3"] is True, "T2 conformal cs2"

    # Theorem 3
    t3 = th["theorem3_lattice_and_ising"]
    assert t3["arXiv_2102_06660_kappa2_exact"] is True, "T3 kappa2"
    assert t3["arXiv_2102_06660_kappa4_missing_T_ratio"] == "kappa4_pub / kappa4_exact = T", "T3 kappa4 T"
    assert t3["arXiv_2504_01881_X4_all_15_terms_exact"] is True, "T3 X4"
    assert t3["arXiv_2504_01881_lambda2_exact"] is True, "T3 lambda2"
    assert t3["directional_radial_X1_curl_nonzero"] is True, "T3 curl"
    assert t3["arXiv_1805_05249_g_theta_ODE_residual"] == "0", "T3 Ising ODE"
    assert t3["SB_p_id_Nf3"] == "95*pi^2/180" and t3["SB_chi2B_Nf3"] == "1/3", "T3 SB"

    # Theorem 4
    t4 = th["theorem4_qhc_tidal_gw"]
    assert t4["QHC_quintic_uniqueness_iff_U_neq_L"] is True, "T4 quintic"
    assert float(eval_frac(t4["QHC_quintic_midpoint_instability_witness_Ppp"])) < 0.0, "T4 midpoint witness"
    assert t4["Hinderer_k2_Newtonian_limit_exact"] is True, "T4 Hinderer k2"
    assert t4["GW_f2_dynamical_radius_sensitivity"] == "d(ln f_2)/d(ln R) = -3/2", "T4 GW f2"

    # 80-digit Arb certifications
    wb = arb["wb_2014_1309_5258"]
    assert arb_mid(wb["max_z_score_vs_data"]) < 2.0, "WB 2014 max z too large"
    hq = arb["hotqcd_2014_1407_6387"]
    assert arb_mid(hq["max_rel_diff_p_vs_tab_fin"]) < 0.05, "HotQCD 2014 p diff too large"
    assert arb_mid(hq["max_abs_diff_cs2_vs_tab_fin"]) < 0.02, "HotQCD 2014 cs2 diff too large"
    bcs = arb["bcs_and_2512_16720"]
    assert bcs["audit_2512_extrapolation"]["CFL_dP_dtau_matches_12_09_only_with_2_plus_1_3"] is True, "2512 CFL flag"
    assert arb_mid(bcs["paired_single_laplace_checks"][-1]["rel_err"]) < 0.03, "BCS Laplace at y=12"
    isi = arb["best_ising_1805_05249"]
    assert abs(arb_mid(isi["theta_0_exact"]) - 1.154) < 0.002, "Ising theta_0"
    kw = arb["kappa4_2102_06660_witness"]
    assert abs(arb_mid(kw["ratio_pub_over_true"]) - 145.0) < 1e-8, "2102 ratio != 145"
    kan = arb["kan_gamma_th_2610_18103"]
    assert kan["Set1"]["strict_gt_1_on_grid"] is True and kan["Set1"]["strict_lt_2_on_grid"] is True, "KAN Set1 bounds"
    assert kan["Set2"]["strict_gt_1_on_grid"] is True and kan["Set2"]["strict_lt_2_on_grid"] is True, "KAN Set2 bounds"

    # C++17 crossover EOS + hot TOV solver checks
    gc = eos["grid_certification"]
    N = gc["total_points"]
    assert N >= 1000, "grid too small"
    assert gc["converged_count"] == N, "unconverged grid point found"
    assert gc["max_rel_err"] < 1e-9, "grid max_rel_err too large"
    assert gc["CV_positive_count"] == N, "CV < 0 found"
    assert gc["chiBB_positive_count"] == N, "chiBB < 0 found"
    assert gc["detH2_positive_count"] == N, "detH2 < 0 found"
    assert gc["cs2_causal_positive_count"] == N, "cs2 out of (0,1]"
    assert gc["max_maxwell_rel_err_fd"] < 1.5e-2, "Maxwell FD error too large"

    tc = eos["tov_table_convergence"]
    assert tc["total_rows"] >= 400, "too few TOV rows"
    assert tc["max_rel_nB_err"] < 1e-9, "TOV nB convergence failed"
    assert tc["max_rel_Q_err"] < 1e-9, "TOV charge neutrality failed"
    assert tc["max_rel_YL_err"] < 1e-9, "TOV trapped YL failed"
    assert tc["max_abs_sb_err"] < 1e-3, "TOV entropy convergence failed"
    assert tc["all_monotone_P"] is True, "TOV P not monotone"
    assert tc["all_monotone_eps"] is True, "TOV eps not monotone"
    assert tc["all_monotone_wQ"] is True, "TOV wQ not monotone"

    st1b = eos["theorem1b_schur_test"]
    assert st1b["detH2_subcritical_0p7"] > 0.0, "Theorem 1b subcritical not positive"
    assert st1b["detH2_supercritical_1p3"] < 0.0, "Theorem 1b supercritical not negative"

    seqs = eos["tov_isentropic_beta_eq"]
    cold_seq = seqs[0]
    assert cold_seq["Mmax"] >= 2.0, f"cold Mmax {cold_seq['Mmax']} < 2.0 M_sun"
    assert cold_seq["wQ_1n0"] < 0.01, "cold wQ(n0) too large"
    assert cold_seq["wQc_Mmax"] > 0.5, "cold core not quark-dominated"
    for srow in seqs:
        assert abs(srow["n_min_n0"] - 0.6) < 1e-6, "isentropic baseline n_min_n0 != 0.60"
        assert srow["wQ_monotone"] is True, "isentrope wQ not monotone"
        assert srow["wQc_Mmax"] > 0.5, "core not quark-dominated"
        assert srow["R_14"] > 0.0 and srow["R_16"] > 0.0, "missing R_14/R_16"

    # Low-density cutoff sensitivity table present for all 5 entropies
    csens = eos["low_density_cutoff_sensitivity"]
    assert len(csens) >= 20, "cutoff sensitivity table too small"
    for crow in csens:
        assert crow["Mmax"] > 0.0, "cutoff sensitivity missing Mmax"
        if crow["treatment"].startswith("core_only_") or crow["s_over_nB"] <= 3:
            assert crow["R_14"] > 0.0 and crow["R_16"] > 0.0 and crow["M_th_BBJ"] > 0.0, (
                f"cutoff sensitivity missing value for s={crow['s_over_nB']} {crow['treatment']}"
            )
        else:
            # Cold crust attached to hot s/nB=4 core has M_min_core > 2.0 M_sun (no 1.4/1.6 branch)
            assert crow["M_min_core"] > 2.0, "unexpected s=4 matched crust minimum mass"

    # Verify all 12 ad hoc thermal-supplement rows under BOTH identical low-density treatments
    for key, expected_nmin in [("adhoc_gamma_th_comparison", 0.6), ("adhoc_gamma_th_matched_crust", 6.25e-7)]:
        adhoc = eos[key]
        assert len(adhoc) == 12, f"{key} count != 12"
        for row in adhoc:
            assert abs(row["mic_n_min_n0"] - expected_nmin) < 1e-9, f"{key} mic_n_min_n0 wrong"
            assert abs(row["adhoc_n_min_n0"] - row["mic_n_min_n0"]) < 1e-9, f"{key} mismatched low-density cutoff"
            assert row["R_16"] > 0.0 and row["mic_R_16"] > 0.0, f"{key} R_16 placeholder 0"
            assert row["M_th_BBJ"] > 0.0 and row["mic_M_th_BBJ"] > 0.0, f"{key} M_th_BBJ placeholder 0"
            assert row["Mmax"] > 0.0 and row["mic_Mmax"] > 0.0, f"{key} Mmax <= 0"
            assert abs(row["dR16_mic_minus_adhoc"] - (row["mic_R_16"] - row["R_16"])) < 1e-4, f"{key} dR16 mismatch"
            assert abs(row["dMmax_mic_minus_adhoc"] - (row["mic_Mmax"] - row["Mmax"])) < 1e-4, f"{key} dMmax mismatch"
            assert abs(row["dMth_mic_minus_adhoc"] - (row["mic_M_th_BBJ"] - row["M_th_BBJ"])) < 1e-4, f"{key} dMth mismatch"
            expected_df2 = -1.5 * (row["mic_R_16"] - row["R_16"]) / row["R_16"]
            assert abs(row["df2_over_f2_proxy_16"] - expected_df2) < 1e-5, f"{key} df2 mismatch"

    assert eos["adhoc_summary"]["core_only_0p60n0"]["negative_df2_count"] == sum(
        1 for r in eos["adhoc_gamma_th_comparison"] if r["df2_over_f2_proxy_16"] < 0.0
    ), "core adhoc neg df2 count mismatch"
    assert eos["adhoc_summary"]["matched_cold_crust_1e-7fm3"]["negative_df2_count"] == sum(
        1 for r in eos["adhoc_gamma_th_matched_crust"] if r["df2_over_f2_proxy_16"] < 0.0
    ), "crust adhoc neg df2 count mismatch"

    for row in eos["profile_Ye030_T20_2SC_ablation"]:
        if row["eps_th"] <= 1e-6:
            assert row["Gth"] is None, "negative eps_th should have Gth=null"
        else:
            assert row["Gth"] is not None and abs(row["Gth"]) < 100.0, "Gth sentinel outlier"
    sat = eos["rmf_saturation"]
    assert 0.13 <= sat["n0_sat_fm3"] <= 0.18, "RMF n0 out of range"
    assert -19.5 <= sat["EA_MeV"] <= -13.5, "RMF E/A out of range"
    bm = eos["bcs_melting_check"]
    if bm["Delta0_MeV"] > 1.0:
        assert abs(bm["Tc_over_Delta0"] - 0.56693296) < 0.06, "BCS Tc/Delta0 off"

    # Errata ledger
    assert err["count"] == len(err["errata"]) == 12, "errata count mismatch"
    assert sum(1 for e in err["errata"] if e["severity"] == "major") == 3, "major count != 3"

    # Manifest SHA-256 integrity
    for rel, expected_sha in man["files"].items():
        fp = os.path.join(root, rel)
        assert os.path.isfile(fp), f"missing manifest file: {rel}"
        h = hashlib.sha256()
        with open(fp, "rb") as f:
            for chunk in iter(lambda: f.read(65536), b""):
                h.update(chunk)
        assert h.hexdigest() == expected_sha, f"SHA-256 mismatch on {rel}"


def arb_mid(s):
    if isinstance(s, str) and s.startswith("["):
        return float(s.strip("[]").split("+/-")[0].strip())
    return float(s)


def eval_frac(s):
    if "/" in s:
        a, b = s.split("/")
        return float(a) / float(b)
    return float(s)


def mutate_json(path, fn):
    with open(path) as f:
        obj = json.load(f)
    fn(obj)
    with open(path, "w") as f:
        json.dump(obj, f, indent=2)


def run_tamper_suite():
    validate_repo(REPO)
    tests = [
        ("T01_lse_hessian_rank1", "data/thermo_proofs_results.json", lambda d: d["theorem1_lse_crossover"].__setitem__("grand_canonical_hessian_rank1_exact", False)),
        ("T02_canonical_saddle_sign", "data/thermo_proofs_results.json", lambda d: d["theorem1_lse_crossover"].__setitem__("canonical_helmholtz_sign_verified", False)),
        ("T03_electron_gamma_th", "data/thermo_proofs_results.json", lambda d: d["theorem2_gamma_th_and_stability"].__setitem__("ultrarelativistic_electron_Gamma_th_exact", "5/3")),
        ("T04_bcs_low_T_gamma_th", "data/thermo_proofs_results.json", lambda d: d["theorem2_gamma_th_and_stability"].__setitem__("bcs_low_T_Gamma_th_limit", "5/3")),
        ("T05_conformal_cs2_limit", "data/thermo_proofs_results.json", lambda d: d["theorem2_gamma_th_and_stability"].__setitem__("conformal_invariant_cs2_eq_1_over_3", False)),
        ("T06_2102_missing_T_ratio", "data/thermo_proofs_results.json", lambda d: d["theorem3_lattice_and_ising"].__setitem__("arXiv_2102_06660_kappa4_missing_T_ratio", "1")),
        ("T07_1805_gtheta_ode", "data/thermo_proofs_results.json", lambda d: d["theorem3_lattice_and_ising"].__setitem__("arXiv_1805_05249_g_theta_ODE_residual", "1")),
        ("T08_qhc_quintic_uniqueness", "data/thermo_proofs_results.json", lambda d: d["theorem4_qhc_tidal_gw"].__setitem__("QHC_quintic_uniqueness_iff_U_neq_L", False)),
        ("T09_wb2014_max_z", "data/arb_eos_certifications.json", lambda d: d["wb_2014_1309_5258"].__setitem__("max_z_score_vs_data", "5.0")),
        ("T10_hotqcd_p_diff", "data/arb_eos_certifications.json", lambda d: d["hotqcd_2014_1407_6387"].__setitem__("max_rel_diff_p_vs_tab_fin", "0.5")),
        ("T11_bcs_2512_cfl_flag", "data/arb_eos_certifications.json", lambda d: d["bcs_and_2512_16720"]["audit_2512_extrapolation"].__setitem__("CFL_dP_dtau_matches_12_09_only_with_2_plus_1_3", False)),
        ("T12_kan_2610_bounds", "data/arb_eos_certifications.json", lambda d: d["kan_gamma_th_2610_18103"]["Set1"].__setitem__("strict_gt_1_on_grid", False)),
        ("T13_cpp_grid_CV_count", "data/crossover_eos_results.json", lambda d: d["grid_certification"].__setitem__("CV_positive_count", 1000)),
        ("T14_cpp_maxwell_err", "data/crossover_eos_results.json", lambda d: d["grid_certification"].__setitem__("max_maxwell_rel_err_fd", 5e-2)),
        ("T15_errata_ledger_dropped", "data/errata_ledger.json", lambda d: d["errata"].pop()),
        ("T16_manifest_sha_tamper", "proof.md", None),
        ("T17_tov_unconverged_nB", "data/crossover_eos_results.json", lambda d: d["tov_table_convergence"].__setitem__("max_rel_nB_err", 0.5)),
        ("T18_nonmonotonic_wQ", "data/crossover_eos_results.json", lambda d: d["tov_isentropic_beta_eq"][0].__setitem__("wQ_monotone", False)),
        ("T19_adhoc_R16_placeholder", "data/crossover_eos_results.json", lambda d: d["adhoc_gamma_th_comparison"][0].__setitem__("R_16", 0.0)),
        ("T20_adhoc_mismatched_cutoff", "data/crossover_eos_results.json", lambda d: d["adhoc_gamma_th_comparison"][0].__setitem__("adhoc_n_min_n0", 6.25e-7)),
        ("T21_isentropic_mismatched_cutoff", "data/crossover_eos_results.json", lambda d: d["tov_isentropic_beta_eq"][4].__setitem__("n_min_n0", 0.1)),
        ("T22_adhoc_crust_mismatched_cutoff", "data/crossover_eos_results.json", lambda d: d["adhoc_gamma_th_matched_crust"][0].__setitem__("adhoc_n_min_n0", 0.6)),
    ]
    rejected = 0
    for name, rel, fn in tests:
        with tempfile.TemporaryDirectory() as td:
            for sub in ["data", "proof.md", "manifest.json"]:
                src = os.path.join(REPO, sub)
                dst = os.path.join(td, sub)
                if os.path.isdir(src):
                    shutil.copytree(src, dst)
                elif os.path.isfile(src):
                    shutil.copy2(src, dst)
            target = os.path.join(td, rel)
            if fn is not None:
                mutate_json(target, fn)
            else:
                with open(target, "a") as f:
                    f.write("\nTAMPER\n")
            try:
                validate_repo(td)
                raise RuntimeError(f"TAMPER TEST FAILED TO REJECT: {name}")
            except AssertionError:
                rejected += 1
                print(f"  REJECTED {name}")
    print(f"TAMPER_TESTS_REJECTED={rejected}/{len(tests)}")
    assert rejected == len(tests) == 22


if __name__ == "__main__":
    if "--validate-only" in sys.argv:
        validate_repo(REPO)
        print("SCHEMA_AND_INVARIANTS_OK")
    else:
        run_tamper_suite()
