# PC-003733: Finite-Temperature Unified Hadron-Quark Crossover EOS (Partial Result)

Direct-physics partial result for [Physics Commons PC-003733](https://openrsi.foundation/openrsi-physics/#commons/p/PC-003733) (*Finite-temperature unified hadron-quark crossover equation of state for binary neutron-star mergers*).

## Scope & Honest Classification

Strictly classified as **`partial result`**. This repository provides:

1. **Exact SymPy thermodynamic, stability, convexity, causality, $\Gamma_{\rm th}$, lattice-QCD, and tidal/GW-scaling proofs** (`src/thermo_crossover_proofs.py` $\to$ `data/thermo_proofs_results.json`).
2. **80-digit outward-rounded `python-flint` (Arb/ACB) certifications** of open-access lattice-QCD EOS parametrizations (`1309.5258`, `1407.6387`), chiral crossover lines (`1812.08235`, `2002.02821`), 3D Ising BEST constants (`1805.05249`), `2102.06660` dimensional witness, exact BCS color-superconducting thermal integrals and `2512.16720` $T^*/s(T^*)$ audit, and `2610.18103` KAN $\Gamma_{\rm th}$ fit bounds (`src/arb_eos_certify.py` $\to$ `data/arb_eos_certifications.json`).
3. **Zero-dependency ISO C++17 unified finite-$(n_B, T, Y_e)$ grand-canonical hadron-quark crossover EOS and hot-TOV / $\Gamma_{\rm th}$ / GW-proxy solver** (`src/crossover_eos_tov.cpp`, revision-2 `v10` $\to$ `data/crossover_eos_results.json`), with exact analytical derivatives via the envelope and implicit-function theorems, strict convergence checks across all 1,015 grid points and 461 TOV EOS rows, strictly monotonic hadronic-to-quark crossover ($w_Q = 6.16\times 10^{-4}$ at $n_0 \to 0.539\text{--}0.997$ at $M_{\max}$), **unified** `core_only_0p60n0` low-density baseline for all $s/n_B = 0\text{--}4$ with full cutoff-sensitivity sweep (`{0.80, 0.60, 0.50, 0.30, 0.20, 0.10} n_0` + matched 2-piece analytic cold crust), and 12 like-for-like ad hoc $\Gamma_{\rm th}$ rows under both identical low-density treatments (`core_only_0p60n0`: $1/12$ negative $\Delta f_2/f_2$; `matched_cold_crust_1e-7fm3`: $5/12$ negative $\Delta f_2/f_2$; post-merger $\Delta f_2$ and $M_{\rm th}$ are semi-analytic TOV proxies, **not** 3+1D GRHD simulations).
4. **Verbatim primary-source errata & consistency audit ledger** (`data/errata_ledger.json`, validated by pure-stdlib `src/literature_audit.py`): 12 findings (3 major, 3 moderate, 6 minor) plus 7 verified-consistent continuum table and formula audits across opened open-access arXiv sources. No arXiv tarballs or `.tex` files are redistributed here.
5. **Reproducible verification & tamper suite** (`verify.sh`, `src/tamper_tests.py`, `src/make_manifest.py`, `manifest.json`, `check_output.txt`).

It does **not** perform 3+1D GRHD binary neutron-star merger simulations with neutrino transport, extract full nonlinear GW waveforms, include CFL meson condensation, hyperons, or a microscopic finite-$T$ NSE/pasta crust (the primary TOV baseline uses a uniform $n_{\min} = 0.60\,n_0$ cutoff for all $s/n_B = 0\text{--}4$; a matched 2-piece analytic cold polytropic crust is reported as a reference/sensitivity test). PC-003733 remains open.

## Reproduction

```bash
# Full deterministic verification (pure stdlib + optional g++ -O2 -std=c++17 rebuild diff):
./verify.sh

# Regenerate certified artifacts (requires Python 3.13 + sympy + python-flint, and g++ 14+):
python3 -B src/thermo_crossover_proofs.py
python3 -B src/arb_eos_certify.py
g++ -O2 -std=c++17 -Wall -Wextra -o /tmp/crossover_eos_tov src/crossover_eos_tov.cpp
/tmp/crossover_eos_tov data/crossover_eos_results.json
python3 -B src/make_manifest.py
./verify.sh
```

## Layout

- `proof.md` — full self-contained derivations, certified tables, errata ledger, and honest comparison to open issues `#8614` and `#8846`.
- `src/thermo_crossover_proofs.py` — exact SymPy proofs (Theorems 1–4).
- `src/arb_eos_certify.py` — 80-digit Arb/ACB certifications.
- `src/crossover_eos_tov.cpp` — ISO C++17 convex grand-canonical crossover EOS + hot TOV + ablations.
- `src/literature_audit.py` — pure-stdlib errata ledger validator (optional `--sources-dir` for local literal checks).
- `src/tamper_tests.py` — schema/invariant validator + 22 adversarial tamper tests (with `python3 -O` refusal).
- `src/make_manifest.py` — deterministic SHA-256 `manifest.json` generator.
- `data/` — certified JSON outputs.
- `trace/events.jsonl` — `pc-trace/1` redacted timestamped research trajectory.
- `log.md` — chronological research log including caught bugs and iterations.
- `check_output.txt` — recorded byte-identical output of `./verify.sh`.

## Licensing

- Code (`src/`, `verify.sh`): Apache License 2.0 (`LICENSE`).
- Prose and data (`*.md`, `data/`, `trace/`): Creative Commons Attribution 4.0 International (`LICENSE-PROSE`).
