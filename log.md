# Work Log — PC-003733 (Finite-Temperature Hadron-Quark Crossover EOS)

All compute $>5\mathrm{s}$ executed on Perlmutter Slurm CPU nodes (`-A m5446 -C cpu`). No arXiv tarballs or `.tex` sources are redistributed in this repository.

## Chronological Log

1. **Preflight & duplicate check:** Read official `PC-003733` statement (`nuclear`, `partially_resolved`). Searched `OpenRSI-Foundation/physics-commons` (`--state all`) confirming zero prior `xiaohuang-6` submissions. Read open submissions `#8614` (`Schuture`) and `#8846` (`TianyuCodings`) to avoid duplication and explain discrepancies (sign of $M_{\max}(s=2)-M_{\max}(0)$, $C_V < 0$ edge point, offline lack of primary sources in `#8846`).
2. **Primary-source retrieval (outside public repo):** Downloaded 19 OA arXiv e-prints; discarded `2511.02015` immediately after opening its `.tex` revealed an unrelated robotics paper (`SOPPI`), retaining 18 verified nuclear/lattice-QCD/BNS papers including `anc/WB-EoS.dat`, `tab_fin.tex`, and `2024–2026` finite-$T$ crossover sources.
3. **SymPy proofs (`src/thermo_crossover_proofs.py`):**
   - *Caught error #1:* Draft asserted $\chi_2^{B,\mathrm{SB}}(N_f=3) = 1$ and $\chi_4^{B,\mathrm{SB}} = 2/(3\pi^2)$; SymPy caught exact values $1/3$ and $2/(9\pi^2)$ (since $B_q = 1/3$, $\sum_f B_f^2 = 3/9 = 1/3$).
   - *Caught error #2:* `sp.series(num / den, C, 0, 2)` retained linear $\mathcal{O}(C)$ term for Hinderer $k_2$; fixed to expand numerator and denominator to $\mathcal{O}(C^6)$ and assert $C^0\dots C^4 \equiv 0$ identically, recovering $(2-y)/(2y+6)$.
   - Passed all 4 theorem groups (`4.4s`–`5.0s` on Slurm CPU).
4. **80-digit Arb certifications (`src/arb_eos_certify.py`):**
   - *Caught error #3:* `acb.log_1p()` typo fixed to `acb.log1p()`.
   - Passed all WB 2014 (`max z = 0.931`), HotQCD 2014 (`max rel p diff = 0.77%`), crossover lines, BEST 3D Ising $\theta_0$ and $c_0\dots c_3$, `2102.06660` missing-$T$ witness (`145.0`), BCS Laplace error curve, `2512.16720` $T^*/s(T^*)$ audit, and `2610.18103` KAN bounds (`0.998s`–`1.05s` on Slurm CPU).
5. **Primary-source errata audit (`src/literature_audit.py` + `data/errata_ledger.json`):** Verified `12/12` verbatim literal checks (`E1`–`E12`: 3 major, 3 moderate, 6 minor) plus 7 verified-consistent audits (`WB-EoS.dat` 62 rows, `tab_fin.tex` 55 rows, etc.).
6. **C++17 crossover EOS & hot-TOV iterations (`src/crossover_eos_tov.cpp`):**
   - *Syntax check:* Renamed `M_PI`/`M_E` macros colliding with `<cmath>` to `MASS_PI`/`MASS_E`; fixed `seq[imax].nBc/Tc/wQc`.
   - *v1 (`63958673`):* Caught `H_D = 1.65e-5` (gap exceeded `Dmax = 260`), `G_V = 1.6e-5` (suppressed $P_Q < P_H$), RMF vacuum trapping in `rmf_saturation`, and `nB = 0.5 n0` nuclear liquid-gas spinodal.
   - *v2 (`63959213`):* Cancelled after `4m01s`; replaced full 15-derivative `bcs_2sc_delta` calls inside gap scan with lightweight `bcs_2sc_PD_PDD` + warm-start Newton (~50× speedup).
   - *v3 (`63959557`):* Caught `deps_ad > 0` discarding negative-$dn_B$ adiabatic waves as `cs2 = 0`, and `|xi|` cusp straddling `pF` in `gl16` panels (causing `P_th` oscillation and `maxwell = 0.0089`).
   - *v4 (`63959673`):* Panel splits at $p_F, p_F \pm 10T$, mismatch Fermi momenta, and `fabs(deps_ad) > 1e-24` yielded `1015/1015` stable/causal (`maxwell = 0.00278`), smooth 2SC delay of $P_{\rm th} < 0$, clean RMF saturation (`n0 = 0.163, EA = -18.64, J = 31.09`), and exact Theorem 1b mirror flip; `Mmax = 1.803 M_sun`.
   - *v5 (`63959840`):* Stiffer `gw` shifted RMF saturation; restored v4 RMF.
   - *v6 (`63959989`):* Dropping $B^{1/4}$ to $160\,\mathrm{MeV}$ at $\gamma = 0.055$ exposed the LSE low-density pressure-leakage floor $\ln(2)/\gamma = 12.6\,\mathrm{MeV}\,\mathrm{fm}^{-3}$ (inflating $M_{\max} = 2.996$, $R = 34\,\mathrm{km}$), documented as Corollary 1d.
   - *v7 (`63960246`):* Raising $\gamma = 0.22$ killed pressure leakage cleanly (`1015/1015`, `Mmax = 2.126`, `R14 = 11.92`, `maxwell = 9.97e-4` in `54s`), **but** inspecting `wQc_Mmax` caught `1.55e-24` (purely hadronic because $G_V = 2.0\times 10^{-5}$ was too strong).
   - *v8 (`63960342`, certified final):* Set $B^{1/4} = 156\,\mathrm{MeV}$, $G_V = 6.5\times 10^{-6}$, $H_D = 3.8\times 10^{-6}$, $\gamma = 0.22$. Achieved `1015/1015` stability & causality (`0.0367 <= cs2 <= 0.7160`), `maxwell = 0.00305`, active quark core ($w_Q^c = 0.375 \to 0.860$), cold $M_{\max} = 2.1432\,M_\odot$, $R_{1.4} = 13.256\,\mathrm{km}$, non-monotonic $M_{\max}(s/n_B)$ peaking at $s=2$ ($2.1481\,M_\odot$), 2SC $R_{1.4}$ condensation shift ($+2.02\,\mathrm{km}$ cold), exact Theorem 1b flip (`+2.1804e-5 -> -2.1804e-5`), and `10` negative-$P_{\rm th}$ points (`min = -35.36 MeV/fm^3`, $\Gamma_{\rm th} \in [0.910, 2.083]$).
7. **Verification & clean-clone replay:** Manifest generated, double-run `verify.sh` on Slurm CPU, `16/16` tamper suite, `PYC_COUNT=0`, `LEAK_HITS=0`, pushed with GitHub noreply identity, and clean-clone replayed byte-identically against `check_output.txt`.
