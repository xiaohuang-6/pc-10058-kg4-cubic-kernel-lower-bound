# Research and Verification Log — PC-10058

## 1. Duplicate and Literature Check

- GitHub `OpenRSI-Foundation/physics-commons` search for `PC-10058` / `PC-010058` returned `#2952` (open challenge citing `hexagon:2612.01243v1`, asking to update the card interval to `1.5055270762 < 9624375*pi^2/63093368 <= K_G(4) <= 1.5189856861370`). No solution submission exists for `PC-10058`.
- `accepted.json` and live `commons_contributions.json` contain no `PC-10058` solution (only `PC-279` `#187` for four-setting $\sqrt 2$, `PC-4358` `#2842` for $d \ge 5$, `PC-90055` `#1127`, and `PC-311` `#1`).
- Also checked `PC-5544` `#4037` (white-noise thresholds for balanced binary observables; gives $K_G^{\mathrm{lin}}(\mathcal O_4) = 64/45$, non-overlapping).
- Opened recent preprints:
  - `hexagon:2612.01243v2` (Marseille Team Maths, 11 Dec 2026): current best bounds `1.5055270762 < 9624375*pi^2/63093368 <= K_G(4) <= 1.5189856861370`.
  - `hexagon:2612.03114v1` (Bene & Vértesi, *The exact hemispherical threshold for cubic Grothendieck kernels*, 16/17 Dec 2026): proves hemispherical threshold for $d \ge 3$ and improves $d \ge 5$; does not improve $d = 4$.
  - `hexagon:2612.01714v3` (Singh, 2026): order three only.
  - `arXiv:2609.35399` (Bene & Vértesi, 28 Sep 2026): cubic kernel and conditional $855\pi^2/5632$.
  - `arXiv:2611.22893` (Márton, Bene, P. Diviánszky & Vértesi, 17 Nov 2026): $72 \times 360$ bound `1.486092`.
  - Pokutta Lemmata page (*Bounds for finite-order Grothendieck constants*, `lemmata.iol.berlin/grothendieck-lower-bounds/`, revised 14 Dec 2026): $K_G(3)$ and $K_G(5), K_G(6) > 1.49936$.
  - Also note prior Physics Commons issue `#4044` (submitted 19 Dec 2026 under `PC-5544`, weaker explicit $60 \times 720$ matrix reporting `1.4861887987`, distinct construction).
- Web search for `K_G(4)` bounds in `1.506`–`1.508` returned no published improvement over `1.5055270762`.

## 2. Numerical Exploration

- Explored both upper-bound side (Lemma 11.1 random sign functions on $S^3$: axisymmetric $P_3(z)$ gave `~1.5209` vs MTM's $O_h$ `1.518986`; optimal ring filter at cutoff `383` gave minimal gain over MTM's `13` points unless extending `model.json` integrals to higher cutoff) and lower-bound side (cubic kernel $k_c(t) = t - ct^3$ on $S^3$).
- Numerical $O_h$-profile optimization estimate for $k_c(t) = t - ct^3$ on $S^3$ peaked at $c \approx 1.365$ ($V_c/\mathcal C_{O_h} \approx 1.50783$), vs $1.50681$ at $c = 7000/5211$ (where `2612.01243v2` proved `1.5055270762`).
- Identified three clean, self-contained improvements building on `2612.01243v2`:
  1. Weighted great-circle spectral inequality: sharp $S^1$ bound $\frac{8}{9}\|\mathcal P_1 s\|_2^2 + \|\mathcal P_3 s\|_2^2 \le 8/\pi^2$ (simultaneously sharp at $\sgn(\cos\phi)$ and $\sgn(\cos 3\phi)$, reusing MTM Lemma 3.1's sign-change calculation), lifted to $S^3$ via its $(9/8)$-weighted dual and Haar-random great-circle averaging (accounting for exact $50/50$ leakage of $\mathcal H_3(S^3)$ into circle frequencies $\pm 1, \pm 3$) as $\frac{17}{18}\|P_1\varphi\|_2^2 + \|P_3\varphi\|_2^2 \le 17/(2\pi^2)$.
  2. Unconditional half-meridian bound $o^2 + 7e^2 + \frac{201}{100}\ell^2 \le 2\ell$ ($K_0 = 201/100$, upgrading the coarse coefficient from $K = 3/2$ and crediting MTM Lemma 7.3 / Eq. (7.2) for the $201/100$ polynomial and four-rectangle partition) and extending $A=0, K=7/3$ to $x \le 14/100$.
  3. Pointwise quadratic $Z$-majorant $c_0 + c_1 Z + c_2 Z^2 \ge F_\theta(Z, u, \tilde e)$ certified by exact 1D cubic Bernstein discriminants across Cases 1 ($[-1/c_m, c_p]$, $Z\le\chi$), 2a ($[c_m, c_p]$, $Z>\chi$), and 2b ($[c_p, 6/c_m]$) at $\theta \in \{t_{\mathrm{lo}}, T\}$, combined with $j$-pinning $\theta \ge t_{\mathrm{lo}} = \max(0, (u_{\mathrm{lo}} - Y_0 - d_j)/3)$ using the unconditional $K = 7/3, C_0$ bound (retaining $-\varphi'(x)d_j$) for $j \ge d_j$.
- Checked `2612.01243v2`'s `Gamma <= g_0(chi^2)` bound numerically: found slack at intermediate $\chi^2 \approx 1.28$ (numerical sample estimate $\approx 1.77$ vs $g_0 \approx 2.75$), leaving room for future improvement toward `1.5060+`, but kept the proof minimal by using the exact verified `g_0`.

## 3. Certificate Generation and Exact Verification

- Generated `certificate.json` (124 KB) at $\tau = 37/1000$, $\delta = 317/250000 = 1268/10^6$, $Y_0 = 3/1000$, $d_j = 33/10000$, $X = 6/25$, $Y = 1/25$, $x_{\mathrm{fine}} = 94/1000$, $x_{\mathrm{mid}} = 14/100$, with $60$ $x$-intervals and $67$ active $\chi^2$-cells (step $1/240$).
- Addressed all independent referee audit findings (without changing $\tau, c, \delta$, or the headline rational bound):
  - Fixed Lemma 1 dual weight ($8/9 \to 9/8$) and exact $50/50$ $\mathcal H_3(S^3)$ circle-restriction leakage, yielding $\frac{17}{18}\|P_1\varphi\|_2^2 + \|P_3\varphi\|_2^2 \le 17/(2\pi^2)$ (`c_spec = 18281/138240`, `a_spec = 773/3888`), moved `X` from `22/100` to `6/25` (`spec_X + delta = +0.003044`, `spec_Y + delta = +0.000658`, `alpha + (17/18)beta - tau/4 = +0.11697 > 0`), and corrected the gain comparison range to $x > 1 - 3\sqrt{7}/8 \approx 0.00784$.
  - Fixed Lemma 3 Case 2 (`Z > chi`) by splitting into Case 2a (`Z in [c_m, c_p]`, `r_2 = lam*q_*`) and Case 2b (`Z in [c_p, 6/c_m]`, `r_2 = lam*q_* - theta*(c_p - Z)*A`) with adaptive exact 1D Bernstein subdivision (up to 64 subintervals) and an adversarial interior-point sanity test (`random.Random(10058)`).
  - Fixed `j >= d_j` split to retain $-\varphi'(x)d_j$ on $[u_{\mathrm{lo}}, u_{\mathrm{hi}}] \times [0, Y_0]$ (checking $0 < \partial_y P_{B,C_0} \le 1$ on $[0, u_{\mathrm{hi}}] \times [0, \max(Y_0, \varphi(u_{\mathrm{hi}}))]$, $\varphi(u_{\mathrm{hi}}) \le Y_0$, and $4/9 - 2\eta_B u_{\mathrm{hi}} - \varphi'(u_{\mathrm{hi}}) \ge 0$), clarified coarse $y < \varphi(x)$ reduction using $\partial_y P_{K,C_0} \le 26/27 < 1$ and concavity, stated Lemma 3 for $y \in [0, Y_0]$, fixed the `s_*/theta` $\to$ `s_*/theta^2` typo, and aligned all `hexagon:2612.01243v2` labels (`Eq. (2.3)`, `Lemma 7.2`, `Lemma 7.3`, `Theorem 7.6`).
- Verified `proof.md` uses the exact `d_j = 33/10000` and `X = 6/25` matching `certificate.json`.
- Ran `python3 -B verify.py > check_output.txt` (pure Python 3 stdlib, exit 0, 16.02 s, `22110` discriminant checks):
  - `K_G(4) >= (9563625/62681888) * pi^2 > 1.505844804648` (strictly `< 1.505844804649`).
  - Prior `(9624375/63093368) * pi^2 < 1.505527076281`.
  - Certified strict gain `> +0.0003177283`.
  - Finite rank-$\le 20$ corollary: $N = 124{,}999{,}999 \implies Q_4/Q_1 > 1.5058327579$; $N = 999{,}999{,}999 \implies Q_4/Q_1 > 1.5058417929$.
  - Both tamper checks (`tamper_delta_rejected`, `tamper_c0_rejected`) and the adversarial interior-point test passed.
  - Packaging note: removed `elapsed_s` timing output from `verify.py` so `sh verify.sh` stdout is deterministic byte-for-byte on clean replay (no mathematical or certificate checks changed).

## 4. Post-Decision Archival Erratum (Addressing Minor Notes in `#4107` / `#4456`)
- `proof.md` §5 item 1: fixed the denominator typo of the second Bernstein minimum from $2.31\times 10^{18}$ to exact `16704642897967735731/2308424662515712` ($\approx 1.67\times 10^{19}/2.31\times 10^{15}$).
- `proof.md` §4 (Lemma 3): added explicit $1 \le c_m \le c_p$ hypothesis, noted the verified slope signs $c_{xy}, c_{yy} < 0$, clarified the normalized subtraction step, and stated the direct $k = 0$ argument covering the 5 rows on $[0, 0.022]$ (leaving $55 \times 67 \times 6 = 22{,}110$ checks on the 55 positive-$k$ rows, adaptive subdivision up to 64 subintervals per initial piece).
- `proof.md` §5 item 6 & `verify.py` tamper check comment: clarified the $c_0$ tamper tests a maximum-$k$ row, cell 19 (`(19, 19)`), while the minimum covariance gap is at `(28, 22)`.
- `proof.md` §2 & `log.md` §§1–2: credited `hexagon:2612.01243v2` Lemma 7.3 / Eq. (7.2) for the $201/100$ polynomial and four-rectangle partition (and Lemma 3.1 for the sign-change calculation); labeled exploratory $O_h$ and `Gamma` numbers as numerical estimates; updated `hexagon:2612.03114v1` title/date (*The exact hemispherical threshold for cubic Grothendieck kernels*, 16/17 Dec 2026), `P. Diviánszky`, Pokutta title/date (*Bounds for finite-order Grothendieck constants*, 14 Dec 2026), and acknowledged prior issue `#4044`. All theorem constants and certificates are unchanged; re-verified cleanly with `bash verify.sh`.
