# Improved Rigorous Lower Bound on the Real Grothendieck Constant of Order Four

## Theorem 1 (Main Result)

For the real Grothendieck constant of order four,
$$K_{\mathrm G}(4) := \sup_{r,s \ge 1}\ \sup_{0 \ne M \in \mathbb R^{r \times s}} \frac{Q_4(M)}{Q_1(M)},$$
where $Q_d(M) = \max_{u_i, v_j \in S^{d-1}} \sum_{i,j} M_{ij}\, u_i \cdot v_j$, let
$$c = \frac{35/27}{1 - \tau} = \frac{35000}{26001}, \qquad \tau = \frac{37}{1000}, \qquad \delta = \frac{317}{250000} = \frac{1268}{10^6}.$$
For the Bene–Vértesi cubic kernel $k_c(t) = t - c t^3$ on $S^3$ (with uniform probability surface measure $\sigma$), let $V_c = \iint k_c(\omega\cdot\omega')(\omega\cdot\omega')\,\mathrm d\sigma\,\mathrm d\sigma'$ and $\mathcal C_c = \sup_{f,g \in L^\infty(\sigma),\, \|f\|_\infty,\|g\|_\infty \le 1} \iint f(\omega) k_c(\omega\cdot\omega') g(\omega')\,\mathrm d\sigma\,\mathrm d\sigma'$. Then every pair of measurable responses $f, g : S^3 \to [-1, 1]$ satisfies
$$\Delta - \tau \Delta_0 \ge -\delta \mu^2, \qquad \mu = \frac{4}{3\pi},$$
where $\Delta = L_{c_4} - \mathcal B_{c_4}(f, g)$ and $\Delta_0 = L_0 - \mathcal B_0(f, g)$ are the deficits relative to aligned hemispheres at $c_4 = 35/27$ and $c = 0$, respectively. Consequently:
$$K_{\mathrm G}(4) \ge \frac{V_c}{\mathcal C_c} \ge \frac{9{,}563{,}625}{62{,}681{,}888}\,\pi^2 > 1.505844804648.$$
This strictly improves the prior lower bound $K_{\mathrm G}(4) \ge \frac{9{,}624{,}375}{63{,}093{,}368}\,\pi^2 < 1.505527076281$ of Marseille Team Maths (`hexagon:2612.01243v2`, 11 Dec 2026, Theorem 1.1 and Theorem 7.6) by strictly more than $+0.0003177283$.

### Corollary 1 (Finite-Matrix Lower Bound)

For every integer $N \ge 1$, there exists a nonzero real $N \times N$ matrix $A$ of rank at most $\binom{6}{3} = 20$ with
$$\frac{Q_4(A)}{Q_1(A)} \ge \bigl(1 - (N+1)^{-2/3}\bigr)^2 \frac{V_c}{\mathcal C_c}.$$
In particular, there exist real rank-$\le 20$ matrices with $Q_4(A)/Q_1(A) > 1.5058327579$ for $N = 500^3 - 1 = 124{,}999{,}999$, and $Q_4(A)/Q_1(A) > 1.5058417929$ for $N = 10^9 - 1 = 999{,}999{,}999$, both exceeding the prior continuous bound $\frac{9{,}624{,}375}{63{,}093{,}368}\,\pi^2$.

---

## Relation to Prior Work and New Ingredients

We build directly on the spherical cubic-kernel reduction, common-axis decomposition, half-meridian inequality, refined mass/tangent inequalities, and degree-6 $\mathrm{SO}(3)$-invariant identities of Marseille Team Maths (`hexagon:2612.01243v2`, Sections 2–7), which in turn analyze the cubic kernel $k_c(t) = t - c t^3$ introduced by Bene and Vértesi (`arXiv:2609.35399`). Earlier certified lower bounds on $K_{\mathrm G}(4)$ include $1.48579$ (`arXiv:2409.03739`, $60\times 360$), $1.486092$ (`arXiv:2611.22893`, $72\times 360$), the conditional threshold value $855\pi^2/5632 \approx 1.498315$ (`arXiv:2609.35399`), and the unconditional bound $9624375\pi^2/63093368 \approx 1.50552707628$ (`hexagon:2612.01243v2`, $\tau = 7/200$, $\delta = 1173/10^6$). Note that `hexagon:2612.03114v1` (16 Dec 2026) proves the hemispherical threshold for all $d \ge 3$ and improves $d \ge 5$, leaving $d = 4$ below our bound.

Our improvement introduces three self-contained, elementary strengthenings:

1. **Lemma 1 (Weighted Great-Circle Spectral Inequality):** On $S^1$, $\frac{8}{9}\|\mathcal P_1 s\|_2^2 + \|\mathcal P_3 s\|_2^2 \le \frac{8}{\pi^2}$ for all measurable $s : S^1 \to [-1, 1]$ (simultaneously sharp at $\sgn(\cos\phi)$ and $\sgn(\cos 3\phi)$). Taking its $(9/8)$-weighted dual and averaging over Haar-random great circles in $\mathrm{SO}(4)$ (accounting for the exact $50/50$ leakage of $\mathcal H_3(S^3)$ into circle frequencies $\pm 1$ and $\pm 3$) yields on $S^3$:
   $$\frac{17}{18}\|P_1 \varphi\|_2^2 + \|P_3 \varphi\|_2^2 \le \frac{17}{2\pi^2}$$
   for every measurable $\varphi : S^3 \to [-1, 1]$. This strictly improves the unweighted spectral lower bound from $80/(9\pi^2)$ (`hexagon:2612.01243v2`, Lemma 3.1) by $\frac{63 - 64(1-x)^2}{288}\beta > 0$ for all $x > 1 - 3\sqrt{7}/8 \approx 0.00784$ (in particular $+0.00366$ at $X = 6/25$).

2. **Lemma 2 (Unconditional Half-Meridian Surplus Bound, $K = 201/100$):** Building on `hexagon:2612.01243v2` Lemma 7.3 / Eq. (7.2) (which already establishes the $K_0 = 201/100$ polynomial inequality on the same four rectangles covering $[0,1]^2$), for every pair of measurable responses on $S^3$, the normalized opposite-half-meridian moments $(o, e, \ell)$ satisfy
   $$o^2 + 7e^2 + \frac{201}{100}\ell^2 \le 2\ell \qquad \text{a.e. on } S^2,$$
   and hence $\int (o^2 + 7e^2)\,\mathrm d\nu \le 2\theta - \frac{201}{100}\theta^2$ unconditionally. Using this in the coarse estimate upgrades the unconditional Jensen coefficient from $K = 3/2$ to $K = 201/100$ (re-verified from scratch via bidegree-$(20,38)$ Bernstein positivity of $H(u,v)$ in `verify.py`), and we also apply $A = 0, K = 7/3$ up to $x = 14/100$ (up from $11/100$).

3. **Lemma 3 (Pointwise Quadratic $Z$-Majorant with $j$-Pinning of $\theta$):** In the cubic-harmonic covariance estimate, rather than bounding $\chi - Z \le \chi + 1/\chi$ pointwise and applying Cauchy–Schwarz separately, we absorb $-\lambda(S_* + q_* v_J + U_3)$ directly inside the integral and majorize the pointwise integrand
   $$F_\theta(Z, u, \tilde e) := 2(1 - B_*\theta) Z u + \theta(\chi - Z)(A u^2 + 7\tilde e^2) - \lambda q_* u^2 \le c_0 + c_1 Z + c_2 Z^2$$
   for all $Z \in [-1/\chi, 6/\chi]$, $u = (\ell - \theta)/\theta \ge -1$, $|\tilde e| \le 1 + u$, and $\theta \in [t_{\mathrm{lo}}, T]$. Splitting into three ranges ($Z \in [-1/c_m, c_p]$ with $Z \le \chi$, $Z \in [c_m, c_p]$ with $Z > \chi$, and $Z \in [c_p, 6/c_m]$) reduces this to exact 1D cubic Bernstein discriminant checks $4 p_2 p_0 - p_1^2 \ge 0$ at the affine endpoints $\theta \in \{t_{\mathrm{lo}}, T\}$. Moreover, the case $j \ge d_j = 33/10000$ (for all $y \in [0, Y_0]$) is eliminated directly by the unconditional $K = 7/3, C_0$ bound on $[0, 94/1000]$ (retaining $-\varphi'(x) d_j$ to absorb $y < \varphi(x)$), pinning $\theta \ge t_{\mathrm{lo}} = \max(0, (u_{\mathrm{lo}} - Y_0 - d_j)/3)$ on the covariance branch.

---

## Complete Proof

### 1. Setup and Reduction to $G = (\Delta - \tau\Delta_0)/\mu^2 \ge -\delta$

On $S^3$ with uniform probability measure $\sigma$, write $\omega = (\rho\xi, z)$ with $\xi \in S^2$, $z \in [-1, 1]$, $\rho = \sqrt{1-z^2}$, $\mathrm d\sigma = \gamma\rho\,\mathrm d z\,\mathrm d\nu(\xi)$, $\gamma = 2/\pi$, and $\mu = \int |z|\,\mathrm d\sigma = 4/(3\pi)$, so $\mu^2 = 16/(9\pi^2)$. For $c \ge 0$, the identity vector score and aligned-hemisphere sign score are (`hexagon:2612.01243v2`, Eq. (1.2), derived via $\mathbb E[(\omega\cdot\omega')^2]=1/4$, $\mathbb E[(\omega\cdot\omega')^4]=1/8$, and $\|M_3(H_e)\|_{\mathrm F}^2 = 13\mu^2/25$):
$$V_c = \frac{1}{4}\left(1 - \frac{c}{2}\right), \qquad L_c = \mu^2\left(1 - \frac{13c}{25}\right).$$
With $c_4 = 35/27$ and $c = c_4/(1-\tau)$, the identity $(1-\tau)k_c = k_{c_4} - \tau k_0$ gives
$$(1-\tau)(\mathcal B_c(f, g) - L_c) = \tau\Delta_0 - \Delta = -\mu^2 G.$$
If every response pair satisfies $G \ge -\delta$, then $(1-\tau)\mathcal C_c/\mu^2 \le (1-\tau)(1 - 13c/25) + \delta = \frac{44}{135} - \tau + \delta$, while $(1-\tau)V_c/\mu^2 = \frac{19 - 54\tau}{384}\pi^2$. Both exact identities are asserted in `verify.py`. Dividing gives
$$\frac{V_c}{\mathcal C_c} \ge \frac{(19 - 54\tau)\pi^2}{384(44/135 - \tau + \delta)} = \frac{9{,}563{,}625}{62{,}681{,}888}\,\pi^2.$$
Applying the random-diameter rounding proposition (`hexagon:2612.01243v2`, Proposition 2.1): for $N$ i.i.d. uniform vectors $u_1,\dots,u_N$ and $v_1,\dots,v_N$ on $S^3$, defining $a_{ij} = \iint_{i_u(\omega)=i, i_v(\omega')=j} s_u(\omega)s_v(\omega') k_c(\omega\cdot\omega')\,\mathrm d\sigma\,\mathrm d\sigma'$ yields a matrix of rank $\le \binom{6}{3} = 20$ with $Q_1(A) \le \mathcal C_c$ and $\mathbb E S_A(u,v) = a_N^2 V_c$, where $a_N = \mathbb E \max_{1\le i\le N}|\omega\cdot u_i| \ge 1 - (N+1)^{-2/3}$. Thus some realization satisfies $Q_4(A)/Q_1(A) \ge (1 - (N+1)^{-2/3})^2 V_c/\mathcal C_c$. Letting $N \to \infty$ gives $K_{\mathrm G}(4) \ge V_c/\mathcal C_c$.

Taking odd parts $f_o, g_o$, set $s = (f_o + g_o)/2$, $w = (f_o - g_o)/2$ (so $|s| + |w| \le 1$), rotate $e_4$ so $M_1(s) = M e_4$ with $M \ge 0$, and let $\mathbb E$ denote expectation over the northern hemisphere ($\mathrm d\kappa(z)\,\mathrm d\nu(\xi)$, $\mathrm d\kappa(z) = 2\gamma\rho\,\mathrm d z$). Put $U = 1 - s \ge |w|$, $q = \mathbb E[zU]$, $r = \mathbb E[z^3U]$, $x = q/\mu$, $y = r/\mu$ ($0 \le y \le x \le 1$). Then $M = \mu(1-x)$, $R = \mathbb E[z^3 s] = \frac{2\mu}{5} - r$, and $\Delta_0 = \mu^2(2x - x^2) + \|P_1 w\|_2^2/4$.

---

### 2. Lemma 1 (Weighted Great-Circle Bound) and Improved Spectral Estimate

**Lemma 1.** *For every measurable $s : S^1 \to [-1, 1]$ (with uniform measure $\mathrm d\phi/(2\pi)$ and projections $\mathcal P_1, \mathcal P_3$ onto frequencies $\pm 1, \pm 3$),*
$$\frac{8}{9}\|\mathcal P_1 s\|_2^2 + \|\mathcal P_3 s\|_2^2 \le \frac{8}{\pi^2}, \tag{1a}$$
*and consequently, for every measurable $\varphi : S^3 \to [-1, 1]$,*
$$\frac{17}{18}\|P_1 \varphi\|_2^2 + \|P_3 \varphi\|_2^2 \le \frac{17}{2\pi^2}. \tag{1b}$$

*Proof.* First prove (1a) on $S^1$. For any nonzero real trigonometric polynomial $h_C$ in $\mathrm{ran}(\mathcal P_1 + \mathcal P_3)$, put $s_h = \sgn h_C$. As proved in `hexagon:2612.01243v2` Lemma 3.1, $e^{3i\phi} h_C(\phi)$ has at most six zeros and $h_C(\phi + \pi) = -h_C(\phi)$, so $s_h$ has either two or six sign changes.
- With two antipodal changes, $\|\mathcal P_1 s_h\|_2^2 = 8/\pi^2$ and $\|\mathcal P_3 s_h\|_2^2 = 8/(9\pi^2)$, so $\frac{8}{9}\|\mathcal P_1 s_h\|_2^2 + \|\mathcal P_3 s_h\|_2^2 = 8/\pi^2$.
- With six changes and successive half-turn gaps $\vartheta_1, \vartheta_2, \vartheta_3 > 0$ summing to $\pi$, put $\mathcal S = \prod_{i=1}^3 \sin(\vartheta_i/2) > 0$ and $\mathcal R = \prod_{i=1}^3 (1 + 2\cos\vartheta_i)$. Then
  $$\|\mathcal P_1 s_h\|_2^2 = \frac{8}{\pi^2}(1 - 8\mathcal S), \qquad \|\mathcal P_3 s_h\|_2^2 = \frac{8}{9\pi^2}(1 + 8\mathcal S\mathcal R).$$
  At most one $\vartheta_i$ exceeds $2\pi/3$; if $\mathcal R > 0$, all three factors are positive and concavity of $\log(1 + 2\cos t)$ on $(0, 2\pi/3)$ (second derivative $-2(2+\cos t)/(1+2\cos t)^2 < 0$) gives $\mathcal R \le (1 + 2\cos(\pi/3))^3 = 8$ by Jensen's inequality. (If $\mathcal R \le 0$, $\mathcal R \le 8$ holds trivially.) Therefore
  $$\frac{8}{9}\|\mathcal P_1 s_h\|_2^2 + \|\mathcal P_3 s_h\|_2^2 = \frac{8}{\pi^2}\left(1 + \frac{8\mathcal S}{9}(\mathcal R - 8)\right) \le \frac{8}{\pi^2}.$$

Now take any $h_C \in \mathrm{ran}(\mathcal P_1 + \mathcal P_3)$ on $S^1$. Applying Cauchy–Schwarz with reciprocal weights $9/8$ and $1$ gives the dual inequality (trivially true if $h_C = 0$):
$$\|h_C\|_1 = \langle h_C, s_h\rangle = \left\langle \sqrt{\tfrac{9}{8}}\mathcal P_1 h_C,\, \sqrt{\tfrac{8}{9}}\mathcal P_1 s_h\right\rangle + \langle \mathcal P_3 h_C, \mathcal P_3 s_h\rangle \le \sqrt{\tfrac{8}{\pi^2}}\,\sqrt{\tfrac{9}{8}\|\mathcal P_1 h_C\|_2^2 + \|\mathcal P_3 h_C\|_2^2}. \tag{1c}$$
(In particular, taking $h_C = \frac{8}{9}\mathcal P_1 s + \mathcal P_3 s$ yields $\frac{8}{9}\|\mathcal P_1 s\|_2^2 + \|\mathcal P_3 s\|_2^2 = \langle h_C, s\rangle \le \|h_C\|_1 \le \sqrt{\frac{8}{\pi^2}}\sqrt{\frac{8}{9}\|\mathcal P_1 s\|_2^2 + \|\mathcal P_3 s\|_2^2}$, establishing (1a) for all measurable $s : S^1 \to [-1, 1]$.)

To deduce (1b) on $S^3$, set $h = w P_1\varphi + P_3\varphi$ with $w = 17/18$, and write $h_1 = w P_1\varphi$, $h_3 = P_3\varphi$. Restricting $h$ to any great circle $C \subset S^3$ yields an odd trigonometric polynomial of degree $\le 3$, so $h|_C \in \mathrm{ran}(\mathcal P_1 + \mathcal P_3)$ with $\mathcal P_1(h|_C) = h_1|_C + \mathcal P_1(h_3|_C)$ and $\mathcal P_3(h|_C) = \mathcal P_3(h_3|_C)$. Average over a Haar-random great circle $C = g C_0$ ($g \in \mathrm{SO}(4)$):
- Since $\mathcal P_1$ is self-adjoint, $\mathcal P_1(h_1|_C) = h_1|_C$, and $\mathcal H_1(S^3) \perp \mathcal H_3(S^3)$, the cross-term vanishes:
  $$\mathbb E_C[\langle h_1|_C, \mathcal P_1(h_3|_C)\rangle] = \mathbb E_C[\langle h_1|_C, h_3|_C\rangle] = \langle h_1, h_3\rangle = 0.$$
- For $k \in \{1, 3\}$, the quadratic form $u \mapsto \mathbb E_C[\|\mathcal P_k(u|_C)\|_2^2]$ on $\mathcal H_3(S^3)$ is $\mathrm{SO}(4)$-invariant. By $\mathrm{SO}(4)$-irreducibility of $\mathcal H_3(S^3)$ it equals $\kappa_k \|u\|_2^2$ for constants $\kappa_1, \kappa_3$ with $\kappa_1 + \kappa_3 = 1$. Testing on $u(\omega) = z^3 - z/2 \in \mathcal H_3(S^3)$ (which is harmonic in $\mathbb R^4$ as $z^3 - \frac{1}{2}|\omega|^2 z$, with $\|u\|_2^2 = \frac{5}{64} - \frac{1}{8} + \frac{1}{16} = \frac{1}{64}$), on a random circle we have $z|_C(\tilde t) = r\cos\tilde t$ with $r^2 \sim \mathrm{Unif}[0, 1]$ (the law of $\omega_1^2 + \omega_2^2$ on $S^3$), so $u|_C(\tilde t) = \frac{r^3}{4}\cos 3\tilde t + r(\frac{3}{4}r^2 - \frac{1}{2})\cos\tilde t$. Exact integration gives
  $$\mathbb E_C[\|\mathcal P_3(u|_C)\|_2^2] = \frac{1}{32}\mathbb E[r^6] = \frac{1}{128}, \qquad \mathbb E_C[\|\mathcal P_1(u|_C)\|_2^2] = \frac{1}{2}\mathbb E\!\left[\frac{9}{16}r^6 - \frac{3}{4}r^4 + \frac{1}{4}r^2\right] = \frac{1}{128},$$
  hence $\kappa_1 = \kappa_3 = 1/2$.

Consequently, with $w = 17/18$ (so $\frac{9}{8}w^2 = \frac{17}{16}w$ and $\frac{9}{8}\cdot\frac{1}{2} + \frac{1}{2} = \frac{17}{16}$),
$$\mathbb E_C\!\left[\frac{9}{8}\|\mathcal P_1(h|_C)\|_2^2 + \|\mathcal P_3(h|_C)\|_2^2\right] = \frac{9}{8}w^2\|P_1\varphi\|_2^2 + \frac{17}{16}\|P_3\varphi\|_2^2 = \frac{17}{16}\left(\frac{17}{18}\|P_1\varphi\|_2^2 + \|P_3\varphi\|_2^2\right).$$
Write $Q(\varphi) = \frac{17}{18}\|P_1\varphi\|_2^2 + \|P_3\varphi\|_2^2 = \langle h, \varphi\rangle$. Applying (1c) pointwise to $h|_C$, averaging over $C$, and applying Cauchy–Schwarz yields
$$Q(\varphi) \le \|h\|_1 = \mathbb E_C[\|h|_C\|_1] \le \sqrt{\frac{8}{\pi^2}}\,\sqrt{\frac{17}{16}\,Q(\varphi)} = \sqrt{\frac{17}{2\pi^2}\,Q(\varphi)},$$
whence $Q(\varphi) \le 17/(2\pi^2)$. $\square$

*(Remark: within the family $w_1\|\mathcal P_1 s\|_2^2 + \|\mathcal P_3 s\|_2^2 \le \frac{8}{\pi^2}(w_1 + \frac{1}{9})$ for $w_1 \ge 8/9$, the resulting $S^3$ constant is proportional to $(w_1 + \frac{1}{9})(1 + \frac{1}{w_1})$, which is minimized at $w_1 = 8/9$ since its unique positive minimum is at $w_1 = 1/3$.)*

*Consequence on $S^3$.* By the Funk–Hecke formula (`hexagon:2612.01243v2`, Eq. (2.3)), $\mathcal B_{c_4} = \alpha P_1 - \beta P_3$ with $\alpha = \frac{1}{4} - \frac{35}{27}\cdot\frac{3}{24} = \frac{19}{216}$, $\beta = \frac{35}{27}\cdot\frac{6}{192} = \frac{35}{864}$, and $L_{c_4}/\mu^2 = 4(\alpha - \frac{4}{25}\beta) = \frac{44}{135}$. Applying (1b) to $f_o = s + w$ and $g_o = s - w$ and using the parallelogram law gives
$$\frac{17}{18}(\|P_1 s\|_2^2 + \|P_1 w\|_2^2) + \|P_3 s\|_2^2 + \|P_3 w\|_2^2 \le \frac{17}{2\pi^2}.$$
Substituting this upper bound on $\|P_3 w\|_2^2$ into $\mathcal B_{c_4}(s, s) - \mathcal B_{c_4}(w, w)$ yields
$$\mathcal B_{c_4}(f, g) \le \frac{17\beta}{2\pi^2} + 4\left(\alpha - \frac{17}{18}\beta\right)M^2 - 2\beta\|P_3 s\|_2^2 - \left(\alpha + \frac{17}{18}\beta\right)\|P_1 w\|_2^2.$$
Using $\|P_3 s\|_2^2 \ge 64(R - M/2)^2 = 64\mu^2(\frac{x}{2} - \frac{1}{10} - y)^2$ (projection onto $z^3 - z/2$, norm squared $1/64$), dropping $(\alpha + \frac{17}{18}\beta - \tau/4)\|P_1 w\|_2^2 \ge 0$ (since $\alpha + \frac{17}{18}\beta - \tau/4 \approx +0.11697 > 0$ at $\tau = 37/1000$), and dividing by $\mu^2 = 16/(9\pi^2)$ gives
$$G \ge H_\tau^{\mathrm w}(x) + \frac{140}{27}\left(\frac{x}{2} - \frac{1}{10} - y\right)^2, \qquad H_\tau^{\mathrm w}(x) := \frac{18281}{138240} - \frac{773}{3888}(1-x)^2 - \tau(2x - x^2),$$
where $\frac{18281}{138240} = \frac{44}{135} - \frac{595}{3072}$ (with $\frac{595}{3072} = \frac{153}{32}\beta$) and $\frac{773}{3888} = 4(\alpha - \frac{17}{18}\beta)$. (Compare the unweighted coefficients $\frac{44}{135} - \frac{175}{864}$ and $\frac{41}{216}$: the difference is $\frac{245}{27648} - \frac{35}{3888}(1-x)^2 = \frac{63 - 64(1-x)^2}{288}\beta$, which is strictly positive for all $x > 1 - 3\sqrt{7}/8 \approx 0.00784$, in particular for all $x \ge 1/100$.)

With cutoffs $X = 6/25 = 0.24$, $Y = 1/25 = 0.04$:
- For $x \ge X$: since $\frac{\mathrm d}{\mathrm d x} H_\tau^{\mathrm w}(x) = 2(\frac{773}{3888} - \tau)(1-x) \ge 0$, we have $G \ge H_\tau^{\mathrm w}(X) > -\delta$ (with margin $H_\tau^{\mathrm w}(X) + \delta \approx +0.003044$).
- For $x \le X$ and $y \ge Y$: we have $\frac{x}{2} - \frac{1}{10} \le Y$, so the quadratic in $x$ given by $H_\tau^{\mathrm w}(x) + \frac{140}{27}(\frac{x}{2} - \frac{1}{10} - Y)^2$ has positive leading coefficient $\tau - \frac{773}{3888} + \frac{35}{27}$ and global minimum (at $x \approx 0.1773$) $> -\delta$ (margin $\approx +0.000658$).

Thus it remains to prove $G \ge -\delta$ on the rectangle $[0, X] \times [0, Y]$.

---

### 3. Half-Meridian Surplus, Unconditional $K = 201/100$, and Spatial Bounds

Retain the normalized equatorial functions $o = O/(2\gamma)$, $e = E/(2\gamma)$, $\ell = J/(2\gamma)$ on $(S^2, \nu)$ from `hexagon:2612.01243v2` Section 4–5 and Section 7.1, with $|e| \le \ell \le 1/5$, $j = \mathbb E[z\rho^2(U - |w|)]/\mu \ge 0$, $\theta = \int \ell\,\mathrm d\nu$, $3\theta = x - y - j$, and $v_J = \int (\ell - \theta)^2\,\mathrm d\nu$. Let $B_* = 7/3$ and $K_0 = 201/100$.

**Lemma 2 (Unconditional $K_0 = 201/100$).** *For almost every $\xi \in S^2$,*
$$o^2 + 7e^2 + \frac{201}{100}\ell^2 \le 2\ell,$$
*and consequently $\int (o^2 + 7e^2)\,\mathrm d\nu \le 2\theta - \frac{201}{100}\theta^2$ for every pair of measurable responses on $S^3$.*

*Proof.* Apply the two-interval convexity reduction of `hexagon:2612.01243v2` Lemma 5.1 and Lemma 7.3 to $-s_0(o, e, \ell) = o^2 + 7e^2 + K_0 \ell^2 - 2\ell$, with threshold $\Lambda = 1 - K_0\ell > 0$ (since $\ell \le 1/5$). Two initial intervals $I_1, I_2$ with moments $X_i = \int_{I_i} z(1-z^2)^{3/2}\,\mathrm d z \in [0, 1/5]$ and $Y_i = \int_{I_i}(1-z^2)^2\,\mathrm d z$ yield Type-1 triple $(b, d_0, m) = ((Y_1+Y_2)/2, |X_1-X_2|/2, (X_1+X_2)/2)$ and (ordering $X_1 \le X_2$, $M_* = 1/5$) Type-2 triple $(b, M_* - m, M_* - d_0)$. Subtracting $-s_0$ at Type 1 from Type 2 yields
$$(M_* - X_2)\bigl[7(M_* - X_1) + K_0(M_* + X_1) - 2\bigr] \le (M_* - X_2)\left(\frac{7 + K_0}{5} - 2\right) \le 0,$$
since $K_0 < 7$ and $7 + K_0 = 901/100 < 10$. Hence it suffices to verify $b^2 + 7d_0^2 + K_0 m^2 \le 2m$ for Type-1 pairs:
- For $0 \le m \le 6/77$: Lemma 5.1 of `hexagon:2612.01243v2` (and Eq. (7.2) proof lines) gives $b^2 + 7d_0^2 + \frac{7}{3}m^2 \le 2m$, and $K_0 < 7/3$.
- For $6/77 \le m \le 1/5$: parametrizing $z_i = 2s_i/(1+s_i^2)$ with $(s_1, s_2) = (uv, v) \in [0, 1]^2$ gives $X_i = E(s_i)/(15 D(s_i))$, $Y_i = N(s_i)/(15 D(s_i))$ (verified symbolically by differentiation in `verify.py`, with $X(1)=1/5$, $Y(1)=8/15$). Clearing denominators reduces $2m - b^2 - 7d_0^2 - K_0 m^2 \ge 0$ to nonnegativity of the bidegree-$(20, 38)$ polynomial $H(u,v) = (6000 D_* E_+ - 700 E_-^2 - 100 N_+^2 - 201 E_+^2)/v^2$. `verify.py` verifies in exact `Fraction` arithmetic that all Bernstein coefficients of $H$ are nonnegative on the four rectangles $[1/2,1]\times[0,1]$, $[0,1/2]\times[0,1/2]$, $[0,1/4]\times[1/2,1]$, and $[1/4,1/2]\times[1/2,1]$ covering $[0,1]^2$.

Integrating over $S^2$ and using $\int \ell^2\,\mathrm d\nu \ge \theta^2$ completes the proof. $\square$

The exact rational constants (matching `hexagon:2612.01243v2` Section 7.3 with $\tau = 37/1000$) are
$$C_0 = \frac{185}{36} + \frac{25}{16}\frac{(4/9)\tau}{4/9 - \tau}, \qquad C_1 = \frac{42}{9} + \frac{49/81}{2/9 - \tau}, \qquad D_v = \frac{259}{54} + \frac{49}{4}\frac{(2/9)\tau}{2/9 - \tau}.$$
For $K > 0$, put $\eta_K = 2K/27$ and
$$P_{K, C}(x, y) = \left(\frac{8}{27} + \tau + \eta_K\right)x^2 - 2\tau x + \frac{26}{27}y - \left(\frac{70}{27} + \frac{C}{3} + 2\eta_K\right)xy + \left(\frac{70}{27} + \frac{C}{3} - D_v - \frac{3C^2}{70} + \eta_K\right)y^2.$$
We obtain the two lower bounds:
- **Fine estimate** (when $0 \le A < B_*$ and $0 \le \theta \le T$ satisfy Lemma 7.3 of `hexagon:2612.01243v2`, so $s_* := 2\ell - o^2 - 7e^2 - A\ell^2 - (B_* - A)(2\theta\ell - \theta^2) \ge 0$ a.e., with $S_* = \int s_*\,\mathrm d\nu$, $h = \Pi_3 o$, $U_3 = \|o - h\|_2^2$):
  $$G \ge P_{K, C_1}(x, y) + \left(\frac{4}{9} - 2\eta_K x\right)j + \frac{2}{3}\bigl[S_* + A v_J + U_3 - (K - B_*)\theta^2\bigr]. \tag{1}$$
- **Coarse estimate**:
  $$G \ge P_{K, C_0}(x, y) + \left(\frac{4}{9} - 2\eta_K x\right)j. \tag{2}$$
  By Lemma 2, (2) holds unconditionally for $K = K_0 = 201/100$. Moreover, for $x \le x_{\mathrm{mid}} := 14/100$ we have $\theta \le T_{\mathrm{mid}} = 14/300$, $\rho_{\mathrm{mid}} = 77 T_{\mathrm{mid}}/6 = 539/900 \le 1$, $B_*(2\rho_{\mathrm{mid}} - \rho_{\mathrm{mid}}^2) \le K_0$, $7/5 + 2 B_* T_{\mathrm{mid}} \le 2$, and $B_* T_{\mathrm{mid}} < 1$, so Lemma 7.3 applies with $A = 0$ and gives (2) with $K = B_* = 7/3$.

We also have the mass-distribution inequality (`hexagon:2612.01243v2`, Lemma 7.2): with $\varphi(u) = u^2/3 + u^3/27$,
$$y - \varphi(x) + \varphi'(x)j \ge 3(1 - \varphi'(x))v_J. \tag{3}$$
Since $\partial_y P_{K, C_0}(x, t) = \frac{26}{27} + c_{xy} x + 2 c_{yy} t$ has $c_{xy} < 0$ and $c_{yy} < 0$, we have $\partial_y P_{K, C_0}(x, t) \le 26/27 < 1$ and concavity in $y$ on $[0, X] \times [0, Y]$. Combined with $4/9 - 2\eta_K x \ge \varphi'(x) \ge 0$ on $[0, X]$ for $K \in \{B_*, K_0\}$ (verified in `verify.py`: at $X = 6/25$, $4/9 - 2\eta_{K_0} X \approx 0.3730 \ge \varphi'(X) = 0.1664$), concavity reduces $y \in [y_{\mathrm{low}}, Y]$ to the endpoints $y_{\mathrm{low}}$ and $Y$ (dropping $(4/9 - 2\eta_K x)j \ge 0$), while any point with $y < \varphi(x)$ satisfies $P_{K, C_0}(x, y) - P_{K, C_0}(x, \varphi(x)) = -\int_y^{\varphi(x)} \partial_y P_{K, C_0}(x, t)\,\mathrm dt \ge y - \varphi(x) \ge -\varphi'(x)j \ge -(4/9 - 2\eta_K x)j$ by (3), reducing to $y = \varphi(x)$. Setting $x_{\mathrm{fine}} = 94/1000$, $Y_0 = 3/1000$ (with $\varphi(x_{\mathrm{fine}}) \approx 0.002976 < Y_0$ and $\varphi(X) = 0.019712 \le Y$), `verify.py` certifies $P_{K, C_0}(x, y) + \delta \ge 0$ via 16-subinterval exact 1D Bernstein expansions on:
- $x \in [0, x_{\mathrm{fine}}]$, $y \in [Y_0, Y]$, $K = B_*$ (minimum Bernstein coeffs: $+3.10\times 10^{-4}$ at $Y_0$, $+1.65\times 10^{-2}$ at $Y$);
- $x \in [x_{\mathrm{fine}}, x_{\mathrm{mid}}]$, $y \in [\varphi(x), Y]$, $K = B_*$ (minimums: $+3.25\times 10^{-4}$ at $\varphi(x)$, $+9.98\times 10^{-3}$ at $Y$);
- $x \in [x_{\mathrm{mid}}, X]$, $y \in [\varphi(x), Y]$, $K = K_0$ (minimums: $+2.36\times 10^{-3}$ at $\varphi(x)$, $+2.17\times 10^{-3}$ at $Y$).

This covers all of $[0, X] \times [0, Y]$ except the fine rectangle $\mathcal R_{\mathrm{fine}} = [0, x_{\mathrm{fine}}] \times [0, Y_0]$.

---

### 4. Lemma 3 (Pointwise Quadratic $Z$-Majorant with $j$-Pinning) and Fine Region

Let $h = \Pi_3 o \in \mathcal H_3(S^2)$, $N = \int h^2\,\mathrm d\nu$, $V = \int h^4\,\mathrm d\nu - N^2$, $Q = \Pi_3(h\Pi_2(h^2))$, and $D_3 = (I - \Pi_3)(h^3)$. In `verify.py`, we verify from scratch:
- via exact polarization over all $28$ pairs and $210$ quadruples of the $7$ basis symmetric trace-free $3$-tensors on $\mathbb R^3$, that $\int h^2 = \frac{2}{35}\tr L$ and $\int h^4 = \frac{4}{715}(\tr L)^2 + \frac{24}{5005}\tr(L^2)$ (where $L_{ij} = \sum_{p,q} T_{ipq} T_{jpq}$), hence $\tr(L^2) \ge (\tr L)^2/3$ gives $\chi^2 := V/N^2 \ge 172/143$ for $N > 0$;
- via exact series expansion of $\prod_{m=-3}^3 (1 - z t^m)^{-1} \bmod z^7$, that the space of degree-6 $\mathrm{SO}(3)$ invariants of $h$ has dimension $58 - 55 = 3$;
- by exact rational monomial integration on the three harmonic polynomials $2z^3 - 3(x^2+y^2)z$, $(x^2-y^2)z$, $x^3 - 3xy^2$ (determinant $-33554432/15650083589765625 \ne 0$), that
  $$\|D_3\|_2^2 = a_0 N^3 + a_1 N V + a_2 \|Q\|_2^2, \qquad \langle Q, h\rangle = \|\Pi_2(h^2)\|_2^2 = b_0 N^2 + b_1 V,$$
  with $(a_0, a_1, a_2) = (-\frac{349326320}{6605027}, \frac{2073785}{46189}, -\frac{228308787}{6605027})$ and $(b_0, b_1) = (-\frac{172}{63}, \frac{143}{63})$.

Since $a_2 < 0$ and $\|Q\|_2^2 \ge \langle Q, h\rangle^2/N$, we have $0 \le \Gamma := \|D_3\|_2^2/(\chi^2 N^3) \le g_0(\chi^2) := (a_0 + a_1 \chi^2 + a_2(b_0 + b_1 \chi^2)^2)/\chi^2$. Because $a_0 + a_2 b_0^2 < 0$, $g_0$ is concave on $(0, \infty)$; moreover $g_0(3/2) < 0$ and $g_0'(3/2) < 0$, so $\chi^2 \in [172/143, 3/2)$.

**Lemma 3.** *Fix $0 \le u_{\mathrm{lo}} < u_{\mathrm{hi}} \le x_{\mathrm{fine}}$, $k > 0$, $K = B_* + k$, $T = (u_{\mathrm{hi}} - \varphi(u_{\mathrm{hi}}))/3$, $\rho = 77T/6 \le 1$, and $A = B_* - (B_* - K_0)/(1-\rho)^2 \in [0, B_*)$. Assume $\varphi(u_{\mathrm{hi}}) \le Y_0$, $(A, T)$ satisfies Lemma 7.3 of `hexagon:2612.01243v2`, $0 < \partial_y P_{K, C_1}(u_{\mathrm{hi}}, Y_0) \le 1$, $4/9 - 2\eta_K u_{\mathrm{hi}} \ge \varphi'(u_{\mathrm{hi}})$, and set $p = \frac{9}{2}\partial_y P_{K, C_1}(u_{\mathrm{hi}}, Y_0)(1 - \varphi'(u_{\mathrm{hi}})) > 0$, $q_* = A + p > 0$, $R = \max(1, (A+7)/q_*)$. Assume $B_* T < 1$, $(B_* + 7 + R k) T < 2$, and let $t_{\mathrm{lo}} = \max(0, (u_{\mathrm{lo}} - Y_0 - d_j)/3)$. Suppose that for every cell $[c_m, c_p]$ with $1 \le c_m \le c_p$ and $\Gamma \le g$ in a cover of $\{\chi \in [\sqrt{172/143}, \sqrt{3/2}] : g_0(\chi^2) \ge 0\}$, there exist rationals $\lambda > d := (c_p + 1/c_m)T$ and $c_0, c_1, c_2$ such that:*
1. *(Gap condition)* $2 c_m - c_p B_* T - \lambda k - \dfrac{g T (2 - B_* T)}{\lambda - d} > c_0 + c_2$;
2. *(Case 1, for $\theta \in \{t_{\mathrm{lo}}, T\}$ and $Z \in [-1/c_m, c_p]$)* $p_2(\theta, Z) > 0$ and $4 p_2(\theta, Z) p_0(\theta, Z) - p_1(\theta, Z)^2 \ge 0$, where
   $$p_2 = \lambda q_* - \theta(c_p - Z)(A + 7), \quad p_1 = 2(1 - B_*\theta) Z + 14\theta(c_p - Z), \quad p_0 = c_0 + c_1 Z + c_2 Z^2 - 7\theta(c_p - Z);$$
3. *(Case 2a, for $\theta \in \{t_{\mathrm{lo}}, T\}$ and $Z \in [c_m, c_p]$)* $\lambda q_* > 0$ and $4 \lambda q_* r_0(Z) - r_1(\theta, Z)^2 \ge 0$, where
   $$r_1 = 2(1 - B_*\theta) Z, \quad r_0 = c_0 + c_1 Z + c_2 Z^2;$$
4. *(Case 2b, for $\theta \in \{t_{\mathrm{lo}}, T\}$ and $Z \in [c_p, 6/c_m]$)* $r_{2\mathrm b}(\theta, Z) > 0$ and $4 r_{2\mathrm b}(\theta, Z) r_0(Z) - r_1(\theta, Z)^2 \ge 0$, where
   $$r_{2\mathrm b} = \lambda q_* - \theta(c_p - Z) A.$$

*Then every response pair with $x \in [u_{\mathrm{lo}}, u_{\mathrm{hi}}]$, $y \in [0, Y_0]$, and $0 \le j < d_j$ satisfies $S_* + q_* v_J + U_3 \ge k\theta^2$, and hence $G \ge P_{K, C_1}(x, \varphi(x))$.*

*Proof.* First note that $y - \varphi(x) + \varphi'(x) j \ge 0$ by (3), so $x - y - j \le x - \varphi(x) - (1 - \varphi'(x))j \le x - \varphi(x) \le u_{\mathrm{hi}} - \varphi(u_{\mathrm{hi}})$ (since $\varphi' \le 7/9 < 1$), while $y \le Y_0$ and $j < d_j$ give $x - y - j \ge u_{\mathrm{lo}} - Y_0 - d_j$. Thus $t_{\mathrm{lo}} \le \theta \le T$. Suppose for contradiction that $S_* + q_* v_J + U_3 < k\theta^2$. Then $\theta > 0$ and, using $\int e^2\,\mathrm d\nu \le \int \ell^2\,\mathrm d\nu = \theta^2 + v_J$,
$$N = 2\theta - B_*\theta^2 - A v_J - S_* - U_3 - 7\int e^2\,\mathrm d\nu \ge 2\theta - (B_* + 7 + R k)\theta^2 > 0.$$
Also $N \le \theta(2 - B_*\theta) \le T(2 - B_* T)$ since $\theta \le T$ and $B_* T < 1$ (so $t \mapsto t(2 - B_* t)$ increases on $[0, T]$). Hence $2\sqrt{\Gamma N U_3}/\theta = 2\sqrt{\Gamma N}\,z_2 \le 2\sqrt{g T(2 - B_* T)}\,z_2$, where $z_2 = \sqrt{U_3}/\theta$.

Define $Z = (h^2 - N)/(\chi N)$. Then $\int Z\,\mathrm d\nu = 0$, $\int Z^2\,\mathrm d\nu = 1$, and by the addition formula on $S^2$ ($\dim\mathcal H_3(S^2) = 7$), $0 \le h^2 \le 7N$, so $-1/\chi \le Z \le 6/\chi$. Since $h - o \perp \mathcal H_3(S^2)$, $\int (\chi - Z) h^2\,\mathrm d\nu = 0$, and $o^2 - h^2 = (h-o)^2 - 2h(h-o)$,
$$\int (\chi - Z) o^2\,\mathrm d\nu = \int (\chi - Z)(h-o)^2\,\mathrm d\nu + 2\frac{\langle D_3, h - o\rangle}{\chi N} \le (\chi + 1/\chi) U_3 + 2\sqrt{\Gamma N U_3}.$$
Substituting $o^2 = 2\theta - B_*\theta^2 + 2(1 - B_*\theta) b - A b^2 - s_* - 7e^2$ (with $b = \ell - \theta$), subtracting $\lambda(S_* + q_* v_J + U_3)/\theta^2 < \lambda k$ (equivalently multiplying by $\theta$ and subtracting $\lambda(S_* + q_* v_J + U_3)/\theta < \lambda k\theta$), and dividing by $\theta$ yields
$$2\chi - \chi B_*\theta - \lambda k < 2\sqrt{\Gamma N}\,z_2 - (\lambda - (\chi + 1/\chi)\theta) z_2^2 + \int F_\theta(Z, u, \tilde e)\,\mathrm d\nu,$$
where $u = b/\theta \ge -1$, $\tilde e = e/\theta$ ($|\tilde e| \le 1 + u$), and $F_\theta(Z, u, \tilde e) = 2(1 - B_*\theta) Z u + \theta(\chi - Z)(A u^2 + 7\tilde e^2) - \lambda q_* u^2$ (having dropped $((\chi - Z)\theta - \lambda) s_*/\theta^2 \le (d - \lambda) s_*/\theta^2 \le 0$).

Since $\chi \in [c_m, c_p]$, we have $\chi + 1/\chi \le c_p + 1/c_m$ (as $c_m \ge 1$ and $t \mapsto t + 1/t$ increases on $[1,\infty)$), so $(\chi + 1/\chi)\theta \le d < \lambda$. Completing the square in $z_2$ bounds the $z_2$ terms by $g T(2 - B_* T)/(\lambda - d)$.

For $F_\theta(Z, u, \tilde e)$, note $Z \in [-1/c_m, 6/c_m]$ and split on $Z \le \chi$ vs. $Z > \chi$ (using $\chi \in [c_m, c_p]$):
- **If $Z \le \chi$:** then $Z \in [-1/c_m, c_p]$ and $0 \le \chi - Z \le c_p - Z$. Since $A u^2 + 7\tilde e^2 \ge 0$ and $\tilde e^2 \le (1 + u)^2$, we have
  $$c_0 + c_1 Z + c_2 Z^2 - F_\theta(Z, u, \tilde e) \ge p_2(\theta, Z) u^2 - p_1(\theta, Z) u + p_0(\theta, Z).$$
  The right-hand side is affine in $\theta$, so condition (2) at $\theta \in \{t_{\mathrm{lo}}, T\}$ implies it is nonnegative for all $u \in \mathbb R$ and all $\theta \in [t_{\mathrm{lo}}, T]$.
- **If $\chi < Z \le c_p$:** then $Z \in [c_m, c_p]$ and $\chi - Z < 0$. Since $A u^2 + 7\tilde e^2 \ge 0$, dropping $\theta(\chi - Z)(A u^2 + 7\tilde e^2) \le 0$ gives
  $$c_0 + c_1 Z + c_2 Z^2 - F_\theta(Z, u, \tilde e) \ge \lambda q_* u^2 - r_1(\theta, Z) u + r_0(Z).$$
  Again affine in $\theta$, condition (3) at $\theta \in \{t_{\mathrm{lo}}, T\}$ implies nonnegativity for all $u \in \mathbb R$ and all $\theta \in [t_{\mathrm{lo}}, T]$.
- **If $Z > c_p$:** then $Z \in [c_p, 6/c_m]$ and $\chi - Z \le c_p - Z < 0$. Dropping $7\theta(\chi - Z)\tilde e^2 \le 0$ and bounding $\theta(\chi - Z) A u^2 \le \theta(c_p - Z) A u^2$ (valid since $A u^2 \ge 0$ and $\chi \le c_p$) gives
  $$c_0 + c_1 Z + c_2 Z^2 - F_\theta(Z, u, \tilde e) \ge r_{2\mathrm b}(\theta, Z) u^2 - r_1(\theta, Z) u + r_0(Z).$$
  Again affine in $\theta$, condition (4) at $\theta \in \{t_{\mathrm{lo}}, T\}$ implies nonnegativity for all $u \in \mathbb R$ and all $\theta \in [t_{\mathrm{lo}}, T]$.

Integrating gives $\int F_\theta\,\mathrm d\nu \le \int (c_0 + c_1 Z + c_2 Z^2)\,\mathrm d\nu = c_0 + c_2$. Since $2\chi - \chi B_*\theta \ge 2 c_m - c_p B_* T$, this contradicts condition (1).

Finally, put $d_y := \partial_y P_{K, C_1}(u_{\mathrm{hi}}, Y_0) \in (0, 1]$ and $s := y - \varphi(x)$ (noting $c_{xy} < 0$ and $c_{yy} < 0$ hold for every active row, checked in `verify.py`). Since $\varphi(x) \le \varphi(u_{\mathrm{hi}}) \le Y_0$, every $t$ between $y$ and $\varphi(x)$ lies in $[0, Y_0]$, so $m := \frac{1}{s}(P_{K, C_1}(x, y) - P_{K, C_1}(x, \varphi(x))) \in [d_y, 1]$ (for $s \ne 0$). Using $s + \varphi'(x) j \ge 3(1 - \varphi'(x)) v_J \ge 0$ from (3), $j \ge 0$, $\varphi'(x) \ge 0$, and $d_y \le 1$:
- if $s \ge 0$, then $ms + \varphi'(x) j \ge d_y s + d_y \varphi'(x) j = d_y(s + \varphi'(x) j)$;
- if $s < 0$, then $ms + \varphi'(x) j \ge s + \varphi'(x) j \ge d_y(s + \varphi'(x) j)$.
Combining with $4/9 - 2\eta_K x \ge \varphi'(x)$ yields
$$P_{K, C_1}(x, y) + \left(\frac{4}{9} - 2\eta_K x\right)j \ge P_{K, C_1}(x, \varphi(x)) + 3 d_y(1 - \varphi'(x)) v_J \ge P_{K, C_1}(x, \varphi(x)) + \frac{2}{3}p v_J,$$
and hence $G \ge P_{K, C_1}(x, \varphi(x))$ by (1). $\square$

---

### 5. Exact Rational Certificate Summary

`certificate.json` (124 KB) partitions $[0, 94/1000]$ into $60$ intervals and $[172/143, 3/2]$ at every interior multiple of $1/240$ ($67$ active $\chi^2$-cells where the midpoint tangent upper bound on $g_0$ is nonnegative; the remaining cells are excluded by concavity of $g_0$). `verify.py` (pure Python 3 standard library, runtime ~16.0 s, exit 0) verifies in exact `Fraction` arithmetic:
1. All algebraic identities (including the repaired Lemma 1 constants $\frac{17}{18}$, $\frac{17}{2}$, $\frac{595}{3072}$, $\frac{773}{3888}$, $\frac{18281}{138240}$), `verify_H_bernstein()` on all four rectangles (mins: $0$, $16704642897967735731/2308424662515712 \approx 1.67\times 10^{19}/2.31\times 10^{15}$, $1.29\times 10^{29}/9.96\times 10^{24}$, $1.90\times 10^{27}/1.91\times 10^{23}$), exact quartic tensor polarization, $\dim = 58 - 55 = 3$, and exact $(a_0, a_1, a_2, b_0, b_1)$ system (det $= -33554432/15650083589765625$).
2. Spectral bounds: $H_\tau^{\mathrm w}(X) + \delta \approx +0.003044 > 0$ at $X = 6/25$ and $\min_{x\le X, y\ge Y} + \delta \approx +0.000658 > 0$ at $Y = 1/25$.
3. All six coarse 16-subinterval Bernstein checks ($K = 7/3$ on $[0, 14/100]$ and $K = 201/100$ on $[14/100, 24/100]$), plus $4/9 - 2\eta_K X \ge \varphi'(X)$.
4. For every active fine interval: $\varphi(u_{\mathrm{hi}}) \le Y_0$; $j \ge d_j = 33/10000$ on $[u_{\mathrm{lo}}, u_{\mathrm{hi}}] \times [0, Y_0]$ eliminated via $P_{7/3, C_0}(x, \varphi(x)) + (4/9 - 2\eta_{7/3}x - \varphi'(x))d_j + \delta \ge 0$ (8-subinterval Bernstein, after verifying $0 < \partial_y P_{7/3, C_0} \le 1$ on $[0, u_{\mathrm{hi}}] \times [0, \max(Y_0, \varphi(u_{\mathrm{hi}}))]$ and $4/9 - 2\eta_{7/3}u_{\mathrm{hi}} - \varphi'(u_{\mathrm{hi}}) \ge 0$); Lemma 7.3 and derivative hypotheses; $P_{B_*+k, C_1}(x, \varphi(x)) + \delta \ge 0$ (16-subinterval Bernstein, global min $\approx +2.001\times 10^{-6}$); and for the 55 rows with $k > 0$, all $55 \times 67 \times 6 = 22{,}110$ exact 1D cubic Bernstein discriminant checks across Cases 1, 2a, and 2b on all $67$ $\chi^2$-cells (adaptive subdivision up to 64 subintervals per initial piece, min gap $\approx +2.011\times 10^{-4}$ at row 28, cell 22). For the 5 rows with $k = 0$ covering $[0, 0.022]$, $S_* + A v_J + U_3 \ge 0$ holds directly without covariance estimation, and (1) at $K = B_*$ (with the checked tangent parameters, slope bounds for all $j \ge 0$, and $T$ upper bound on $\theta$) gives $G \ge P_{B_*, C_1}(x, \varphi(x))$ directly.
5. Outward-rounded decimal evaluation via 40-term Machin series $\pi/4 = 4\arctan(1/5) - \arctan(1/239)$ and `Decimal` `ROUND_FLOOR`/`ROUND_CEILING`:
   - Ours: $\frac{9{,}563{,}625}{62{,}681{,}888}\,\pi^2 \in [1.505844804648,\, 1.505844804649]$ (`ROUND_FLOOR` / `ROUND_CEILING`).
   - Prior: $\frac{9{,}624{,}375}{63{,}093{,}368}\,\pi^2 < 1.505527076281$ (`ROUND_CEILING`).
   - Certified difference: $> +0.0003177283$ (`ROUND_FLOOR`).
   - Finite rank-$\le 20$ matrices: $N = 124{,}999{,}999 \implies Q_4/Q_1 > 1.5058327579$; $N = 999{,}999{,}999 \implies Q_4/Q_1 > 1.5058417929$.
6. Negative tamper checks (confirming both shrinking $\delta$ and lowering $c_0$ on a maximum-$k$ row, cell 19, i.e., `(19, 19)`, raise `AssertionError`; the minimum covariance gap is at `(28, 22)`) and a deterministic adversarial interior-point sanity test (`random.Random(10058)`, 8 random points per active `(interval, chi_cell)` verifying $c_0 + c_1 Z + c_2 Z^2 + 10^{-12} \ge F_\theta(Z, u, \tilde e)$).

---

## Scope and Limitations

This result does not determine the exact value of $K_{\mathrm G}(4)$, which remains open in the interval $(1.505844804648,\, 1.5189856861370]$. The cubic kernel itself has a strictly higher numerical $O_h$-profile ratio near $1.50783$ around $c \approx 1.365$, and Corollary 1 guarantees existence of finite rank-$\le 20$ matrices without explicitly listing matrix entries.
