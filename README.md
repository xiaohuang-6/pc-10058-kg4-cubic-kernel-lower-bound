# PC-10058: Improved Certified Lower Bound on $K_{\mathrm G}(4)$

This self-contained package proves and verifies in exact rational arithmetic (`fractions.Fraction` and outward-rounded `decimal.Decimal`, Python 3 standard library only):

$$K_{\mathrm G}(4) \ge \frac{9{,}563{,}625}{62{,}681{,}888}\,\pi^2 > 1.505844804648.$$

This strictly improves the prior lower bound $K_{\mathrm G}(4) \ge \frac{9{,}624{,}375}{63{,}093{,}368}\,\pi^2 < 1.505527076281$ of Marseille Team Maths (`hexagon:2612.01243v2`, 11 Dec 2026) by strictly more than $+0.0003177283$, using the Bene–Vértesi cubic kernel $k_c(t) = t - c t^3$ on $S^3$ at $c = 35000/26001$ ($\tau = 37/1000$, $\delta = 317/250000$).

## Files

- `proof.md`: Complete proof including the three new ingredients (repaired great-circle dual spectral inequality $\frac{17}{18}\|P_1\varphi\|_2^2 + \|P_3\varphi\|_2^2 \le 17/(2\pi^2)$ on $S^3$, unconditional half-meridian bound $K_0 = 201/100$, and pointwise quadratic $Z$-majorant with $j$-pinning of $\theta$ certified by $22{,}110$ exact cubic Bernstein discriminant checks across Cases 1, 2a, and 2b) plus Corollary 1 (finite rank-$\le 20$ matrices).
- `certificate.json` (124 KB): Exact rational parameters covering $60$ intervals of $[0, 94/1000]$ and $67$ active $\chi^2$-cells of $[172/143, 3/2]$, with spectral cutoff $X = 6/25$, $Y = 1/25$.
- `verify.py`: Standalone pure-stdlib exact verifier (runs in ~16 s, includes adaptive Bernstein subdivision, adversarial interior-point test, and two negative tamper checks).
- `check_output.txt`: Verbatim stdout of `python3 -B verify.py`.
- `log.md`: Research, duplicate check, and verification log.
- `candidate.json`: Structured summary metadata.

## Verification

```bash
python3 -B verify.py
```

Exit status `0`, ending with a JSON summary line with `"status": "PASS"`.

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
