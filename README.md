# PC-5850: Pointwise Decay of General Non-Axisymmetric Linear Scalar Waves on Extremal Kerr Exteriors

Complete mathematical proof, exact rational symbolic verification script, and Lean 4.35.0 companion formalization for **PC-5850** (*Pointwise decay of general non-axisymmetric linear scalar waves on extremal Kerr exteriors*, settling the extremal Kerr exterior pointwise decay problem from Dafermos–Rodnianski Open Problem 4).

## Main Result

**Every smooth compactly supported solution decays pointwise to zero in the open exterior.** Let $g$ be the exterior vacuum extremal Kerr metric with mass $M > 0$ and $|a| = M$, and let $u$ be the future causal evolution of $\Box_g u = 0$ from arbitrary smooth compactly supported scalar initial data on a spacelike hypersurface crossing the future event horizon (with no azimuthal cutoff and no assumed spacetime integrability). Then at every fixed exterior spatial point $(r, \theta, \varphi)$ with $r > M$ (`PROOF.md` §§1–7):
$$\lim_{t \to +\infty} u(t, r, \theta, \varphi) = 0.$$

## Proof Architecture (`PROOF.md` §§1–7)

1. **Ingoing-regular collar reduction without symmetry restrictions (§2)**: Using regular time $\tau = t + p(r)$ ($d\tau$ uniformly timelike across $r = M$) and regular azimuth $\psi = \varphi - M/(r - M)$, a thin pre-slice collar commutator converts arbitrary smooth compactly supported horizon-crossing Cauchy data into a smooth compactly supported source $\Sigma\Box u = F$ up to $r = M$.
2. **Complex-contour mode stability and all-indicial-root threshold bounds (§§3–4)**: In logarithmic radius $x = \log((r - M)/M)$ after conjugation by $(r - M)^{1/2}$, outward contour translation (`Kerr.rotated_potential`, `strict_rotated_sign`) excludes outgoing modes in $\operatorname{Im}\omega \ge 0 \setminus \{0, m\Omega_+\}$, while midpoint matching in rescaled coordinates establishes locally uniform Green-kernel bounds across both $\omega = 0$ and the synchronous superradiant threshold $\omega = m\Omega_+$ across positive, repeated zero ($\nu = 0$), and imaginary ($\nu = i\eta$) near-horizon indicial roots.
3. **Uniform real-axis superradiant barrier estimate across unbounded $(m, \ell)$ (§5)**: In the superradiant interval $0 < 2M\omega / m < 1$, $q(x) = \omega e^x + 2\omega + (2\omega - m)e^{-x}$ increases strictly from $-\infty$ to $+\infty$, producing at most two turning points separating two open radiation ends (with no trapped allowed cavity). Real determinant-one barrier propagation (`Kerr.barrier_transfer`, `strong_barrier`) forces $1 + |W| \ge c e^{c N}/N$ even when both outgoing currents carry the same sign, while nonnegative three-factor matrix decomposition bounds the Green numerator by $\mathrm{poly}(N)\cdot |W|$, yielding the pointwise real-axis conjugated Green-kernel bound `(11)` polynomial in $N = (1 + |\omega| + \sqrt{|H|})$ and logarithmic at the two endpoints $\omega = 0, m/2$, uniformly over all $(m, \ell)$ and all real $x, y \in \mathbb R$.
4. **Causal identification, uniform-in-time collar convergence, and Riemann–Lebesgue decay (§§6–7)**: Bent-contour coercivity and a vanishing corner multiplier identify the real-axis Fourier integral with the causal retarded field at fixed $(m, R)$. The $(r' - M)^{1/2} = e^{y/2}$ conjugation weight makes the horizon-collar truncation error satisfy $\sup_{t \in \mathbb R,\ p \in K} |u(t, p) - u_R(t, p)| \le 2 C_K e^{-R/2}$ uniformly for all real times $t$ on any compact exterior set $K \subset \{r > M\}$, while regular-time and spherical integration by parts make the full $(m, \ell, \omega)$ series converge absolutely in $L^1_\omega(\mathbb R; C^0(K))$, yielding $\lim_{t \to +\infty} u(t, p) = 0$ by Riemann–Lebesgue.

## Repository Contents & Verification Scope

- [`PROOF.md`](PROOF.md): Complete self-contained mathematical proof (§§1–7).
- [`PC5850.lean`](PC5850.lean): Auxiliary Lean 4.35.0 / Mathlib formalization of 9 supporting complex-flux, superradiant barrier-transfer, and contour-rotated potential-positivity theorems (`flux_transfer`, `flux_identity`, `opposite_flux`, `reflected_bound`, `derivative_bound`, `barrier_transfer`, `strong_barrier`, `rotated_potential`, `strict_rotated_sign`), verified with `-DwarningAsError=true` and standard axioms `[propext, Classical.choice, Quot.sound]` only. (The Lean file formalizes these algebraic/Wronskian deductions; it does not provide a `Solution.lean` comparator matching a registered `Challenge.lean` signature.)
- [`verify_pc5850.py`](verify_pc5850.py): Pure Python standard-library exact rational polynomial verifier checking all 12 groups of Kerr inverse-metric, regular-time timelikeness, radial conjugation, Liouville-Green transformation, barrier flux, and bent-contour coercivity identities.
- [`check_lean.sh`](check_lean.sh), [`lakefile.toml`](lakefile.toml), [`lean-toolchain`](lean-toolchain), [`lake-manifest.json`](lake-manifest.json): Portable Lean 4.35.0 build configuration.
- [`outputs/verification_output.txt`](outputs/verification_output.txt): Recorded verification output.
- [`AI_TRAJECTORY.md`](AI_TRAJECTORY.md) & [`trace/session_trace.jsonl`](trace/session_trace.jsonl): Chronological session overview and redacted UTC event trajectory.
- [`SHA256SUMS.txt`](SHA256SUMS.txt): SHA-256 integrity manifest.

## Offline Reproduction

```sh
sh check_lean.sh
python3 -I -B verify_pc5850.py
shasum -a 256 -c SHA256SUMS.txt
```
