# GNC Sizing Tool — Engineering Audit & Corrected Equation Set
### v0.2 · Phase 0 deliverable · 2026-12-25

| | |
|---|---|
| **Scope** | Audit of `gnc-calculator.jsx` v1.0; authoritative corrected equation set; conformance test-vector specification |
| **Status** | Equation set **frozen** for implementation. Nine findings, three critical. |
| **Artefacts** | `GNC-Audit-v0.2.md` (this file) · `gnc_ref.py` (reference implementation, 15 self-tests) · `test-vectors.json` (6 system cases + 7 mixing cases) |
| **Rule** | `gnc_ref.py` is the single source of truth. The web app reproduces it; the paper cites it; CI enforces agreement. |
| **Gate** | Phase 0 is passed when every value in `test-vectors.json` is reproduced by the app within \(10^{-9}\) relative, and every finding below is closed or explicitly accepted. |

---

## 1. Verdict

The v1 calculator has a sound architecture — eight stages, transparent derivations, automatic warnings — wrapped around an equation set that contains three defects which change the *sign* or the *order of magnitude* of its principal outputs. It is not a matter of polish. As it stands, a designer using the tool would size an autopilot roughly eight times too slow and compute aerodynamic loads roughly twenty times too high.

That is also the good news: this is precisely the "audited, traceable, unit-consistent" claim the paper needs, and you now own the evidence for it.

| ID | Finding | Severity | Effect on results |
|---|---|---|---|
| **F-01** | ISA density exponent mixes molar mass with the *specific* gas constant | **Critical** | \(\rho\) is **84 % high** at 5 km and *increases* with altitude |
| **F-02** | Static margin sign inverted | **Critical** | Stable airframes flagged unstable; wrong autopilot topology selected |
| **F-03** | OGL "guidance law" contains no line-of-sight term | **Critical** | Command is independent of geometry — not a guidance law at all |
| **F-04** | Cruciform (+) mixing couples pitch and yaw across all four fins | Major | Wrong actuator commands; pitch command deflects yaw fins |
| **F-05** | \(C_N\) used as a coefficient where a slope \(C_{N\alpha}\) is required | Major | Normal force **11.5×** high |
| **F-06** | Short-period frequency carries a spurious mass term | Major | Bandwidth under-estimated **8.1×** |
| **F-07** | CEP is a fitted heuristic with no derivation | Major | Accuracy claim is indefensible in review |
| **F-08** | EKF declares 16 states, initialises a 9-entry covariance | Minor | Dimension mismatch; quaternion covariance undefined |
| **F-09** | Dead-code conditional in \(F_N\); hard-coded 6 dB / 45° margins | Minor | Silent wrong value; margins are assertions, not results |

---

## 2. Conventions (binding)

**Axes.** Body frame, aeroballistic: \(x\) forward, \(y\) right, \(z\) down. Pitch is rotation about \(y\); positive \(\alpha\) is nose-up.

**Angles.** Degrees at the API boundary, radians inside every equation. A single conversion at the boundary — never mid-derivation.

**Static margin.** \(\mathrm{SM}>0\) means **stable**, i.e. the aerodynamic centre is *aft* of the centre of gravity. This is the opposite of v1 and is the single most consequential convention in the tool.

**Deflections.** Positive \(\delta_{roll}\) produces a positive roll moment on *every* fin. Positive \(\delta_{pitch}\) produces a positive pitching moment.

**Coefficients.** All aerodynamic coefficients are derivatives with respect to radians unless the symbol says otherwise: \(C_{N\alpha}\), \(C_{m\alpha}\), \(C_{m\delta}\) carry units of \(\mathrm{rad^{-1}}\). A coefficient *value at a condition* is written \(C_N\), \(C_m\) and always carries the condition with it.

**Signals.** Phase lag negative, in degrees. Gains positive.

---

## 3. Corrected equation set

### 3.1 ISA atmosphere — closes F-01

\[
T(h)=T_0-Lh,\qquad
\frac{p}{p_0}=\left(\frac{T}{T_0}\right)^{\!g_0/(R L)},\qquad
\frac{\rho}{\rho_0}=\left(\frac{T}{T_0}\right)^{\!g_0/(RL)-1}
\]

with \(T_0=288.15\ \mathrm{K}\), \(L=0.0065\ \mathrm{K/m}\), \(p_0=101325\ \mathrm{Pa}\), \(\rho_0=1.225\ \mathrm{kg/m^3}\), \(g_0=9.80665\ \mathrm{m/s^2}\), and — the whole point of the finding — \(R=287.05287\ \mathrm{J\,kg^{-1}K^{-1}}\), the **specific** gas constant of air.

*Derivation.* Hydrostatic equilibrium \(\mathrm{d}p=-\rho g\,\mathrm{d}h\) with the ideal gas law \(p=\rho R T\) gives \(\mathrm{d}p/p=-(g/RL)\,\mathrm{d}T/T\); integrating from sea level with a linear lapse rate yields the two power laws above. The exponent evaluates to \(g_0/(RL)=5.2559\), hence \(4.2559\) for density.

*What v1 did.* It computed the exponent as \(g_0M_{air}/(RL)-1\) with \(M_{air}=0.0289644\ \mathrm{kg/mol}\) **and** \(R=287.05\). Mixing the molar mass with the specific gas constant cancels units incorrectly and returns an exponent of \(-0.8478\). The result is a density of \(1.356\ \mathrm{kg/m^3}\) at 5 km — 84 % above the true \(0.736\), and *increasing* with altitude, which is physically impossible.

*Stratosphere*, \(h>11\ \mathrm{km}\), is isothermal at \(216.65\ \mathrm{K}\):
\[
\rho=\rho_{11}\exp\!\left[-\frac{g_0(h-11\,000)}{R\,T}\right]
\]

*Guard.* The implementation asserts \(5.20<\text{exponent}<5.31\) at import. If anyone "corrects" \(R\) to \(8.314\), the module refuses to load.

*Check.* \(\rho(5\,\mathrm{km})=0.7361\), \(\rho(11\,\mathrm{km})=0.3639\), \(\rho(15\,\mathrm{km})=0.1937\ \mathrm{kg/m^3}\) vs published tables 0.7364 / 0.3639 / 0.1948.

### 3.2 Mass properties — closes F-02

\[
\mathrm{SM}=\frac{x_{AC}-x_{CG}}{L_{ref}}\quad[\text{calibers}],\qquad
m_{mid}=m_0\left(1-\tfrac12 f_b\right),\qquad
M_T=T\,r_T
\]

*Why the sign flips.* Static stability requires the aerodynamic centre behind the CG, so the moment arm is \(x_{AC}-x_{CG}\) measured from the nose. v1 used \((x_{CG}-x_{AC})/L_{ref}\), which returns \(-1.0\) cal for a textbook-stable \(1.20/1.35\) layout and fires the "UNSTABLE — 3-loop required" warning on the baseline vehicle. Because the autopilot topology selector keys off that sign, **v1 also chose the wrong control architecture** for every stable design.

*Caveat retained.* \(m_{mid}\) is a mid-burn estimate, not a time history. It must be labelled as such in the UI, and the paper must state that mass is treated quasi-statically.

### 3.3 Aerodynamics — closes F-05, F-09

\[
C_N=C_{N\alpha}\alpha,\qquad C_m=C_{m0}+C_{m\alpha}\alpha
\]
\[
F_A=qSC_A,\qquad F_N=qSC_N,\qquad M=qSL\,C_m,\qquad n_{max}=\frac{qSC_{N\!,\max}}{m g_0}
\]

*The semantic error.* v1's input labelled "Normal Force Coeff \(C_N\)" defaulted to 12.5 and was then used directly as a coefficient at 5° incidence. 12.5 is a plausible *slope* in \(\mathrm{rad^{-1}}\); as a coefficient at 5° it is roughly eleven times too large. Force is then \(qS\,C_{N\alpha}\alpha\), not \(qS\cdot 12.5\).

Stacked with F-01, the baseline \(F_N\) error is \(1.84\times11.5\approx21\times\):
\[
F_N^{\text{v1}}=37\,502\ \mathrm{N}\quad\text{vs}\quad F_N=1\,777\ \mathrm{N}
\]

*Note on \(n_{max}\).* This one does **not** inherit the coefficient error, because \(C_{N\!,\max}\) is used as a coefficient in both versions; it inherits only the density error, giving \(38.2\,g\) against the correct \(20.8\,g\). Worth stating explicitly in the paper — it shows the audit distinguished which errors propagate where.

*Removed.* The v1 expression `q*S*CN*sin(alpha)*(alpha>0?1:CN)` is dead code with a conditional that changes the coefficient when \(\alpha\le0\). Deleted, not repaired.

### 3.4 Guidance — closes F-03

\[
t_{go}=\frac{R}{V_c},\qquad
a_{PN}=N V_c\dot\lambda,\qquad
a_{APN}=N V_c\dot\lambda+\frac{N}{2}a_T
\]
\[
\mathrm{ZEM}=R\dot\lambda\,t_{go}+\tfrac12 a_T t_{go}^2,\qquad
a_{OGL}=\frac{N\,\mathrm{ZEM}}{t_{go}^2}
\]

*Derivation of ZEM.* Linearising relative motion about the line of sight, the zero-effort miss is the component of relative position that will remain at \(t_{go}\) if both vehicles coast: \(\mathrm{ZEM}=\mathbf{r}_\perp+\mathbf{v}_\perp t_{go}+\tfrac12 a_T t_{go}^2\). The position error perpendicular to the LOS vanishes by definition of the LOS, and \(\mathbf{v}_\perp=R\dot\lambda\), giving the stated form. Dividing by \(t_{go}^2/2\)… — more precisely, minimising the quadratic miss with the remaining time produces \(a_c=N\,\mathrm{ZEM}/t_{go}^2\).

*The identity that v1 broke.* Substituting \(t_{go}=R/V_c\),
\[
a_{OGL}=\frac{N}{t_{go}^2}\left(R\dot\lambda t_{go}+\tfrac12a_Tt_{go}^2\right)
=N V_c\dot\lambda+\frac{N}{2}a_T \;=\; a_{APN}
\]
So OGL and APN coincide for a constant-acceleration target; they diverge only when the target model is refined (first-order lag, gravity bias, time-varying \(V_c\)). The implementation asserts this identity to \(10^{-12}\) and the test vectors enforce it.

*What v1 did.* \(\mathrm{ZEM}=R+\tfrac12 V_c t_{go}=1.5R\) — a length with no line-of-sight content. Hence \(a_{OGL}=1.5NR/t_{go}^2\), which for the baseline case yields \(432\ \mathrm{m/s^2}\) against \(62.8\) for PN, and does not change at all if the target stops manoeuvring. That is not a guidance law; it is a range-based gain.

*Consequence for the paper.* Selecting "OGL" in v1 gave a command seven times the PN value with no physical justification, and would have saturated the autopilot in every case.

### 3.5 Autopilot — closes F-06

\[
\omega_n=\sqrt{\frac{qSL\,|C_{m\alpha}|}{I_{yy}}},\qquad
\omega_{BW}\ge1.5\,\omega_n
\]
\[
K_q=\frac{2\zeta\omega_n I_{yy}}{qSL\,|C_{m\delta}|}\ \ [\mathrm{s}],\qquad
K_a=\frac{m}{qSC_{N\alpha}}\ \ [\mathrm{rad\,(m\,s^{-2})^{-1}}]
\]

*Derivation of \(K_q\).* The control-fixed pitch equation is \(I_{yy}\dot q=qSL(C_{m\alpha}\alpha+C_{m\delta}\delta+C_{m_q}\hat q)\). Closing a rate loop \(\delta=K_q(q_{cmd}-q)\) and neglecting the aerodynamic damping term gives a first-order rate response with time constant \(\tau=I_{yy}/(qSL|C_{m\delta}|K_q)\). Demanding \(\tau^{-1}=2\zeta\omega_n\) yields the gain. Speed of response is set by \(K_q\); damping by the loop bandwidth.

*Derivation of \(K_a\).* Achieved normal acceleration \(a=qSC_{N\alpha}\alpha/m\), so the incidence needed to realise a commanded acceleration is \(\alpha=(m/qSC_{N\alpha})a\). The gain is the factor in brackets, with units of radians per \(\mathrm{m/s^2}\) — the v1 label \(\mathrm{m/s^2/m/s^2}\) (i.e. dimensionless) is wrong.

*What v1 did.* It divided by \(m\,I_{yy}\), which has units \(\mathrm{kg^{-1}s^{-2}}\) rather than \(\mathrm{s^{-2}}\). Numerically it returned \(\omega_n=0.95\ \mathrm{rad/s}\) where the correct value is \(7.70\ \mathrm{rad/s}\) — an **8.1× under-estimate**, and therefore a loop bandwidth 8.1× too low. In flight that airframe diverges: the pitch loop cannot track the guidance command before the vehicle leaves the linear regime. This is the most dangerous single number the tool produced.

*Gain scheduling.* Both gains are evaluated at one \((M,q)\) point. Real designs need \(K_q(M,q)\) and \(K_a(M,q)\) scheduled across the envelope; the tool must either schedule them or print a hard validity caveat on every export. The implementation returns `gain_scheduling_required: true` unconditionally, so no downstream consumer can silently ignore it.

### 3.6 Control mixing — closes F-04

For a cruciform **+** layout, each fin produces force in its own plane only; pitch is generated by the vertical pair, yaw by the horizontal pair, roll by all four in the same rotational sense:

\[
\delta_1=\delta_p+\delta_r,\quad
\delta_2=\delta_y+\delta_r,\quad
\delta_3=-\delta_p+\delta_r,\quad
\delta_4=-\delta_y+\delta_r
\]

For an **X** layout the axes are rotated 45°, so each fin contributes \(1/\sqrt2\) to both pitch and yaw:

\[
\delta_{1,2,3,4}=\frac{1}{\sqrt2}\left(\pm\delta_p\pm\delta_y\right)+\delta_r
\]

*What v1 did.* `δ₁ = δ_pitch + δ_yaw + δ_roll` — every fin carried both pitch and yaw. On a + layout that is physically meaningless: a pure pitch command deflected all four fins, including the two that generate yaw. Test `mix_plus_pure_pitch` enforces the correct invariant: a pure pitch command must produce \(\delta_2=\delta_4=0\) exactly.

Clipping is applied **after** mixing, per fin, to \(\pm\delta_{max}\).

### 3.7 Navigation filter — closes F-08

Nominal state is 16-dimensional, \(x=[\mathbf r,\mathbf v,\mathbf q,\mathbf b_g,\mathbf b_a]\); the covariance propagates on the **15-dimensional error state** because the attitude error is a 3-vector, not a 4-vector:

\[
P_0=\mathrm{diag}\left(\sigma_r^2\mathbf 1_3,\ \sigma_v^2\mathbf 1_3,\ \sigma_\theta^2\mathbf 1_3,\ \sigma_{b_g}^2\mathbf 1_3,\ \sigma_{b_a}^2\mathbf 1_3\right)
\]
\[
\sigma_{\theta,step}=\frac{\mathrm{ARW}}{\sqrt{3600 f_{ap}}},\qquad
\sigma_{v,step}=\frac{\mathrm{VRW}}{\sqrt{3600 f_{ap}}}
\]
\[
\dot P=FP+PF^\top+Q,\qquad
K=PH^\top\left(HPH^\top+R\right)^{-1}
\]

*What v1 did.* Declared 16 states, built a 9-entry diagonal (position, velocity, attitude) and called it \(P_0\). The implementation asserts `len(P0) == 15`.

### 3.8 Performance and miss budget — closes F-07, F-09

For a circular two-dimensional Gaussian miss distribution, CEP follows from the Rayleigh CDF:

\[
P(r<R)=1-\exp\!\left(-\frac{R^2}{2\sigma^2}\right)=\tfrac12
\;\Longrightarrow\;
\mathrm{CEP}=\sigma\sqrt{2\ln2}=1.1774\,\sigma
\]

The miss standard deviation is the RSS of a navigation term and a guidance-loop term:

\[
\sigma_{miss}=\sqrt{\sigma_{nav}^2+\left(\kappa N V_c\,\sigma_{\dot\lambda}\,t_{go}^2\right)^2}
\]

*The honest part.* \(\kappa\) has no defensible closed-form value for a real loop, because the true miss is dominated by the second-order autopilot lag, saturation, and \(t_{go}\) estimation error — none of which are in the linear model. \(\kappa\) is therefore a **named, defaulted, explicitly unvalidated input**, printed with the text *"UNVALIDATED — placeholder default, not a literature value; calibrate by Monte Carlo (Phase 1)"*. Its default is the placeholder \(1/3\), which is **not** the classical coefficient and carries no literature standing: the classical value is \(K_{FN}\approx0.56\) in the \(\sqrt{T\Phi}\) normalisation, a different quantity, and the earlier attribution of \(1/3\) to the literature has been withdrawn (paper §6.1). This is the correct posture: the tool states what it does not know.

*What v1 did.* \(\mathrm{CEP}=\max(0.5,\ 0.5\sigma_{pos}+0.01R/N)\). No derivation, no units argument, and — being additive — it lets a \(2.5\ \mathrm{m}\) position term plus a \(12.5\ \mathrm{m}\) "range term" produce \(15.0\ \mathrm{m}\), when range has no business entering a dispersion budget linearly.

*Also removed.* The hard-coded `Gain Margin: 6 dB ✓ / Phase Margin: 45° ✓` lines. Those are *requirements*, not results; printing them as results with a tick is the kind of thing a reviewer reads as sloppiness. They are replaced by a requirement that the app compute margins from an actual loop transfer function, or say it has not.

---

## 4. Worked example — `nominal_default`

| Quantity | v1 | v0.2 (audited) | Ratio |
|---|---|---|---|
| \(\rho\) at 5 km | 1.356 kg/m³ | 0.7361 kg/m³ | 1.84× |
| \(q\) | 169 500 Pa | 92 014 Pa | 1.84× |
| \(M\) | 1.559 | 1.560 | ≈ 1 |
| SM | −1.00 cal (**"unstable"**) | +1.00 cal (stable) | sign |
| \(F_N\) | 37 502 N | 1 777 N | 21.1× |
| \(n_{max}\) | 38.2 g | 20.8 g | 1.84× |
| \(a_{PN}\) | 62.8 m/s² | 62.8 m/s² | — |
| \(a_{APN}\) | 122.8 m/s² | 122.8 m/s² | — |
| \(a_{OGL}\) | 432 m/s² | 122.8 m/s² | 3.5× |
| \(\omega_n\) | 0.95 rad/s | 7.70 rad/s | 8.1× |
| \(K_q\) | 0.032 s | 0.483 s | 14.9× |
| Selected loop | 3-loop | 2-loop | topology |
| CEP | 15.0 m (heuristic) | 57.4 m (budget, \(\kappa\) unvalidated) | not comparable |

The PN column is unchanged because PN takes no atmosphere input — a useful reminder that in v1 the guidance law was the only stage that was right by construction, and it was also the only stage a reviewer would have checked first.

---

## 5. Validity envelope

This is the table the paper will reproduce verbatim, and the one the app must show on every export.

| Assumption | Holds when | Breaks when | Consequence |
|---|---|---|---|
| ISA still air | All conditions | Wind, gusts, jet streams | \(q\) and \(V_c\) biased; guidance bias |
| Linear aero, attached flow | \(\alpha\lesssim10°\), \(M\notin[0.8,1.2]\) | Transonic, high \(\alpha\), separated flow | Coefficients wrong by factors, not percent |
| Constant coefficients with \(M\) | Narrow Mach band | Any real flight | Must ingest an aero deck (Phase 1) |
| Quasi-static mass | Slow burn relative to \(t_{go}\) | Large burn fraction, short \(t_{go}\) | \(I_{yy}\), CG migration ignored |
| Constant closing velocity | Near-constant \(V_c\) | Strong deceleration, large \(t_{go}\) | \(t_{go}\) error dominates miss |
| Guidance ignores autopilot dynamics | \(\omega_{BW}\gg\dot\lambda\)-bandwidth | Low bandwidth, saturation | **The dominant miss driver, unmodelled** |
| No gravity bias in PN | Short \(t_{go}\) | Long \(t_{go}\), vertical engagement | Systematic miss; needs gravity-compensated PN |
| EKF linearised, Gaussian | Small errors, no faults | Divergence, sensor fault | Filter integrity not assessed |
| Single-plane engagement | Planar analysis | Cross-plane coupling, roll | 2-D results optimistic |

The row in bold is the paper's opening. Every conceptual-sizing tool in this class computes command and gains *separately* and never closes the loop; the gap between the open-loop command and the achieved miss is where a real contribution lives.

---

## 6. Test-vector specification

**File:** `test-vectors.json` · **Schema:** `gnc-test-vectors/1.0` · **Tolerance:** \(10^{-9}\) relative by default (identical equations, IEEE-754 doubles on both sides).

Structure:

```
schema, reference_implementation, note
constants        — every physical constant the app must import, not retype
tolerances       — default_rel, rationale
sign_conventions — machine-readable copy of §2
equations        — id → formula string, for the app's "show derivation" panel
cases[]          — {id, inputs{vehicle,aero,guidance,nav,perf}, expected{8 stages}}
mixing_cases[]   — {id, inputs, expected{d1..d4, clipped}}
```

**Case inventory**

| id | Purpose |
|---|---|
| `nominal_default` | Baseline; all stages exercised |
| `stratosphere_15km` | Triggers the isothermal branch at \(h>11\) km |
| `supersonic_low_alt` | High \(q\), \(M\approx2.1\); checks monotonic scaling |
| `unstable_negative_SM` | CG aft of AC → SM < 0 → 3-loop path |
| `accel_saturated` | Low \(q\), high command → `saturated: true` |
| `zero_los_rate` | Degenerate guidance → all commands exactly 0 |

**Mixing cases** cover pure pitch, pure yaw, pure roll, combined, X-config, and clipping, each asserting a physical invariant rather than a memorised number.

**Invariants enforced by the suite**

1. \(a_{OGL}=a_{APN}\) to \(10^{-12}\)
2. \(\rho\) strictly decreasing with altitude across all layers
3. `+` pure pitch ⇒ \(\delta_2=\delta_4=0\)
4. `+` pure roll ⇒ \(\delta_1=\delta_2=\delta_3=\delta_4\)
5. \(x_{AC}>x_{CG}\Rightarrow\mathrm{SM}>0\)
6. \(\mathrm{CEP}/\sigma=1.1774\)
7. `len(P0)==15`

**CI wiring** — the app's math module is tested against the same file the reference emits:

```js
// src/math/conformance.test.ts
import { describe, it, expect } from "vitest";
import vectors from "../../test-vectors.json";
import { run } from "./gnc";

const close = (a: number, b: number, rel = 1e-9) =>
  expect(Math.abs(a - b)).toBeLessThanOrEqual(Math.max(Math.abs(b) * rel, 1e-12));

describe("GNC conformance", () => {
  for (const c of vectors.cases) {
    it(c.id, () => {
      const got = run(c.inputs as any);
      for (const [stage, values] of Object.entries(c.expected)) {
        for (const [k, v] of Object.entries(values as any)) {
          if (typeof v === "number") close((got as any)[stage][k], v);
        }
      }
    });
  }
});
```

Regenerate with `python3 gnc_ref.py --emit`. The file is a build artefact: never hand-edit, and fail the build if it drifts from the generator.

---

## 7. Migration checklist for the app

Ordered, each item independently testable:

1. **Import constants** from `test-vectors.json → constants`. Delete the local `ISA` object. *(F-01)*
2. **Replace `isaAtmosphere`** with the two-branch form; add the exponent assertion. *(F-01)*
3. **Flip the static-margin sign** to \((x_{AC}-x_{CG})/L_{ref}\). Re-check that the loop selector now picks 2-loop on the baseline. *(F-02)*
4. **Rename `CN` → `C_Nα`** in the field definitions, labels, and units; compute \(C_N=C_{N\alpha}\alpha\). *(F-05)*
5. **Rebuild `F_N`**, delete the ternary. *(F-09)*
6. **Replace the ZEM block** with \(R\dot\lambda t_{go}+\tfrac12a_Tt_{go}^2\); add a dev-only assertion that OGL equals APN. *(F-03)*
7. **Remove \(m\) from \(\omega_n\)**; fix the \(K_a\) unit label to \(\mathrm{rad/(m\,s^{-2})}\). *(F-06, F-09)*
8. **Rewrite both mixing tables**; apply clipping after mixing. *(F-04)*
9. **Rebuild \(P_0\)** as 15 entries; state full-state vs error-state in the UI text. *(F-08)*
10. **Replace the CEP heuristic** with the RSS budget; surface \(\kappa\) as an input labelled *unvalidated*. *(F-07)*
11. **Delete the hard-coded margin ticks**; render "requires loop analysis" until Phase 1 supplies it. *(F-09)*
12. **Add `conformance.test.ts`** and make it a required check.

Estimated effort: 2–3 working days for items 1–12 in the existing component, less if the math is first extracted into `src/math/gnc.ts` — which item 12 effectively forces, and which the paper needs for reproducibility.

---

## 8. Open items carried into Phase 1

Each of these is a *measurement*, not a bug fix — they are what the paper contributes.

| # | Item | Gate |
|---|---|---|
| O-1 | Calibrate \(\kappa\) (and its dependence on \(\omega_{BW}\)) by Monte Carlo against a 6-DoF model | MC vs closed-form CEP within 20 % |
| O-2 | Close the guidance–autopilot loop: replace the open-loop command with a second-order lag, quantify the miss penalty | Miss budget explains ≥ 80 % of MC variance |
| O-3 | Gain schedule \(K_q(M,q)\), \(K_a(M,q)\) over the envelope; map the stability boundary | Produce the \(M\times h\) stability map figure |
| O-4 | Replace constant coefficients with an aero deck (VSPAERO or DATCOM) for one reference geometry | \(C_{N\alpha}(M)\) curve, not a number |
| O-5 | Add the gravity-bias term to the guidance law and quantify the long-\(t_{go}\) penalty | Bias term explained and bounded |
| O-6 | Quantify \(t_{go}\) estimation error propagation | Sensitivity curve \(\partial\,\mathrm{CEP}/\partial t_{go}\) |

---

## 9. References

1. *U.S. Standard Atmosphere, 1976*, NASA-TM-X-74335 / NOAA-S/T-76-1562. (Also ISO 2533:1975.)
2. Anderson, J. D., *Fundamentals of Aerodynamics*, 6th ed., McGraw-Hill — standard atmosphere, §3.
3. Zarchan, P., *Tactical and Strategic Missile Guidance*, 6th ed., AIAA — PN/APN, ZEM, miss due to noise.
4. Nielsen, J. N., *Missile Aerodynamics*, Nielsen Engineering — coefficient conventions, control mixing.
5. Stevens, B. L., Lewis, F. L., Johnson, E. N., *Aircraft Control and Simulation*, 3rd ed., Wiley — short-period approximation, loop closure.
6. Maybeck, P. S., *Stochastic Models, Estimation, and Control*, Vol. 1, Academic Press — error-state EKF.
7. Zarchan, P., Musoff, H., *Fundamentals of Kalman Filtering*, AIAA — ARW/VRW discretisation.
8. *Missile DATCOM User's Manual*, AFRL-RB-WP-TR — aero deck format for O-4.

---

## 10. Next step — Phase 1

Phase 0 ends when the app reproduces `test-vectors.json` and F-01…F-09 are closed. Phase 1 then answers the one question the paper actually rests on:

> **How wrong is a good closed-form sizing tool, and where does it stop being right?**

Concretely: one reference geometry → aero deck (O-4) → 6-DoF model → 500-shot Monte Carlo → the \(\kappa\) calibration (O-1) and the closed-loop miss budget (O-2) → the \(M\times h\) stability map (O-3). Those four artefacts *are* the results section, and none of them can be produced before this audit is closed — which is why the order matters.
