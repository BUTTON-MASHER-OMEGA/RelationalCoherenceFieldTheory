# Mathematical Results & Analytical Derivations — LCO Phase 3

All closed-form formulas below are numerically cross-checked to machine precision against `ProposedEventEvaluator` in `lco_p3_core/analytical_and_controls.py` (`results/analytical_and_negative_controls.json`).

---

## 1. Exact Threshold-Cell Scope Splitting Formula (`Law M1` — *Exact mathematical result*)

**Domain & Assumptions:** A focal vertex at $+e_0$ with $1$ upstream neighbor at $+e_1$ (post-seed), $p$ aligned $+e_0$ degree-1 leaves, $q$ antipodal $-e_0$ degree-1 pads, $g$ north $+e_1$ degree-1 guides, and zero historical memory ($n = p + q + g + 2$ combined slots). Define $F(S, T; n) = \frac{S + T}{n} - \frac{S^2}{n^2}$.

1. **Natural-Participant Focal `B1` Change (`R1` / `P1`):**
   $$\Delta C_{\mathrm{focal}} = F(p + q,\; p + q;\; n) - F(2q + g + 1,\; 4q + g + 1;\; n).$$
   At $(p=4, q=1, g=1)$ ($n=8$), $\Delta C_{\mathrm{focal}} = 0.859375 - 1.000000 = \mathbf{-0.140625}$ (`-9/64`), while before upstream fires ($2q+g$ instead of $2q+g+1$), $\Delta C_{\mathrm{skip}} = 0.937500 - 0.859375 = \mathbf{+0.078125}$ (`+5/64`).
2. **Complete-Affected Sum (`P2_complete_B1`) on Isolated Cell (Degree-1 Attachments):**
   Each $+e_0$ leaf changes $0 \to 1$ ($+3/4$), each $+e_1$ guide/upstream leaf changes $1 \to 0$ ($-3/4$), and each $-e_0$ pad changes $2 \to 1$ ($-5/4$):
   $$\Delta C_{\mathrm{P2,cell}} = \Delta C_{\mathrm{focal}} + \frac{3}{4}p - \frac{3}{4}(g + 1) - \frac{5}{4}q.$$
   Verified across $(p, q, g)$ grids with max error $4.44\times 10^{-16}$. In the embedded 4-stage `BW3` carrier where upstream $s_0$ ($\Delta C = -0.078125$) and downstream $s_2$ ($\Delta C = +0.140625$) have degree $7$, stage-1 `P2` delta is $+0.171875$ (vs. $+0.781250$ on the 1-stage terminal cell).

---

## 2. Two-Mode Synergistic Barrier Formula on Tilted $P_4$ (`Law M2` — *Exact mathematical result*)

**Domain & Assumptions:** Path $a \text{—} u \text{—} v \text{—} b$ with trivial transports $+I_2$, $m_u = m_v = (1, 0)$, and outer anchors $m_a = (-\cos\delta, \sin\delta)$, $m_b = (-\cos\delta, -\sin\delta)$ for $\delta \in (0, \pi/2)$.
- **Any Single-Constituent Flip** ($u \to -e_0$ alone or $v \to -e_0$ alone):
  $$\Delta L_{\mathrm{single}} = \big[(1 - \cos\delta) + 2\big] - \big[(1 + \cos\delta) + 0\big] = +2(1 - \cos\delta) > 0,$$
  with $\Delta C_{\mathrm{B1}}(u) > 0$ (inadmissible under all `P1–P6`, `R1–R6`).
- **Atomic Joint Two-Mode Flip** ($(u, v) \to (-e_0, -e_0)$):
  $$\Delta L_{\mathrm{joint}} = 2(1 - \cos\delta) - 2(1 + \cos\delta) = -4\cos\delta < 0,$$
  admissible under all 14 tested policies (max numerical check error $4.44\times 10^{-16}$).

---

## 3. Fixed-Neighbor Curvature & Admissible Resolution Window (`Laws M3 & M5` — *Exact asymptotic & local results*)

**Domain & Assumptions:** Focal vertex at $\theta = 0$ with $K$ fixed aligned neighbors ($\phi_i = 0$), $1$ fixed incoming neighbor at $\phi \in (0, \pi)$, zero memory ($n = K + 2$). Let $a(\theta) = 1 - \cos\theta$, $b(\theta) = 1 - \cos(\phi - \theta)$:
$$C_{\mathrm{B1}}(\theta) = \frac{K a + b + K a^2 + b^2}{n} - \left(\frac{K a + b}{n}\right)^2.$$
1. **Exact First & Second Derivatives at $\theta = 0$:**
   $$C'_{\mathrm{B1}}(0) = -\frac{\sin\phi}{n}\left[1 + 2(1 - \cos\phi)\left(1 - \frac{1}{n}\right)\right], \qquad C''_{\mathrm{B1}}(0) = \frac{K + \cos\phi + 2\sin^2\phi - 2\cos\phi(1-\cos\phi)}{n} - \frac{2\sin^2\phi - 2(1-\cos\phi)\cos\phi}{n^2}.$$
   At $\phi = \pi/2$: $C'_{\mathrm{B1}}(0) = -\frac{3}{n} + \frac{2}{n^2} < 0$ and $C''_{\mathrm{B1}}(0) = 1 - \frac{2(K+1)}{n^2} \to 1$.
2. **Stationary Angle Scaling ($K \to \infty$):**
   $$\theta_*^{\mathrm{B1}}(K; \phi) = \frac{\sin\phi\,(3 - 2\cos\phi)}{K} + O(K^{-2}), \qquad \theta_*^{\mathrm{raw}}(K; \phi) = \arctan\!\left(\frac{\sin\phi}{K + \cos\phi}\right) = \frac{\sin\phi}{K} + O(K^{-2}).$$
   At $\phi = \pi/2$, $K\theta_*^{\mathrm{B1}} \to 3$ (`2.9916` at $K=256$), whereas $K\theta_*^{\mathrm{raw}} \to 1$.
3. **Admissible Angular Resolution Window ($\Delta C_{\mathrm{B1}}(\theta) < -\tau$):**
   Admissible single-vertex steps lie in $(\theta_{\min}(\tau), \theta_{\max}(\tau))$ with $\theta_{\min}(\tau) \approx \frac{\tau}{|C'(0)|} \sim \frac{K\tau}{3}$ and $\theta_{\max}(0) \approx \frac{2|C'(0)|}{C''(0)} \sim \frac{6}{K}$ (at $\phi = \pi/2$). Any proposal bank whose smallest nonzero angular step exceeds $\theta_{\max} \approx 6/K$ exhibits **coarse proposal-bank locking** (`NC16`, verified at $K=64$ where $4^\circ$ is accepted and $8^\circ$ is rejected). *Caveat:* These formulas apply to fixed neighbors; freely co-rotating compliant subgraphs have zero internal energy barrier along uniform rotations once resolved by local updates.

---

## 4. Historical-Memory Acceptance Margins (`Law M4` — *Exact mathematical result*)

1. **Initial-Mode Anchors ($h_v = m_v(0), \gamma \in [0, 1]$) on Right-Angle `BW3`:**
   $$\Delta C_{\mathrm{seed}}(\gamma) = \frac{-27 - 4\gamma + 7\gamma^2}{64} \le -\frac{3}{8}, \qquad \Delta C_{\mathrm{stage}}(\gamma) = \frac{-9 - 2\gamma + 7\gamma^2}{64} \le -\frac{1}{16}.$$
   Exact numerical error $0.0$ across $\gamma \in \{0, 0.25, 0.5, 0.75, 1.0\}$.
2. **General Anchor Orientation $\psi$ under Mean-Only `P5` ($n = 8$):**
   $$\Delta \bar{\ell}_{\mathrm{enabled}}(\gamma, \psi) = \frac{1 + \gamma(\cos\psi - \sin\psi)}{8}, \qquad \Delta \bar{\ell}_{\mathrm{skipped}}(\gamma, \psi) = \frac{3 + \gamma(\cos\psi - \sin\psi)}{8}.$$
   At $\psi = 135^\circ$, causal enablement ($\Delta \bar{\ell}_{\mathrm{enabled}} < 0 < \Delta \bar{\ell}_{\mathrm{skipped}}$) holds for all $\gamma \in (1/\sqrt{2},\; 1]$.
