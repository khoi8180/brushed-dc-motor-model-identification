# First-Order DC Motor Identification via Position Integration & Gauss–Newton

**First-order DC motor system identification from step-response encoder counts using position-domain integration, two-point initialization, and Gauss–Newton nonlinear least squares.**

**Author:** Nguyen Huu Anh Khoi  
**GitHub:** [@khoi8180](https://github.com/khoi8180)  
**Contact:** [nguyenhuuanhkhoi@gmail.com](mailto:nguyenhuuanhkhoi@gmail.com)

![First-order DC motor identification results — Gauss-Newton fit vs. naive 2-point estimate and sub-count residuals](motor_sysid_results.png)

---

## Why Identify in the Position Domain?

Under the singular perturbation assumption that the electrical time constant is much faster than mechanical inertia ($`\tau_m \gg \tau_e = L_a/R_a`$), a small-to-medium brushed DC motor from input voltage $`V(s)`$ to angular velocity $`\Omega(s)`$ is modeled as:

```math
\frac{\Omega(s)}{V(s)} = \frac{K_{\text{DC}}}{\tau s + 1}
```

Estimating velocity directly from discrete encoder counts via Backward Euler finite differences:

```math
\omega[k] = \frac{\theta[k] - \theta[k-1]}{T_s}
```

acts as a high-pass filter that magnifies quantization noise by $`1/T_s`$ (a 1-count error at $`T_s = 1\text{ ms}`$ jumps by $`1000\times`$).

Formulating the problem directly in the **position domain** eliminates numerical differentiation entirely:

```math
\theta(t) = \int_0^t \omega(\sigma)\,d\sigma \implies \frac{\Theta(s)}{V(s)} = \frac{K_{\text{DC}}}{s(\tau s + 1)}
```

---

## Analytical Step Response (with Breakaway Delay $`t_d`$)

For a step voltage $`V(t) = V_0 u(t)`$ ($`V(s) = V_0 / s`$), the Laplace transform of shaft position is:

```math
F(s) = \Theta(s) = \frac{K_{\text{DC}} V_0}{s^2(\tau s + 1)}
```

Applying the Cauchy Residue Theorem at $`s = 0`$ (multiplicity 2) and $`s = -1/\tau`$ (simple pole):

1. **Residue at $`s = 0`$:**
   ```math
   \text{Res}[F(s)e^{st}, s=0] = \lim_{s\to 0}\frac{d}{ds}\left[\frac{K_{\text{DC}}V_0 e^{st}}{\tau s + 1}\right] = K_{\text{DC}}V_0(t - \tau)
   ```
2. **Residue at $`s = -1/\tau`$:**
   ```math
   \text{Res}\left[F(s)e^{st}, s=-\frac{1}{\tau}\right] = \lim_{s\to -1/\tau}\frac{K_{\text{DC}}V_0 e^{st}}{\tau s^2} = K_{\text{DC}}V_0\tau e^{-t/\tau}
   ```

Summing the residues gives the ideal position response:

```math
\theta(t) = K_{\text{DC}}V_0\left[t + \tau\left(e^{-t/\tau} - 1\right)\right]
```

### Accounting for Breakaway Stiction / Deadband Delay

On real gearmotors starting from rest, static friction and PWM deadband introduce a startup delay $`t_d`$ before the shaft first moves. Converting shaft angle to accumulated encoder counts $`c(t) = \theta(t)\cdot\frac{\text{CPR}}{2\pi}`$ and shifting by $`t_d`$:

```math
f(t, \mathbf{p}) = \begin{cases}
0, & t \le t_d \\[6pt]
a(t - t_d) - b\left(e^{\frac{a(t - t_d)}{b}} - 1\right), & t > t_d
\end{cases}
```

with parameter vector $`\mathbf{p} = \begin{bmatrix} a & b & t_d \end{bmatrix}^T`$, where:

```math
a = K_{\text{DC}} V_0 \frac{\text{CPR}}{2\pi} > 0, \qquad b = -a\tau < 0
```

Once $`(a, b, t_d)`$ are identified, the physical motor parameters follow directly:

```math
\omega_{ss} = a\,\frac{2\pi}{\text{CPR}}, \qquad K_{\text{DC}} = \frac{\omega_{ss}}{V_0}, \qquad \tau = -\frac{b}{a}
```

> **Note:** $`t_d`$ represents startup breakaway stiction from rest, not continuous transport delay once the motor is rotating. It is identified solely so it does not corrupt $`\tau`$; the nominal plant model for velocity control remains first-order $`G(s) = K_{\text{DC}}/(\tau s + 1)`$.

---

## Two-Stage Identification Algorithm

### Stage 1 — Two-Point Initialization (Warm Start)

For $`t - t_d \ge 5\tau`$, the exponential term decays ($`e^{-(t-t_d)/\tau} < 0.0067`$), leaving the linear asymptote:

```math
c(t) \approx a(t - t_d) + b = a t + (b - a t_d)
```

Selecting two steady-state points $`(t_1, c_1)`$ and $`(t_2, c_2)`$ gives a closed-form initial guess $`\mathbf{p}_0 = [a_0,\; b_0,\; t_{d,0}]^T`$:

```math
a_0 = \frac{c_2 - c_1}{t_2 - t_1}, \qquad b_0 = c_1 - a_0 t_1
```

and $`t_{d,0}`$ is read just before the first nonzero encoder tick.

> **Why not stop at the two-point method?**  
> If breakaway delay $`t_d`$ is ignored, the apparent intercept absorbs $`-a t_d`$: $`b_0 \approx b - a t_d`$. On the test dataset below, $`a t_d \approx 142\text{ cnt}`$ is actually **larger** than $`|b| \approx 133\text{ cnt}`$, which biases a naive two-point estimate of $`\tau`$ by more than **2×** ($`118\text{ ms}`$ vs. $`55\text{ ms}`$). Using $`\mathbf{p}_0`$ to warm-start Gauss–Newton cleanly separates $`t_d`$ from $`\tau`$.

### Stage 2 — Gauss–Newton Nonlinear Least Squares

Given $`N`$ encoder samples $`\{(t_i, c_i)\}_{i=1}^{N}`$, define the residual and least-squares objective:

```math
e_i(\mathbf{p}) = c_i - f(t_i, \mathbf{p}), \qquad S(\mathbf{p}) = \sum_{i=1}^{N} e_i(\mathbf{p})^2
```

Setting the gradient to zero yields:

```math
\mathbf{F}(\mathbf{p}) \triangleq \sum_{i=1}^{N} e_i(\mathbf{p})\,\mathbf{j}_i = \mathbf{0}, \qquad \mathbf{j}_i \triangleq \frac{\partial f(t_i, \mathbf{p})}{\partial \mathbf{p}}
```

Linearizing $`\mathbf{F}(\mathbf{p} + \Delta\mathbf{p}) \approx \mathbf{F}(\mathbf{p}) + \frac{\partial\mathbf{F}}{\partial\mathbf{p}}\Delta\mathbf{p} = \mathbf{0}`$ and noting $`\frac{\partial e_i}{\partial \mathbf{p}} = -\mathbf{j}_i`$:

```math
\sum_{i=1}^{N} e_i(\mathbf{p})\,\mathbf{j}_i + \sum_{i=1}^{N}\left(-\mathbf{j}_i\mathbf{j}_i^T + e_i(\mathbf{p})\,\mathbf{H}_i\right)\Delta\mathbf{p} = \mathbf{0}
```

Near the solution where residuals $`e_i`$ are small (sub-count quantization noise), dropping the second-order residual–Hessian term $`\sum e_i \mathbf{H}_i`$ gives the **Gauss–Newton** normal equations:

```math
\mathbf{J}^T \mathbf{J}\,\Delta\mathbf{p} = \mathbf{J}^T \mathbf{e} \implies \Delta\mathbf{p} = (\mathbf{J}^T \mathbf{J})^{-1}\mathbf{J}^T \mathbf{e} = \mathbf{J}^\dagger \mathbf{e}
```

Iterate $`\mathbf{p} \leftarrow \mathbf{p} + \Delta\mathbf{p}`$ until convergence.

#### Analytical Jacobian $`\mathbf{j}_i`$

For $`t_i \le t_d`$, $`\mathbf{j}_i = \mathbf{0}`$. For $`t_i > t_d`$, letting $`\Delta t = t_i - t_d`$ and $`u = \frac{a\Delta t}{b}`$:

```math
\mathbf{j}_i = \begin{bmatrix}
\dfrac{\partial f}{\partial a} \\[10pt]
\dfrac{\partial f}{\partial b} \\[10pt]
\dfrac{\partial f}{\partial t_d}
\end{bmatrix} = \begin{bmatrix}
\Delta t\,(1 - e^u) \\[6pt]
1 - (1 - u)\,e^u \\[6pt]
a\,(e^u - 1)
\end{bmatrix}
```

---

## Experimental Results (`sampling.txt`)

Two JGB37-520 brushed DC gearmotors ($`\text{CPR} = 4 \times 11 \times 30 = 1320`$, `11 PPR` encoder with `1:30` gearbox, `4×` quadrature) were logged from rest at $`T_s = 1\text{ ms}`$ under a step voltage $`V_0 = 0.40 \times 12.2\text{ V} = 4.88\text{ V}`$ (`40%` PWM on a `12.2 V` supply; `sampling.txt`, `2001` samples over `0–2.0 s`).

- **Stage 1 warm start** ($`t_1 = 0.5\text{ s},\; t_2 = 2.0\text{ s}`$):
  - Left: $`c_L(0.5) = 928,\; c_L(2.0) = 4576 \implies a_{L,0} = 2432.00\text{ cnt/s},\; b_{L,0} = -288.00\text{ cnt}`$
  - Right: $`c_R(0.5) = 938,\; c_R(2.0) = 4626 \implies a_{R,0} = 2458.67\text{ cnt/s},\; b_{R,0} = -291.33\text{ cnt}`$
  - Initial breakaway delay: $`t_{d,0} = 62.0\text{ ms}`$ *(first nonzero count occurs at `64 ms` on Left and `65 ms` on Right)*.
- **Stage 2 Gauss–Newton fit window:** $`t \in [0,\; 0.5\text{ s}]`$ (~$`8\tau`$ past breakaway, avoiding minor long-tail speed creep after `0.5 s` — see practical notes below).

| Parameter | Left Motor | Right Motor |
| :--- | :---: | :---: |
| Naive 2-point $`\tau = -b_0/a_0`$ | `118.42 ms` | `118.49 ms` |
| GN iterations | `7` | `8` |
| $`a`$ (`cnt/s`) | `2404.28` | `2421.01` |
| $`b`$ (`cnt`) | `-132.55` | `-132.89` |
| $`t_d`$ (`ms`) | `59.175` | `58.100` |
| $`\tau = -b/a`$ (`ms`) | `55.131` | `54.892` |
| $`\omega_{ss}`$ (`rad/s`) | `11.444` | `11.524` |
| $`K_{\text{DC}}`$ (`rad/(V·s)`) | `2.3451` | `2.3615` |
| **Fit RMSE (`cnt`)** | **`0.3243`** | **`0.3715`** |
| Transfer function $`G(s)`$ | $`\dfrac{2.345}{0.0551s + 1}`$ | $`\dfrac{2.361}{0.0549s + 1}`$ |

For reference, the theoretical RMSE floor of ideal uniform rounding quantization is $`1/\sqrt{12} \approx 0.2887\text{ cnt}`$. Both fits converge to within ~`0.04–0.08 cnt` of that floor—meaning essentially all remaining error is pure integer encoder quantization.

---

## Practical Notes

1. **Scope of applicability:** Tailored for small-to-medium PM DC motors where $`\tau_m \gg \tau_e = L_a/R_a`$. When $`\tau_e`$ is non-negligible, use a full second-order electromechanical model with current sensing.
2. **Zero-reference alignment:** Tare counts at the instant the step is applied ($`c_i \leftarrow c_i - c(0)`$). Any nonzero starting count shifts $`b`$ and biases $`\tau`$.
3. **Choosing the Gauss–Newton fit window:** Use enough linear tail to lock down the slope $`a`$ (~$`5\tau\text{–}10\tau`$ past $`t_d`$), without dragging the window out so far that battery sag, brush seating, or slow thermal drift bends the slope. On `sampling.txt`, fitting across `[0, 0.5 s]` captures the true transient at **`0.32–0.37 cnt` RMSE**; extending the window to `[0, 2.0 s]` lets a ~1.1–1.5% upward speed creep inflate RMSE to `2.0–2.7 cnt` and pull $`t_d`$ / $`\tau`$ slightly apart (`52 ms` / `67 ms`).
4. **Why analytical warm-start matters:** Gauss–Newton converges quadratically when initialized close to the solution. Initializing from the two-point asymptote + first-count delay avoids divergence and converges in under 10 iterations with no external optimization toolbox required.

---

## Reproducing the Results

Place `motor_sysid.m` and `sampling.txt` in the same folder and run:

```matlab
motor_sysid
```

No Statistics / System Identification Toolbox is required—the script solves the normal equations analytically using base MATLAB.
