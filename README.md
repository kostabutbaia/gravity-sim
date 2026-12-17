# Gravity Simulator

A Python framework for simulating N-body gravitational systems. Four classical numerical integration methods are compared across five physical scenarios, with animated GIF output and an energy-stability benchmark.


![](solutions/energy_benchmark/RK4/elliptic_energy_0.01.gif)

![](solutions/energy_benchmark/Verlet/elliptic_energy_0.01.gif)

---

## The Problem

We simulate the motion of $N$ point masses interacting purely through Newtonian gravity. The acceleration of body $i$ due to all other bodies is

$$\ddot{\mathbf{r}}_i = -G \sum_{j \neq i} \frac{m_j \left(\mathbf{r}_i - \mathbf{r}_j\right)}{\left|\mathbf{r}_i - \mathbf{r}_j\right|^3}$$

where $G$ is the gravitational constant (set to 1 in dimensionless units), $m_j$ are masses, and $\mathbf{r}_i \in \mathbb{R}^2$ are position vectors.

For bound systems the total mechanical energy is conserved:

$$E = \underbrace{\sum_{i} \frac{1}{2}\, m_i\, |\mathbf{v}_i|^2}_{E_k\;\text{(kinetic)}} \underbrace{-\; G \sum_{i < j} \frac{m_i\, m_j}{|\mathbf{r}_i - \mathbf{r}_j|}}_{E_p\;\text{(potential)}}$$

Numerical integrators introduce a discretisation error on each step, causing $E$ to drift or oscillate over time. The choice of integrator critically determines whether the simulation remains physically plausible over long runs.

---

## Numerical Methods

### 1. Verlet (Position Verlet)

A second-order, symplectic, position-only method. No explicit velocity is tracked; it is recovered from adjacent positions when needed.

$$\boxed{\mathbf{r}_{n+1} = 2\,\mathbf{r}_n - \mathbf{r}_{n-1} + \mathbf{a}_n\,\Delta t^2}$$

The first step bootstraps from initial velocity: $\mathbf{r}_1 = \mathbf{r}_0 + \mathbf{v}_0\,\Delta t + \tfrac{1}{2}\mathbf{a}_0\,\Delta t^2$.

**Order:** 2 &emsp;**Symplectic:** yes &emsp;**Function evals per step:** 1

---

### 2. Velocity Verlet

An explicit, second-order, symplectic method that tracks both position and velocity. Requires the acceleration evaluated at both the current and next position.

$$\mathbf{r}_{n+1} = \mathbf{r}_n + \mathbf{v}_n\,\Delta t + \tfrac{1}{2}\,\mathbf{a}_n\,\Delta t^2$$

$$\boxed{\mathbf{v}_{n+1} = \mathbf{v}_n + \frac{\mathbf{a}_n + \mathbf{a}_{n+1}}{2}\,\Delta t}$$

**Order:** 2 &emsp;**Symplectic:** yes &emsp;**Function evals per step:** 2

---

### 3. Leapfrog (Symplectic Euler variant)

A first-order symplectic method using a kick-then-drift strategy. Velocities are updated with the current-step acceleration, then positions are advanced with the already-updated velocity.

$$\mathbf{v}_{n+1} = \mathbf{v}_n + \mathbf{a}_n\,\Delta t$$

$$\boxed{\mathbf{r}_{n+1} = \mathbf{r}_n + \mathbf{v}_{n+1}\,\Delta t}$$

**Order:** 1 &emsp;**Symplectic:** yes &emsp;**Function evals per step:** 1

---

### 4. Runge-Kutta 4 (RK4)

A classical four-stage explicit method offering fourth-order accuracy. Define position increments $\mathbf{l}_k$ and velocity increments $\mathbf{k}_k$:

$$\mathbf{l}_1 = \Delta t\,\mathbf{v}_n, \qquad \mathbf{k}_1 = \Delta t\,\mathbf{a}(\mathbf{r}_n)$$

$$\mathbf{l}_2 = \Delta t\!\left(\mathbf{v}_n + \tfrac{1}{2}\mathbf{k}_1\right), \qquad \mathbf{k}_2 = \Delta t\,\mathbf{a}\!\left(\mathbf{r}_n + \tfrac{1}{2}\mathbf{l}_1\right)$$

$$\mathbf{l}_3 = \Delta t\!\left(\mathbf{v}_n + \tfrac{1}{2}\mathbf{k}_2\right), \qquad \mathbf{k}_3 = \Delta t\,\mathbf{a}\!\left(\mathbf{r}_n + \tfrac{1}{2}\mathbf{l}_2\right)$$

$$\mathbf{l}_4 = \Delta t\!\left(\mathbf{v}_n + \mathbf{k}_3\right), \qquad \mathbf{k}_4 = \Delta t\,\mathbf{a}\!\left(\mathbf{r}_n + \mathbf{l}_3\right)$$

$$\boxed{\mathbf{r}_{n+1} = \mathbf{r}_n + \frac{\mathbf{l}_1 + 2\mathbf{l}_2 + 2\mathbf{l}_3 + \mathbf{l}_4}{6}, \qquad \mathbf{v}_{n+1} = \mathbf{v}_n + \frac{\mathbf{k}_1 + 2\mathbf{k}_2 + 2\mathbf{k}_3 + \mathbf{k}_4}{6}}$$

**Order:** 4 &emsp;**Symplectic:** no &emsp;**Function evals per step:** 4

---

## Running the Experiments

```bash
# Run everything (benchmark + all animations)
python main.py

# Energy drift benchmark only → solutions/energy_benchmark/
python main.py --benchmark

# Animations only → solutions/<case>/<method>/
python main.py --animations
```

Requirements: `numpy`, `matplotlib`, `Pillow`.

---

## Experiments

### 1. Elliptic Orbit

A two-body system with a heavy primary ($M=2$) and a light secondary ($m=10^{-4}$), separated by distance $d=1$. The secondary receives a velocity kick of $+0.8$ on top of the circular-orbit speed, launching it into an elliptical orbit.

The orbital period for a circular orbit at separation $d$ around a combined mass $M+m$ is

$$T = 2\pi\sqrt{\frac{d^3}{G(M + m)}} \approx 4.44$$

Both bodies orbit their common centre of mass, though the primary barely moves due to the extreme mass ratio.

| RK4 | Velocity Verlet | Leapfrog | Verlet |
|:---:|:---------------:|:--------:|:------:|
| ![](solutions/elliptic/RK4/elliptic_0.01.gif) | ![](solutions/elliptic/VelocityVerlet/elliptic_0.01.gif) | ![](solutions/elliptic/Leapfrog/elliptic_0.01.gif) | ![](solutions/elliptic/Verlet/elliptic_0.01.gif) |

---

### 2. Pluto–Charon System

A binary system with two bodies of comparable mass: Pluto ($M_p = 8.253$) and Charon ($M_c = 1$). Both are initialised on circular orbits around their barycentre using the circular orbital velocity

$$v_{\rm orb} = M_2 \sqrt{\frac{G}{d(M_1 + M_2)}}$$

Because the masses are comparable, both bodies describe visible arcs and the barycentre lies visibly between them.

| RK4 ($\Delta t = 0.01$) | RK4 ($\Delta t = 0.02$) |
|:-----------------------:|:-----------------------:|
| ![](solutions/plutocharon/RK4/plutocharon_0.01.gif) | ![](solutions/plutocharon/RK4/plutocharon_0.02.gif) |

---

### 3. Curved Trajectory (Gravitational Deflection)

A large body ($M = 5$) drifts slowly to the right while a light test particle ($m = 10^{-4}$) approaches from below at speed $|\mathbf{v}| \approx \sqrt{M+1} + 1$ on a near-parabolic trajectory. The particle is deflected by gravity and curves around the massive body.

The deflection angle $\theta$ for a hyperbolic encounter with impact parameter $b$ and velocity $v_\infty$ is

$$\tan\!\left(\frac{\theta}{2}\right) = \frac{GM}{b\,v_\infty^2}$$

| RK4 | Velocity Verlet | Verlet |
|:---:|:---------------:|:------:|
| ![](solutions/curve/RK4/curve_0.01.gif) | ![](solutions/curve/VelocityVerlet/curve_0.01.gif) | ![](solutions/curve/Verlet/curve_0.01.gif) |

---

### 4. Gravitational Assist (Assist)

A three-body scenario: a Sun-like star ($M_S = 2083$), a Jupiter-like planet ($M_J = 1$) in circular orbit at $d = 10$, and an effectively massless spacecraft ($m \approx 10^{-25}$). The spacecraft approaches the planet on a carefully tuned hyperbolic trajectory designed to extract kinetic energy from the planet's orbital motion — the classic Oberth / gravity-assist slingshot.

The hyperbolic excess velocity and encounter geometry are set so the spacecraft exits with a significantly higher heliocentric speed, mirroring real interplanetary mission design (Voyager, Cassini).

![Gravitational Assist](solutions/assist/Verlet/assist_0.02.gif)

---

### 5. Modified Gravitational Assist (GravAssist)

A variant of Experiment 4 in which the spacecraft's initial $\delta v$ includes an extra $+1$ impulse:

$$\delta v = \sqrt{\frac{GM_S}{r}}\!\left(\sqrt{\frac{2d}{r+d}} - 1\right) + 1$$

and the encounter angle is shifted by $+0.085$ rad. The additional velocity pushes the spacecraft onto a more energetic trajectory; depending on the planet's position it can achieve escape velocity from the stellar system.

| RK4 | Velocity Verlet |
|:---:|:---------------:|
| ![](solutions/gravassist/RK4/gravassist_0.01.gif) | ![](solutions/gravassist/VelocityVerlet/gravassist_0.01.gif) |

---

### 6. Energy Drift Benchmark

**Goal:** quantify the long-term stability and accuracy trade-offs of each integration method by monitoring total mechanical energy $E(t)$ over many orbits.

**Setup:** the Elliptic case is used because it is a closed, bound 2-body system with a known conserved quantity. Each of the four methods is run for $t \in [0, 20]$ at five step sizes $\Delta t \in \{0.001,\, 0.005,\, 0.01,\, 0.02,\, 0.05\}$. The relative energy drift is defined as

$$\varepsilon(t) = \frac{E(t) - E_0}{|E_0|}$$

For Verlet (which tracks no explicit velocity) the kinetic energy is recovered via central differences:

$$\mathbf{v}_n \approx \frac{\mathbf{r}_{n+1} - \mathbf{r}_{n-1}}{2\,\Delta t}$$

**Expected results:**

- **Symplectic methods** (Verlet, Velocity Verlet, Leapfrog) preserve a *modified* Hamiltonian exactly. As a result, $\varepsilon(t)$ oscillates around zero with bounded amplitude proportional to $\Delta t^p$ — it does not grow over time regardless of how long the simulation runs.
- **RK4** is not symplectic. At moderate $\Delta t$ its high accuracy keeps $\varepsilon$ tiny for the duration shown, but the error is not bounded in the same structural sense; at large $\Delta t$ a systematic drift emerges.
- The **convergence plot** (log-log of $\max|\varepsilon|$ vs $\Delta t$) reveals the order of each method: slope $\approx 4$ for RK4, slope $\approx 2$ for Velocity Verlet and Verlet, slope $\approx 1$ for the Leapfrog (Symplectic Euler) variant used here.

**Run:**

```bash
python main.py --benchmark
```

Output is written to `solutions/energy_benchmark/`:

| RK4 | Velocity Verlet |
|:---:|:---------------:|
| ![](solutions/energy_benchmark/RK4/elliptic_energy_0.01.gif) | ![](solutions/energy_benchmark/VelocityVerlet/elliptic_energy_0.01.gif) |

| Leapfrog | Verlet |
|:--------:|:------:|
| ![](solutions/energy_benchmark/Leapfrog/elliptic_energy_0.01.gif) | ![](solutions/energy_benchmark/Verlet/elliptic_energy_0.01.gif) |

Each GIF shows the simulation on the left and the total energy $E(t)$ being drawn live on the right. The dashed line marks $E_0$.

- `energy_drift_convergence.png` — log-log convergence plot with $O(\Delta t^2)$ and $O(\Delta t^4)$ reference lines