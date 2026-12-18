# Electrostatic Potentials from AMOEBA Polarizable Simulations: Theory, Conventions, and Implementation

This document explains why computing the macroscopic electrostatic potential $\Phi(\mathbf{r})$ from **AMOEBA** trajectories differs fundamentally from fixed-charge (CHARMM, Amber, GROMOS, ECC) and Drude polarizable simulations, and derives step-by-step the complete mathematical framework implemented in `potential.py` and `amoeba_backend.py`.

---

## 1. Why Standard Potential Tools (`gmx potential`) Fail on AMOEBA

In **fixed-charge** force fields (including electronic continuum correction, ECC) and **Drude oscillator** force fields, *every* electrostatic degree of freedom is represented as a set of **point monopoles** $\{q_i\}$ at coordinates $\{\mathbf{r}_i\}$ (in Drude, atomic electronic polarization is explicitly carried by mobile Drude charges $\pm q_{D,i}$ displaced by $\mathbf{d}_i$ from their parent cores). Consequently, the microscopic charge density is purely monopolar:

$$\rho(\mathbf{r}) = \sum_{i=1}^{N} q_i\,\delta(\mathbf{r} - \mathbf{r}_i)$$

and solving Poisson's equation $\nabla^2 \Phi = -\rho/\varepsilon_0$ from the binned charge density $\rho(z)$ (as done by `gmx potential` and non-AMOEBA `potential.py`) captures 100% of the electrostatics.

In **AMOEBA** (*Atomic Multipole Optimized Energetics for Biomolecular Applications*; Ren & Ponder, *J. Phys. Chem. B* 2003; Shi et al., *JCTC* 2013), each atomic site $i$ does **not** carry only a point charge. Instead, its electrostatic representation is a **point multipole expansion truncated at quadrupole order**, augmented by a **point inducible dipole**:

$$\Big\{\, q_i,\quad \boldsymbol{\mu}_i^{\text{perm}},\quad \boldsymbol{\mu}_i^{\text{ind}},\quad \mathbf{Q}_i \,\Big\}$$

where:
1. $q_i$ (`e`) is the static atomic **monopole** (net charge);
2. $\boldsymbol{\mu}_i^{\text{perm}}$ (`e·nm`) is the static atomic **permanent dipole** (defined in a local bonded molecular frame and rotated into the laboratory frame every timestep);
3. $\boldsymbol{\mu}_i^{\text{ind}}$ (`e·nm`) is the instantaneous **induced dipole**, determined self-consistently from the total electric field of all permanent multipoles and all other induced dipoles via Thole-damped dipole–dipole interactions;
4. $\mathbf{Q}_i$ (`e·nm²`) is the static **traceless atomic quadrupole tensor** ($\operatorname{Tr}\mathbf{Q}_i = 0$), also rotated from the local frame into the laboratory frame every timestep.

### How Bad Is Ignoring Higher Multipoles? (Real Biomolecular Numbers)

If one feeds only AMOEBA's atomic monopoles $\{q_i\}$ into a standard point-charge Poisson solver, the resulting potential is **qualitatively and quantitatively wrong**:

| Biomolecular Test System (`amoeba2018` / `water03`) | Monopole $\Phi_q$ | Perm. Dipole $\Phi_{\text{perm}}$ | Induced Dipole $\Phi_{\text{ind}}$ | Quadrupole $\Phi_{\text{quad}}$ | **Total AMOEBA $\Phi$** | Error if Monopole-Only |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **Pure 128-POPE bilayer** (`core − water`, `310 K`) | **`-442 mV`** | `+116 mV` | **`+1,262 mV`** | `-17 mV` (`87 mV` peak-to-peak at interface) | **`+919 mV`** | **Wrong sign!** (`-442` vs `+919 mV`) |
| **CompEL MthK / POPE** ($\Delta q = +4\,e$, `ΔV = Φ_A − Φ_B`) | `+585 mV` | `-13 mV` | **`-300 mV`** | `0 mV` (cancels in isotropic bulk) | **`+272 mV`** | **2.15× too large** (omits $\varepsilon_{\text{el}} \approx 2.15$) |
| **CompEL gA / DMPC** ($\Delta q = +2\,e$, `ΔV = Φ_A − Φ_B`) | `+679 mV` | `-15 mV` | **`-381 mV`** | `0 mV` (cancels in isotropic bulk) | **`+283 mV`** | **2.40× too large** (omits $\varepsilon_{\text{el}} \approx 2.40$) |

Two physical lessons stand out immediately:
* In a **lipid bilayer**, AMOEBA places much smaller partial charges on water oxygen and lipid carbonyls than additive force fields, shifting a large fraction of the molecular polarity into $\boldsymbol{\mu}^{\text{perm}}$ and $\boldsymbol{\mu}^{\text{ind}}$. Induced dipoles alone contribute over **+1.2 V** across the POPE interface; omitting them flips the sign of the membrane dipole potential.
* Across a **charged double membrane (CompEL)**, induced dipoles provide the **electronic dielectric screening** ($\varepsilon_{\text{el}} \approx 2.1\text{–}2.4$), cutting the bare monopole voltage in half and yielding realistic biological bilayer capacitances ($C_m \approx 0.78\text{–}0.86\;\mu\text{F/cm}^2$). Even when replicate monopole drops fluctuate by ~200 mV, induced dipoles self-consistently compensate to lock the total transmembrane voltage within a few millivolts.

---

## 2. Step-by-Step Mathematical Derivation

### Step 1: Effective Point-Multipole Charge Density

Consider a localized charge distribution $\rho_i(\mathbf{r}_i + \mathbf{u})$ centered on site $\mathbf{r}_i$. Its electrostatic potential at $\mathbf{r}$ (with $\mathbf{R} = \mathbf{r} - \mathbf{r}_i$) admits the Cartesian Taylor expansion:

$$\phi_i(\mathbf{r}) = \frac{1}{4\pi\varepsilon_0} \int \frac{\rho_i(\mathbf{r}_i + \mathbf{u})}{|\mathbf{R} - \mathbf{u}|}\,d^3u = \frac{1}{4\pi\varepsilon_0} \left[ \frac{q_i}{R} - \mu_{i,\alpha}\,\partial_\alpha\!\left(\frac{1}{R}\right) + \frac{1}{2}\,M_{i,\alpha\beta}\,\partial_\alpha\partial_\beta\!\left(\frac{1}{R}\right) - \cdots \right]$$

where repeated Greek indices $\alpha,\beta \in \{x,y,z\}$ are summed, $\partial_\alpha \equiv \frac{\partial}{\partial r_\alpha}$, and:

$$q_i = \int \rho_i\,d^3u, \qquad \mu_{i,\alpha} = \int \rho_i\,u_\alpha\,d^3u, \qquad M_{i,\alpha\beta} = \int \rho_i\,u_\alpha u_\beta\,d^3u.$$

Using the Green's function identity $-\nabla^2\!\left(\frac{1}{4\pi|\mathbf{r}-\mathbf{r}_i|}\right) = \delta(\mathbf{r}-\mathbf{r}_i)$, this potential satisfies Poisson's equation $-\nabla^2 \phi = \rho_{\text{eff}}/\varepsilon_0$ with the **distributional effective charge density**:

$$\rho_{\text{eff}}(\mathbf{r}) = \sum_{i=1}^{N} \left[\, q_i\,\delta(\mathbf{r}-\mathbf{r}_i) - \left(\mu_{i,\alpha}^{\text{perm}} + \mu_{i,\alpha}^{\text{ind}}\right)\partial_\alpha\delta(\mathbf{r}-\mathbf{r}_i) + \tilde{Q}_{i,\alpha\beta}\,\partial_\alpha\partial_\beta\delta(\mathbf{r}-\mathbf{r}_i) \,\right]$$

where $\tilde{Q}_{i,\alpha\beta}$ is the quadrupole tensor normalized so that its far-field potential is $\frac{1}{4\pi\varepsilon_0}\tilde{Q}_{i,\alpha\beta}\,\partial_\alpha\partial_\beta(1/R)$.

---

### Step 2: Exact OpenMM `AmoebaMultipoleForce` Quadrupole Convention

Quadrupole normalizations vary notoriously across textbooks and MD codes:
* **Jackson convention:** $Q^{\text{Jackson}}_{\alpha\beta} = \int \rho\,(3 u_\alpha u_\beta - u^2\delta_{\alpha\beta})\,d^3u$, which enters the potential with prefactor $\frac{1}{6}$.
* **Buckingham / Stone convention:** $\Theta_{\alpha\beta} = \frac{1}{2}\int \rho\,(3 u_\alpha u_\beta - u^2\delta_{\alpha\beta})\,d^3u = \frac{1}{2} Q^{\text{Jackson}}_{\alpha\beta}$, which enters with prefactor $\frac{1}{3}$.
* **Tinker / OpenMM `AmoebaMultipoleForce` convention:** OpenMM stores `molecularQuadrupole` $\mathbf{Q}^{\text{OpenMM}} = \frac{1}{3} Q^{\text{Jackson}} = \frac{2}{3}\Theta$ (in units of `e·nm²`, traceless: $\sum_\alpha Q^{\text{OpenMM}}_{\alpha\alpha} = 0$).

Directly probing OpenMM `AmoebaMultipoleForce` with a unit test charge $q = +1\,e$ at $\mathbf{r} = (0, 0, R)$ interacting with an aligned site carrying $\mathbf{Q}^{\text{OpenMM}} = \operatorname{diag}(-\tfrac{1}{2}, -\tfrac{1}{2}, +1)\;e\cdot\text{nm}^2$ confirms to machine precision:

$$\phi_{\text{quad}}^{\text{OpenMM}}(\mathbf{r}) = \frac{1}{4\pi\varepsilon_0} \sum_{\alpha,\beta} Q_{\alpha\beta}^{\text{OpenMM}}\,\partial_\alpha\partial_\beta\!\left(\frac{1}{r}\right) = \frac{1}{4\pi\varepsilon_0} \sum_{\alpha,\beta} Q_{\alpha\beta}^{\text{OpenMM}} \frac{3 r_\alpha r_\beta - r^2 \delta_{\alpha\beta}}{r^5}.$$

Evaluating along $(0,0,R)$ gives $\phi(0,0,R) = \frac{1}{4\pi\varepsilon_0}\left[(-\tfrac{1}{2})(-\tfrac{1}{R^3}) + (-\tfrac{1}{2})(-\tfrac{1}{R^3}) + (+1)(+\tfrac{2}{R^3})\right] = +\frac{3\,Q_{zz}^{\text{OpenMM}}}{4\pi\varepsilon_0 R^3}$. Comparing directly against $\frac{1}{4\pi\varepsilon_0}\tilde{Q}_{\alpha\beta}\,\partial_\alpha\partial_\beta(1/r)$ proves that **the exact prefactor is unity**:

$$\tilde{Q}_{\alpha\beta} = 1.0 \times Q_{\alpha\beta}^{\text{OpenMM}}.$$

> **Independent point-charge cross-check (included in `tests/test_amoeba.py`):** An explicit 6-charge octahedral traceless quadrupole placing $+q$ at $(0,0,\pm a)$ and $-\frac{q}{2}$ at $(\pm a,0,0), (0,\pm a,0)$ with $q a^2 = Q_{zz}^{\text{OpenMM}}$ reproduces OpenMM's exact far-field potential $\frac{3 Q_{zz}^{\text{OpenMM}}}{4\pi\varepsilon_0 R^3}$, and solving the 1D Fourier Poisson equation directly on a periodic slab of 4,000 such 6-charge quadrupoles matches $-\mathcal{Q}_{zz}^{\text{OpenMM}}(z)/\varepsilon_0$ to a ratio of **`1.0005`**.

---

### Step 3: 1D Laterally Averaged Poisson Equation & Fourier Solution

Define the coarse-grained, laterally averaged (over $x, y$) multipole densities in slice $z$ (of exact triclinic volume $V_{\text{slice}} = V_{\text{box}}/N_{\text{slices}}$):

$$\rho_q(z) = \left\langle \frac{1}{V_{\text{slice}}} \sum_{i \in z} q_i \right\rangle \quad \left[\frac{e}{\text{nm}^3}\right]$$

$$P_z^{\text{perm}}(z) = \left\langle \frac{1}{V_{\text{slice}}} \sum_{i \in z} \mu_{i,z}^{\text{perm}} \right\rangle, \qquad P_z^{\text{ind}}(z) = \left\langle \frac{1}{V_{\text{slice}}} \sum_{i \in z} \mu_{i,z}^{\text{ind}} \right\rangle \quad \left[\frac{e}{\text{nm}^2}\right]$$

$$\mathcal{Q}_{zz}(z) = \left\langle \frac{1}{V_{\text{slice}}} \sum_{i \in z} Q_{i,zz}^{\text{OpenMM, lab}} \right\rangle \quad \left[\frac{e}{\text{nm}}\right]$$

Converting to SI units (`C/m³`, `C/m²`, `C/m`):

$$\rho_{q,\text{SI}} = \rho_q \frac{e}{(10^{-9}\text{ m})^3}, \qquad P_{z,\text{SI}} = P_z \frac{e}{(10^{-9}\text{ m})^2}, \qquad \mathcal{Q}_{zz,\text{SI}} = \mathcal{Q}_{zz} \frac{e}{10^{-9}\text{ m}}.$$

Under periodic boundary conditions, all lateral derivatives ($\partial_x, \partial_y$) vanish upon $(x, y)$ integration, leaving the exact 1D macroscopic Poisson equation:

$$-\frac{d^2 \Phi(z)}{dz^2} = \frac{1}{\varepsilon_0}\left[\, \rho_q(z) - \frac{d P_z^{\text{perm}}(z)}{dz} - \frac{d P_z^{\text{ind}}(z)}{dz} + \frac{d^2 \mathcal{Q}_{zz}(z)}{dz^2} \,\right].$$

#### Fourier-Space Solution (Default — Inherently Periodic, Zero Slice-Count Artifacts)

Using the discrete Fourier transform convention of `numpy.fft.rfft` ($\hat{f}(k) = \sum_n f_n e^{-i k z_n}$, so $\mathcal{F}[\partial_z f] = +i k\,\hat{f}(k)$ and $\mathcal{F}[\partial_z^2 f] = -k^2\,\hat{f}(k)$), Poisson's equation becomes purely algebraic for every nonzero wavenumber $k_z \neq 0$:

$$k_z^2 \hat{\Phi}(k_z) = \frac{1}{\varepsilon_0}\left[\, \hat{\rho}_q(k_z) - i k_z \hat{P}_z^{\text{perm}}(k_z) - i k_z \hat{P}_z^{\text{ind}}(k_z) - k_z^2 \hat{\mathcal{Q}}_{zz}(k_z) \,\right].$$

Dividing by $k_z^2$ separates the total potential cleanly into four additive components (with the $k_z = 0$ gauge offset set to zero):

$$\Phi_{\text{tot}}(z) = \Phi_q(z) + \Phi_{\text{perm}}(z) + \Phi_{\text{ind}}(z) + \Phi_{\text{quad}}(z)$$

where for $k_z \neq 0$:

$$\hat{\Phi}_q(k_z) = \frac{\hat{\rho}_q(k_z)}{k_z^2\,\varepsilon_0}$$

$$\hat{\Phi}_{\text{perm}}(k_z) = \frac{-i\,\hat{P}_z^{\text{perm}}(k_z)}{k_z\,\varepsilon_0}, \qquad \hat{\Phi}_{\text{ind}}(k_z) = \frac{-i\,\hat{P}_z^{\text{ind}}(k_z)}{k_z\,\varepsilon_0}$$

$$\hat{\Phi}_{\text{quad}}(k_z) = -\frac{\hat{\mathcal{Q}}_{zz}(k_z)}{\varepsilon_0} \quad \Longleftrightarrow \quad \Phi_{\text{quad}}(z) = -\frac{\mathcal{Q}_{zz}(z) - \langle \mathcal{Q}_{zz} \rangle}{\varepsilon_0}.$$

The corresponding total electric field $E_z(z) = -\frac{d\Phi_{\text{tot}}}{dz}$ is:

$$\hat{E}_{\text{tot}}(k_z) = -i k_z\,\hat{\Phi}_{\text{tot}}(k_z) \quad \Longleftrightarrow \quad E_{\text{tot}}(z) = E_q(z) - \frac{P_z^{\text{tot}}(z) - \langle P_z^{\text{tot}} \rangle}{\varepsilon_0} + \frac{1}{\varepsilon_0}\frac{d\mathcal{Q}_{zz}(z)}{dz}.$$

#### Real-Space Interpretation & Sanity Checks

1. **Monopole $\Phi_q$:** Identical to Gurtovenko & Vattulainen (*J. Chem. Phys.* 2009) and standard `potential.py`. A positive charge sheet $+\sigma$ produces a positive potential peak.
2. **Dipole $\Phi_{\text{dip}}$:** Integrating $\frac{d\Phi_{\text{dip}}}{dz} = +\frac{P_z - \langle P_z \rangle}{\varepsilon_0}$ shows that crossing a dipole sheet pointing in $+z$ ($-q$ on the left, $+q$ on the right, so $P_z > 0$) raises $\Phi$ by $+\frac{\int P_z\,dz}{\varepsilon_0}$. Solving in Fourier space also avoids the half-bin phase shift between cumulative sums and Fourier-integrated $\Phi_q$.
3. **Quadrupole $\Phi_{\text{quad}}$:** Purely **local** in $z$ — it requires no spatial integration. Because AMOEBA atomic quadrupoles are traceless ($Q_{xx} + Q_{yy} + Q_{zz} = 0$), orientational averaging in any **isotropic bulk phase** (e.g., bulk water in CompEL compartments A and B) yields $\langle Q_{i,zz} \rangle = \frac{1}{3}\langle \operatorname{Tr}\mathbf{Q}_i \rangle = 0$ identically. Thus $\Phi_{\text{quad}}$ contributes **zero** to the bulk-to-bulk transmembrane voltage $\Delta V = \Phi_A - \Phi_B$, but produces a genuine local potential profile across **anisotropic interfaces** (lipid headgroups, oriented interfacial waters, and membrane-spanning helices).
4. **Classical real-space integration (`-classical`):** Evaluates $\Phi_q$ with the existing real-space double trapezoid integral, $\Phi_{\text{perm/ind}}$ by trapezoidal integration of $E_{\text{dip}}(z) = -(P_z - \langle P_z \rangle)/\varepsilon_0$ (with optional `-sachs`/`-correct` linear drift removal), and $\Phi_{\text{quad}} = -(\mathcal{Q}_{zz} - \langle\mathcal{Q}_{zz}\rangle)/\varepsilon_0$.

#### Reflection Parity Under `-symm`

For a symmetric bilayer centered at $z = L_z/2$, reflection $z \mapsto L_z - z$ transforms the three multipole densities with distinct parities:
* Monopole density $\rho_q(z)$ is **even**: $\rho_q^{\text{sym}}(z) = \tfrac{1}{2}[\rho_q(z) + \rho_q(L_z - z)]$.
* Dipole density $P_z(z)$ is an axial vector component along $z$, hence **odd**:
  $$P_z^{\text{sym}}(z) = \tfrac{1}{2}\big[P_z(z) - P_z(L_z - z)\big].$$
  *(Adding instead of subtracting would wrongly cancel symmetric inward-pointing leaflet dipoles to zero!)*
* Quadrupole density $\mathcal{Q}_{zz}(z)$ transforms as $z^2$ ($(-1)^2 = +1$), hence **even**:
  $$\mathcal{Q}_{zz}^{\text{sym}}(z) = \tfrac{1}{2}\big[\mathcal{Q}_{zz}(z) + \mathcal{Q}_{zz}(L_z - z)\big].$$

All four resulting potential profiles $\Phi_q, \Phi_{\text{perm}}, \Phi_{\text{ind}}, \Phi_{\text{quad}}$ are **even**, and $E_z(z)$ is **odd**.

---

### Step 4: Exact Extension to 2D Potential Maps (`-2Dmap`)

Averaging $\rho_{\text{eff}}(\mathbf{r})$ along the third box axis (leaving a 2D plane with coordinates $(x_1, x_2)$ and wavevectors $(k_1, k_2)$) eliminates only derivatives along the averaged axis. In 2D Fourier space, every nonzero wavevector $(k_1, k_2) \neq (0, 0)$ obeys:

$$\hat{\Phi}(k_1, k_2) = \frac{\hat{\rho}_q(k_1, k_2) - i\big[k_1 \hat{P}_1(k_1, k_2) + k_2 \hat{P}_2(k_1, k_2)\big] - \big[k_1^2 \hat{\mathcal{Q}}_{11}(k_1, k_2) + 2 k_1 k_2 \hat{\mathcal{Q}}_{12}(k_1, k_2) + k_2^2 \hat{\mathcal{Q}}_{22}(k_1, k_2)\big]}{(k_1^2 + k_2^2)\,\varepsilon_0}$$

where $P_\alpha = P_\alpha^{\text{perm}} + P_\alpha^{\text{ind}}$ for $\alpha \in \{1, 2\}$, and we bin the three in-plane quadrupole tensor components $\mathcal{Q}_{11}, \mathcal{Q}_{12}, \mathcal{Q}_{22}$ (symmetric: $\mathcal{Q}_{12} = \mathcal{Q}_{21}$).

Notice an exact consistency check: setting $k_1 = 0$ (which corresponds to laterally averaging the 2D potential map over $x_1$) cancels all $k_1$ terms — including the off-diagonal cross-term $2 k_1 k_2 \hat{\mathcal{Q}}_{12}$ — and recovers the exact 1D equations for $\Phi_q(x_2), \Phi_{\text{dip}}(x_2), \Phi_{\text{quad}}(x_2)$ identically (verified to `< 1e-12 V` in `tests/test_amoeba.py`).

---

### Step 5: Rotating Local-Frame Multipoles to the Laboratory Frame

OpenMM's `AmoebaMultipoleForce` directly exposes `getLabFramePermanentDipoles(context)` and `getInducedDipoles(context)`, but **does not expose lab-frame quadrupoles**. To compute $\mathbf{Q}_i^{\text{lab}}$ without altering OpenMM, `amoeba_backend.py` constructs the exact $3 \times 3$ local-to-lab transformation matrix $\mathbf{R}_i = [\,\mathbf{e}_x \mid \mathbf{e}_y \mid \mathbf{e}_z\,]$ (whose columns are the local unit frame vectors in laboratory coordinates) in vectorized NumPy:

$$\boldsymbol{\mu}_i^{\text{perm, lab}} = \mathbf{R}_i\,\boldsymbol{\mu}_i^{\text{local}}, \qquad \mathbf{Q}_i^{\text{lab}} = \mathbf{R}_i\,\mathbf{Q}_i^{\text{local}}\,\mathbf{R}_i^T.$$

For 1D profiles along Cartesian axis $\alpha$, only the single diagonal lab component is needed:

$$Q_{i,\alpha\alpha}^{\text{lab}} = \sum_{a,b=0}^{2} R_{i,\alpha a}\,Q_{i,ab}^{\text{local}}\,R_{i,\alpha b}$$

and for 2D maps on plane $(\alpha_1, \alpha_2)$, only $Q_{i,\alpha_1\alpha_1}^{\text{lab}}$, $Q_{i,\alpha_1\alpha_2}^{\text{lab}}$, and $Q_{i,\alpha_2\alpha_2}^{\text{lab}}$ are needed (`~12 ms/frame` for 30,000 atoms via `np.einsum`).

Let $\hat{\mathbf{u}}_k = \operatorname{unit}(\operatorname{min\_image}(\mathbf{r}_{k} - \mathbf{r}_i))$ denote the minimum-image unit bond vector from atom $i$ to reference atom $k \in \{z, x, y\}$ (using triclinic minimum-image wrapping so molecules straddling a periodic boundary never corrupt local frames). `amoeba_backend.py` implements all six OpenMM `AmoebaMultipoleForce` axis conventions:

1. **`ZThenX`:**
   $$\mathbf{e}_z = \hat{\mathbf{u}}_z, \qquad \mathbf{e}_x = \operatorname{unit}\!\big(\hat{\mathbf{u}}_x - (\hat{\mathbf{u}}_x \cdot \mathbf{e}_z)\mathbf{e}_z\big), \qquad \mathbf{e}_y = \mathbf{e}_z \times \mathbf{e}_x.$$
   * **OpenMM chiral reflection rule:** When a third reference atom `multipoleAtomY` ($y \ge 0$, e.g., chiral protein $\text{C}_\alpha$ centers) is defined, OpenMM evaluates $(\mathbf{r}_y - \mathbf{r}_i) \cdot (\mathbf{e}_z \times \mathbf{e}_x)$. Whenever this dot product is **positive** (equivalently $(\mathbf{r}_y - \mathbf{r}_i)\cdot[(\mathbf{r}_x-\mathbf{r}_i)\times(\mathbf{r}_z-\mathbf{r}_i)] < 0$), OpenMM reflects the local $y$-axis: $\mathbf{e}_y \leftarrow -\mathbf{e}_y$ ($\det\mathbf{R}_i = -1$). Because $\mathbf{Q}_i^{\text{lab}} = \mathbf{R}_i \mathbf{Q}_i^{\text{local}} \mathbf{R}_i^T$ automatically flips the signs of $Q_{xy}^{\text{local}}$ and $Q_{yz}^{\text{local}}$ under $\mathbf{e}_y \to -\mathbf{e}_y$, this single improper orthogonal matrix handles chiral dipoles and quadrupoles identically.
2. **`Bisector`:**
   $$\mathbf{e}_z = \operatorname{unit}(\hat{\mathbf{u}}_z + \hat{\mathbf{u}}_x), \qquad \mathbf{e}_x = \operatorname{unit}\!\big(\hat{\mathbf{u}}_x - (\hat{\mathbf{u}}_x \cdot \mathbf{e}_z)\mathbf{e}_z\big), \qquad \mathbf{e}_y = \mathbf{e}_z \times \mathbf{e}_x.$$
   *(Always right-handed in OpenMM; `y_atom` is not used for chirality.)*
3. **`ZBisect`:**
   $$\mathbf{e}_z = \hat{\mathbf{u}}_z, \qquad \mathbf{e}_x = \operatorname{unit}\!\big((\hat{\mathbf{u}}_x + \hat{\mathbf{u}}_y) - [(\hat{\mathbf{u}}_x + \hat{\mathbf{u}}_y)\cdot\mathbf{e}_z]\mathbf{e}_z\big), \qquad \mathbf{e}_y = \mathbf{e}_z \times \mathbf{e}_x.$$
4. **`ThreeFold`:**
   $$\mathbf{e}_z = \operatorname{unit}(\hat{\mathbf{u}}_z + \hat{\mathbf{u}}_x + \hat{\mathbf{u}}_y), \qquad \mathbf{e}_x = \operatorname{unit}\!\big(\hat{\mathbf{u}}_x - (\hat{\mathbf{u}}_x \cdot \mathbf{e}_z)\mathbf{e}_z\big), \qquad \mathbf{e}_y = \mathbf{e}_z \times \mathbf{e}_x.$$
   *(Note: OpenMM orthogonalizes $\hat{\mathbf{u}}_x$, not $\hat{\mathbf{u}}_z$, to define $\mathbf{e}_x$.)*
5. **`ZOnly`:** $\mathbf{e}_z = \hat{\mathbf{u}}_z$, with arbitrary orthonormal $(\mathbf{e}_x, \mathbf{e}_y)$ (valid for axially symmetric multipoles).
6. **`NoAxisType`:** $\mathbf{R}_i = \mathbf{I}$ (monatomic ions).

On the first evaluated frame of every run, `amoeba_backend.py` automatically verifies $\max_i \|\mathbf{R}_i \boldsymbol{\mu}_i^{\text{local}} - \boldsymbol{\mu}_i^{\text{OpenMM, lab}}\| < 10^{-4}\;e\cdot\text{nm}$ (typically $\sim 10^{-7}\;e\cdot\text{nm}$ for float32 DCD trajectories and $< 10^{-15}$ in double precision).

---

### Step 6: Self-Consistent Induced Dipoles & Why GPU Acceleration Matters

Unlike permanent multipoles (which depend only on local bonded geometry), the induced dipoles $\boldsymbol{\mu}_i^{\text{ind}}$ solve a coupled $3N$-dimensional linear system across the entire periodic box via Particle Mesh Ewald (PME):

$$\boldsymbol{\mu}_i^{\text{ind}} = \alpha_i \left(\, \mathbf{E}_i^{\text{perm}} + \sum_{j \neq i} \mathbf{T}_{ij}^{\text{Thole}}\,\boldsymbol{\mu}_j^{\text{ind}} \,\right)$$

where $\alpha_i$ is the isotropic atomic polarizability, $\mathbf{E}_i^{\text{perm}}$ is the electric field at site $i$ due to all permanent monopoles, dipoles, and quadrupoles (with AMOEBA's polarization-group masking rules), and $\mathbf{T}_{ij}^{\text{Thole}}$ is the Thole-damped dipole–dipole interaction tensor. OpenMM supports three solvers (selectable via `-amoeba-polarization` or inherited automatically from `-amoeba-system`):

* **`mutual` (default):** Full iterative self-consistent field (SCF) convergence to `-amoeba-mutual-eps` (default $10^{-5}$ D). Canonical AMOEBA physics.
* **`extrapolated`:** Perturbation-theory OPT-3 extrapolation (Simmonett et al., *J. Chem. Phys.* 2016) — non-iterative, ~1.5–2× faster, and exact for trajectories simulated with OpenMM's `extrapolated` polarization.
* **`direct`:** First-order approximation $\boldsymbol{\mu}_i^{\text{ind}} = \alpha_i \mathbf{E}_i^{\text{perm}}$ (neglects mutual dipole–dipole coupling).

#### Practical Implementation Optimizations in `amoeba_backend.py`

1. **Force stripping:** After constructing or deserializing the OpenMM `System`, all forces except `AmoebaMultipoleForce` (bonds, angles, torsions, vdW, barostats, restraints) are removed from the postprocessing `Context`, minimizing GPU memory and compilation overhead.
2. **Full-system SCF before `-group` selection:** When a user computes a component breakdown such as `-group "resname POPE"` or `-group "resname HOH"`, OpenMM *always* evaluates $\boldsymbol{\mu}_i^{\text{ind}}$ on **all $N$ atoms** in the full periodic box, and only then slices `atoms.indices` during histogram binning. Solving polarization on an isolated lipid-only or water-only subset would yield an unphysical vacuum dielectric response.
3. **GPU strongly recommended:** Because each frame requires a full 3D AMOEBA multipole PME solve:
   * **CUDA GPU** (e.g., Quadro RTX 5000): `~120 ms/frame` for ~30k atoms (`~8 frames/s`); `~250–400 ms/frame` for ~170k-atom double-membrane CompEL systems.
   * **CPU / Reference:** `20–200×` slower (seconds to minutes per frame on large membrane systems).
   * Consequently, `-platform auto` prefers `CUDA` → `OpenCL` → `CPU` and emits an explicit warning with measured per-frame timing/ETA on CPU fallback; `-require-gpu` fails fast if no GPU is available; and `-no-induced` offers a fast pure-NumPy CPU preview of permanent multipoles ($\Phi_q + \Phi_{\text{perm}} + \Phi_{\text{quad}}$).

---

## 3. Subtle Physical & Numerical Considerations

### 3.1 Macroscopic Poisson Potential vs. Cavity / Test-Charge Potential

The potential $\Phi_{\text{tot}}(z)$ computed by Poisson integration is the **macroscopic Maxwell / Poisson potential** (averaged over all space, including the interiors of molecules — the same definition used by `gmx potential` and Gurtovenko & Vattulainen 2009). Two physical subtleties are worth keeping in mind when interpreting membrane dipole potentials (Wilson, Pohorille & Pratt, *J. Chem. Phys.* 1988; Harder & Roux, *J. Chem. Phys.* 2008):

1. **Atomic spherical trace ($\operatorname{Tr}\mathbf{M}$):** In quantum mechanics, electron clouds possess a nonzero spherical second moment $\operatorname{Tr}\mathbf{M} = \int \rho(\mathbf{u})\,u^2\,d^3u$, which produces a large negative offset ($\sim -3\text{ to }-4\text{ V}$) inside bulk liquid water relative to vacuum (the Bethe potential). Because AMOEBA (like all classical point-charge and point-multipole force fields) assigns **traceless** atomic quadrupoles, only the *molecular* trace arising from finite interatomic bond lengths (already included in $\Phi_q + \Phi_{\text{perm}} + \Phi_{\text{ind}}$) and the *anisotropic* atomic traceless quadrupole $\Phi_{\text{quad}}$ appear. Thus AMOEBA potentials are directly comparable to classical MD potentials (`potential.py` on CHARMM/Drude/ECC), whereas quantum Bethe potentials differ by the atomic core trace.
2. **Electrochemical / cavity potential:** A finite-size ion inside a pore or bilayer excludes solvent from its first solvation shell and therefore experiences the *cavity* potential rather than the unconstrained spatial average. For **bulk-to-bulk transmembrane voltages** ($\Delta V = \Phi_A - \Phi_B$ in CompEL) and **applied-field linear drops**, both definitions agree identically because the two bulk compartments have identical local solvent structure.

### 3.2 Triclinic & Hexagonal Boxes ($\gamma = 120^\circ$)

In hexagonal membrane setups (such as gramicidin A in DMPC/POPC with $\gamma = 120^\circ$), the cross-sectional area is $A_{xy} = a b \sin(120^\circ) = \frac{\sqrt{3}}{2}ab$, **not** $ab$. Both non-AMOEBA and AMOEBA paths in `potential.py` use the exact triclinic cell volume:

$$V_{\text{box}} = a b c \sqrt{1 - \cos^2\alpha - \cos^2\beta - \cos^2\gamma + 2\cos\alpha\cos\beta\cos\gamma}, \qquad V_{\text{slice}} = \frac{V_{\text{box}}}{N_{\text{slices}}}$$

avoiding the $1/\sin(120^\circ) = 1.155\times$ systematic error on hexagonal boxes. In addition, angles within $10^{-3}\text{ deg}$ of $90^\circ$ are snapped to exact zero off-diagonal box vector components so OpenMM CUDA treats orthorhombic boxes cleanly without rejecting floating-point $\cos(\pi/2) \approx 6.1 \times 10^{-17}$ shear artifacts.

### 3.3 Periodic Circular Centering (`-center`)

When a lipid bilayer drifts across the periodic box boundary ($z = 0 / L_z$), naive linear averaging of wrapped coordinates places the center of mass in the middle of the water phase instead of the bilayer core. `potential.py` computes the mass-weighted circular mean:

$$\theta_i = \frac{2\pi (z_i \bmod L_z)}{L_z}, \qquad z_{\text{COM}} = \frac{L_z}{2\pi}\left[\operatorname{atan2}\!\left(\sum_i w_i \sin\theta_i,\; \sum_i w_i \cos\theta_i\right) \bmod 2\pi\right].$$

> **Practical tip for thin single-bilayer boxes:** Always center on the **whole lipid residue** (e.g., `-center-group "resname POPE"`) or hydrophobic tail carbons rather than phosphate `P` atoms alone. In a thin box where the headgroup-to-headgroup thickness $D_{\text{PP}} > L_z/2$, two `P` planes separated by $> \pi$ radians have a circular mean pointing into the water slab rather than the bilayer core, whereas whole-lipid mass weighting peaks solidly in the membrane center.

### 3.4 Cloud-In-Cell (CIC) Dipole-Conserving Binning vs. Nearest-Bin Histogramming *(General Improvement for All Force Fields)*

Although this artifact was uncovered while validating 2D AMOEBA channel potential maps, **it affects every point-charge electrostatic potential calculation** — including standard GROMACS fixed-charge, ECC, and CHARMM/Drude simulations, not just AMOEBA.

In standard nearest-grid-point (NGP) histogramming (`k = floor(z / dz)`), placing an atom of charge $q_i$ at the center $(k + 0.5)\Delta z$ of its bin shifts its effective coordinate by $\delta z_i = (k + 0.5)\Delta z - z_i \in [-\tfrac{1}{2}\Delta z, +\tfrac{1}{2}\Delta z]$. While this preserves total charge ($\sum_i q_i$), it introduces a systematic **first-moment (dipole) error**:

$$\Delta \mu = \sum_i q_i\,\delta z_i \quad \Longrightarrow \quad \Delta V_{\text{NGP bias}} \sim \frac{\Delta \mu}{A\,\varepsilon_0}.$$

While Fourier-space integration eliminates the *box-boundary splitting* slice artifact of `gmx potential`, NGP histogramming still leaves this *sub-bin dipole-shift* bias whenever charges are pinned near fixed coordinates in the centered frame — most visibly on **centered asymmetric membrane proteins**, **double-membrane CompEL systems**, and **2D maps (`-2Dmap`)**, where grid spacings are necessarily coarser ($\Delta z \approx 1\text{–}3\;\text{Å}$). In AMOEBA this error is especially striking because $\Delta V_{\text{NGP bias}}$ contaminates only the monopole contribution $\Phi_q$ while leaving the explicit dipole integrals $\Phi_{\text{perm}}, \Phi_{\text{ind}}$ exact, breaking the delicate cancellation between $\Phi_q$ and $\Phi_{\text{ind}}$.

In Fourier mode (both 1D and 2D, for **all** force fields: GROMACS, Drude, and AMOEBA), `potential.py` eliminates this artifact via **periodic Cloud-In-Cell (CIC) linear assignment**:

$$u_i = \frac{z_i}{\Delta z} - \frac{1}{2}, \qquad k_0 = \lfloor u_i \rfloor, \qquad f_i = u_i - k_0 \in [0, 1)$$

assigning weight $(1 - f_i) q_i$ to bin $k_0 \bmod N$ and weight $f_i q_i$ to bin $(k_0 + 1) \bmod N$ (and analogously bilinear weights across the four surrounding grid centers in 2D). Because:

$$(1 - f_i)(k_0 + \tfrac{1}{2})\Delta z + f_i(k_0 + \tfrac{3}{2})\Delta z = (k_0 + f_i + \tfrac{1}{2})\Delta z = z_i$$

identically, **both total charge (0th moment) and dipole moment (1st moment) are conserved to machine precision at any slice count**, making bulk voltage drops invariant to `-sl` across an order of magnitude of grid resolutions:

| Grid Resolution on MthK/DOPC CompEL (`Lz = 22.9 nm`) | NGP Floor Binning $\Delta V_{\text{mono}}$ | **CIC Linear Binning $\Delta V_{\text{mono}}$** | NGP Bias |
| :--- | :---: | :---: | :---: |
| `nb = 50` ($\Delta z = 4.57\;\text{Å}$) | `+1,084.4 mV` | **`+706.5 mV`** | `+378 mV` |
| `nb = 100` ($\Delta z = 2.29\;\text{Å}$) | `+895.9 mV` | **`+706.3 mV`** | `+190 mV` |
| `nb = 200` ($\Delta z = 1.14\;\text{Å}$) | `+757.9 mV` | **`+709.2 mV`** | `+49 mV` |
| `nb = 500` ($\Delta z = 0.46\;\text{Å}$) | `+728.3 mV` | **`+707.9 mV`** | `+20 mV` |

In addition, 2D bilinear CIC satisfies $\sum_{i_1} \rho^{\text{2D}}_{\text{CIC}}(i_1, i_2) \equiv \rho^{\text{1D}}_{\text{CIC}}(i_2)$ to machine precision, guaranteeing exact agreement between laterally averaged 2D maps and 1D profiles while producing smoother 2D maps with negligible computational overhead. Because this improvement applies directly to point-charge density assignment, it is equally beneficial for non-AMOEBA workflows (`main` branch).

*(In `-classical` mode, NGP histogramming is retained intentionally to reproduce legacy `gmx potential` behavior.)*

---

## 4. Comparing AMOEBA vs. Non-AMOEBA Force Fields Side-by-Side

Because `potential.py` routes GROMACS (fixed-charge / ECC), CHARMM / OpenMM Drude (`.psf`), and OpenMM AMOEBA (`.pdb`/`.cif` + XML) through the **exact same 1D and 2D Fourier Poisson solvers, centering, symmetrization, slice geometry, and `.xvg`/`.dat` writers**, comparing force fields uses nearly identical commands:

```bash
# 1. Fixed-charge / ECC (GROMACS)
python potential.py -s topol.tpr -f traj.xtc -center -symm \
    -center-group "resname POPE" -sl 200 -o pot_ecc.xvg

# 2. Polarizable Drude (CHARMM/OpenMM PSF + DCD)
python potential.py -s system.psf -f traj.dcd -center -symm \
    -center-group "resname POPE" -sl 200 -o pot_drude.xvg

# 3. Polarizable AMOEBA (OpenMM PDB/CIF + XML, GPU recommended)
python potential.py -s system.pdb -f traj.dcd \
    -amoeba-ff amoeba2018_water03.xml pope_amoeba.xml \
    -amoeba-bonds pope_bonds.xml \
    -center -symm -center-group "resname POPE" -sl 200 \
    -o pot_amoeba.xvg -od pot_amoeba_components.xvg
```

All three produce directly superimposable `Potential (V)` vs `Z (nm)` `.xvg` profiles (and gnuplot-ready 2D maps with `-2Dmap XZ`), while `pot_amoeba_components.xvg` additionally resolves the AMOEBA profile into `[Total, Monopole, Permanent dipole, Induced dipole, Quadrupole]`.
