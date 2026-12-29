# Numerical methods and verification scope

This document describes the calculations supporting *On transient heat conduction in exponentially graded plates*. The documentation baseline is the manuscript revision `cas-sc-template_methods_final.tex` and the archived finite-volume and Figure 2 verification scripts and JSON results prepared on 28 December 2026. The archived checks were reconstructed and executed for that revision; they are not recovered historical implementations.

The purpose of the package is to reproduce the numerical results and make the assumptions and accuracy claims auditable. The exact spectral representation, its numerical evaluation, temporal approximation, spatial verification and plotting procedure have different error controls. The sections below keep those controls explicit.

After installing the dependencies described in the [README](../README.md), run `python reproduce.py --output-dir output --check` from the repository root. The combined reports are `output/verification_report.md` and `output/verification_report.json`. The `--check` option makes a failed verification result a failed command, so the final report should be read together with the exit status.

## 1. Physical models and units

The conductivity is

$$
k(x)=k_0\exp(\lambda x),\qquad C=\rho c,\qquad a=k/C.
$$

The initially uniform plate has prescribed temperatures at the left and right edges and insulated horizontal edges. The one-dimensional solution extended uniformly in the transverse coordinate satisfies the full plate problem; uniqueness follows from the energy identity in the manuscript.

Use

$$
\xi=x/L,\qquad \tau=a_0t/L^2,\qquad
\theta=(T-T_0)/(T_1-T_0),\qquad \Lambda=\lambda L,
$$

and set $p(\xi)=\exp(\Lambda\xi)$ and $m(\xi)=C(L\xi)/C_0$. Both models satisfy

$$
m\theta_\tau=(p\theta_\xi)_\xi,\qquad
\theta(0,\tau)=0,\quad\theta(1,\tau)=1,\quad
\theta(\xi,0)=0\quad(0<\xi<1).
$$

| Model | Storage coefficient | Diffusivity |
| --- | --- | --- |
| Constant volumetric heat capacity | $m=1$, $C=C_0$ | $a(x)=a_0\exp(\lambda x)$ |
| Constant diffusivity | $m=p$, $C(x)=C_0\exp(\lambda x)$ | $a(x)=a_0$ |

The two models share the steady profile

$$
S(\xi)=\frac{1-\exp(-\Lambda\xi)}{1-\exp(-\Lambda)}
\quad(\Lambda\ne0),\qquad S(\xi)=\xi\quad(\Lambda=0).
$$

They generally have different transient temperatures. The benchmark parameters are:

| Quantity | Value |
| --- | --- |
| Plate width $L$ | $0.04\,\mathrm{m}=4\,\mathrm{cm}$ |
| Conductivity at the cold edge $k_0$ | $17\,\mathrm{W\,m^{-1}\,K^{-1}}$ |
| Diffusivity at the cold edge $a_0$ | $1.7\times10^{-5}\,\mathrm{m^2\,s^{-1}}=0.17\,\mathrm{cm^2\,s^{-1}}$ |
| Capacity scale $C_0=k_0/a_0$ | $10^6\,\mathrm{J\,m^{-3}\,K^{-1}}$ |
| Table 1 gradation | $\lambda=0.5\,\mathrm{cm^{-1}}$, $\Lambda=2$ |
| Table 1 observation point | $x=1\,\mathrm{cm}$, $\xi=1/4$ |
| Physical time step | $\Delta t=1\,\mathrm{s}$ |
| Dimensionless time step | $h=a_0\Delta t/L^2=17/1600$ |
| Table 1 sampling times | $t=10,20,30,40,50,60\,\mathrm{s}$ |

The one-second step is adopted from the homogeneous-plate calculation reported by Wang et al. The comparison applies that step to the continuous spatial operator. Agreement with Wang's rounded temperatures is evidence of consistency with a temporal-error explanation; it does not separately identify the spatial error of Wang's implementation.

## 2. Spectral representation and coefficients

For each spectral parameter $\mu$, solve the initial-value normalisation

$$
-(pX_\xi)_\xi=\mu mX,\qquad X(0,\mu)=0,\qquad X_\xi(0,\mu)=1.
$$

Define $D(\mu)=X(1,\mu)$. Its positive zeros $\mu_n$ are the Dirichlet eigenvalues. With $X_n(\xi)=X(\xi,\mu_n)$, the temperature is

$$
\theta(\xi,\tau)=S(\xi)+\sum_{n=1}^{\infty}c_nX_n(\xi)e^{-\mu_n\tau}.
$$

For the prescribed initial temperature and steady-state lifting used here, integration by parts and Green's identity give

$$
-\mu_n\int_0^1mSX_n\,\mathrm{d}\xi=p(1)X_n'(1),
$$

$$
\int_0^1mX_n^2\,\mathrm{d}\xi=p(1)X_n'(1)D'(\mu_n).
$$

Consequently,

$$
c_n=\frac{1}{\mu_nD'(\mu_n)}.
$$

Here $D'$ is the derivative with respect to $\mu$; $X_n'(1)$ is a spatial derivative. This coefficient identity removes the projection and normalisation quadratures. It uses the stated eigenfunction normalisation and the initial value $-S$ for the lifted field. A different initial field requires its corresponding projection coefficients.

The series represents the solution for positive time. At the initially heated endpoint, the step in boundary temperature prevents uniform convergence to the initial temperature on the closed interval as time tends to zero.

### 2.1 Constant capacity

For $m=1$ and $\Lambda\ne0$, set

$$
r=e^{-\Lambda\xi/2},\qquad r_1=e^{-\Lambda/2},\qquad
\beta=\frac{2\sqrt{\mu}}{|\Lambda|}.
$$

The normalised solution is

$$
X(\xi,\mu)=\frac{\pi r}{\Lambda}
\left[J_1(\beta r)Y_1(\beta)-Y_1(\beta r)J_1(\beta)\right].
$$

For an explicit derivative, define

$$
F(\beta)=J_1(\beta r_1)Y_1(\beta)-Y_1(\beta r_1)J_1(\beta).
$$

Then

$$
D'(\mu)=\frac{\pi r_1}{\Lambda}\frac{\beta}{2\mu}F'(\beta),
$$

where

$$
\begin{aligned}
F'(\beta)={}&r_1J_1'(\beta r_1)Y_1(\beta)
+J_1(\beta r_1)Y_1'(\beta)\\
&-r_1Y_1'(\beta r_1)J_1(\beta)
-Y_1(\beta r_1)J_1'(\beta),
\end{aligned}
$$

and $B_1'(z)=B_0(z)-B_1(z)/z$ for $B=J,Y$. The factor $\mathrm{d}\beta/\mathrm{d}\mu=\beta/(2\mu)$ is essential. The denominator $\Lambda$ in $X$ retains its sign even though $\beta$ contains $|\Lambda|$.

For numerical evaluation, the same modal product can be written as

$$
c_nX_n(\xi)=
\frac{2r\,[J_1(\beta_nr)Y_1(\beta_n)-Y_1(\beta_nr)J_1(\beta_n)]}
{r_1\beta_nF'(\beta_n)}.
$$

This is the form used by the archived double-precision Figure 2 calculation.

### 2.2 Constant diffusivity and the homogeneous limit

For $m=p$,

$$
\mu_n=n^2\pi^2+\Lambda^2/4,
$$

$$
c_nX_n(\xi)=\frac{2(-1)^nn\pi}{\mu_n}
e^{\Lambda(1-\xi)/2}\sin(n\pi\xi).
$$

At $\Lambda=0$, both models use the homogeneous limit, with $\mu_n=n^2\pi^2$, $S=\xi$ and $c_nX_n=2(-1)^n\sin(n\pi\xi)/(n\pi)$. The Bessel formula containing $1/\Lambda$ is not evaluated at zero gradation.

## 3. Eigenvalue brackets and spectral truncation

For constant capacity, let

$$
\ell=|1-e^{-\Lambda/2}|,\qquad
p_-=\min(1,e^\Lambda),\qquad p_+=\max(1,e^\Lambda).
$$

The transformed Sturm-Liouville problem gives

$$
\left(\frac{n\pi}{\ell}\right)^2+\frac{3p_-}{4}
<\frac{4\mu_n}{\Lambda^2}<
\left(\frac{n\pi}{\ell}\right)^2+\frac{3p_+}{4}.
$$

These bounds supply root brackets in $\beta$. The sufficient disjointness condition used in the manuscript is $\ell^2(p_+-p_-)<4\pi^2$, which holds for its studied range. The Table 1 implementation uses Brent-Dekker rootfinding within these brackets, with 40 decimal digits in `mpmath`. The derivative $D'$ used in the coefficients is evaluated analytically; Brent-Dekker itself does not require it. The archived finite-volume reference and Figure 2 scripts use SciPy's Brent implementation in double precision.

At $\tau=jh$, with $z_n=h\mu_n$, the truncated propagated solution is

$$
\theta_{R,N}^j=S+\sum_{n=1}^{N}c_nX_nR(z_n)^j.
$$

The manuscript's uniform modal-tail bound is

$$
\|\theta_R^j-\theta_{R,N}^j\|_\infty
\le\frac{K}{\sqrt h}\sup_{z\ge z_{N+1}}\sqrt z\,R(z)^j,
\qquad
K^2=\frac{1}{4p_-}\int_0^1mS^2\,\mathrm{d}\xi.
$$

For backward Euler the supremum occurs at
$\max\{z_{N+1},1/(2j-1)\}$; for the exponential propagator it occurs at
$\max\{z_{N+1},1/(2j)\}$. For Padé $[2/3]$, the inequality
$0<R_{[2/3]}(z)<3/z$ gives the conservative upper bound
$\sqrt{z_{N+1}}(3/z_{N+1})^j$ for $j\ge1$.

Table 1 uses 40 decimal digits of working precision and selects the smallest retained mode count whose stated tail bound is at most $10^{-18}$. The maximum counts across the six sample times are 18 for backward Euler, 32 for Padé $[2/3]$ and 4 for exact time propagation. The reports retain the selected count, the accepted bound and the preceding bound so that this selection can be checked.

The $10^{-18}$ criterion bounds the omitted spectral tail in the mathematical representation. It does not include rootfinding error, arithmetic round-off or output rounding. Forty working digits therefore do not constitute a certificate of forty correct decimal places in each reported temperature.

## 4. Time propagation and Table 1

The three scalar factors are

$$
R_{[0/1]}(z)=\frac{1}{1+z},\qquad
R_{[2/3]}(z)=\frac{60-24z+3z^2}{60+36z+9z^2+z^3},\qquad
R_{\exp}(z)=e^{-z}.
$$

They act on the modes of the lifted temperature. Keeping the continuous spatial operator makes their comparison a temporal-discretisation experiment. The first factor is backward Euler. Padé $[2/3]$ has fifth-order accuracy for each fixed mode; the heated-edge step and the higher modes still matter at early times.

Table 1 temperatures are rounded to four decimal places. Percentage errors are calculated from the unrounded values,

$$
E=100\frac{|\theta_R-\theta_{\mathrm{exact}}|}{\theta_{\mathrm{exact}}},
$$

and then rounded to three significant figures. Recomputing errors from the four-decimal table entries would discard the differences being measured. The generated `table1_full_precision.csv` and `table1.json` preserve the working-precision results; `table1.tex` contains the presentation values.

At ten seconds, the constant-capacity exact temperature is approximately $0.4093328273$, backward Euler gives approximately $0.3914629742$, and the corresponding exact constant-diffusivity temperature rounds to $0.1913$. The backward-Euler temperatures match all six temperatures reported by Wang to four decimal places. The Sladek column retains its provenance as graphical readings reported by Wang; it is not a newly executed LBIEM calculation.

## 5. Independent finite-volume comparison

The archived verification uses constant capacity, $\Lambda=2$, $\xi=1/4$ and the same three time propagators. It independently discretises the spatial operator with $N=8192$ uniform intervals, nodes $\xi_i=i/N$ and prescribed endpoint temperatures. There are 8191 interior unknowns.

For $\Delta\xi=1/N$, set

$$
p_{i+1/2}=\exp[\Lambda(i+1/2)\Delta\xi].
$$

Centred two-point face fluxes produce the symmetric positive tridiagonal matrix

$$
(A_h)_{ii}=\frac{p_{i-1/2}+p_{i+1/2}}{\Delta\xi^2},\qquad
(A_h)_{i,i+1}=-\frac{p_{i+1/2}}{\Delta\xi^2}.
$$

The discrete steady profile is obtained from cumulative face resistances,

$$
S_i^h=\frac{\sum_{f<i}1/p_f}{\sum_{f=0}^{N-1}1/p_f}.
$$

After subtracting this discrete steady state, project the lifted initial vector $-S^h$ onto the 64 lowest matrix eigenmodes and apply the three scalar factors. The code diagonalises $\Delta\xi^2A_h$ using `scipy.linalg.eigh_tridiagonal` with LAPACK `stebz`. Extended-precision accumulation is used for the face resistances; the matrix eigenpairs and the temperature comparison remain double precision.

The first omitted matrix eigenvalue has the lower bound

$$
\underline\mu_{65}=4p_{\min,\mathrm{faces}}N^2
\sin^2\left(\frac{65\pi}{2N}\right).
$$

Orthogonality and the Euclidean norm of $S^h$ give a discarded-matrix-mode bound. The JSON output records its logarithm for each propagator at the earliest sample, ten seconds. That bound concerns matrix-mode truncation; it does not bound spatial discretisation, eigensolver error or round-off.

The archived run compared 18 temperatures with a separate continuous Bessel calculation: all agreed when rounded to eight decimal places, and the largest absolute difference was approximately $1.62079\times10^{-9}$, below the manuscript's stated $1.7\times10^{-9}$. This supports the sampled temperatures. The much smaller percentage errors for Padé $[2/3]$ rely on the separate high-precision spectral calculation and its truncation control.

## 6. Figure 2: amplification factors and estimated maximum errors

Panel (a) evaluates the three scalar factors. Both Padé factors exceed $e^{-z}$ for positive $z$. Padé $[2/3]$ is closer to the exponential for $0<z<15$, and backward Euler is closer for $z>15$; the factors coincide at $z=15$. This modal comparison alone does not order the full spatial errors at every time.

Panel (b) evaluates the signed modal difference directly,

$$
e_R^j(\xi)=\sum_{n=1}^{1024}c_nX_n(\xi)
\left[R(h\mu_n)^j-e^{-jh\mu_n}\right],
$$

at all 60 one-second steps. The maximum procedure is:

1. Evaluate $|e_R^j|$ on 1001 uniformly spaced points in $[0,1]$.
2. Identify every interior grid point whose value is at least that of its two neighbours.
3. Refine each candidate by bounded scalar optimisation between those neighbouring grid points.
4. Retain the largest value from the grid and the refined candidates.

Spatial Bessel factors, roots and sums use double precision. For the first 32 modes, the time-factor differences are evaluated with 60 decimal digits to reduce cancellation, then converted to double precision for the sum. This step retains the double-precision roots; it does not convert the entire calculation into a 60-digit spatial evaluation.

Calculations with 512, 1024 and 2048 modes are compared at one, ten and sixty seconds. Doubling from 1024 to 2048 preserves the maxima to the three significant figures claimed in the manuscript. The spatial search estimates the global maximum; grid candidate selection and local optimisation do not provide a certified continuous supremum.

Useful archived checks for Padé $[2/3]$ are:

| Time | Estimated maximum absolute error | Approximate location |
| --- | --- | --- |
| $1\,\mathrm{s}$ | $3.8575344\times10^{-2}$ | $\xi=0.9359174$ |
| $10\,\mathrm{s}$ | $3.8887519\times10^{-8}$ | $\xi=0.5228327$ |
| $60\,\mathrm{s}$ | $1.5006349\times10^{-13}$ | $\xi=0.3355716$ |

At seventeen seconds, a separate calculation recomputes 20 roots, spatial factors and Padé differences with 60 digits at the location found by the maximum search. It gives approximately

$$
7.52353051425531\times10^{-9}.
$$

The plot datum therefore rounds to **`7.523531e-9`** at seven significant figures. The recorded Padé modal-tail bound for this value check is approximately $4.01\times10^{-26}$. The check resolves the output rounding at that point; its location still comes from the numerical maximum search.

## 7. Figure 3: heat storage and gradation direction

Panel (a) evaluates the exact-time series for both storage models at $t=10\,\mathrm{s}$ and $\Lambda=2$, together with their common steady profile. At $\xi=1/4$, the temperatures round to $0.4093$ and $0.1913$. The corresponding fractions of the local steady rise are $89.95\%$ and $42.04\%$.

The implementation uses 128 modes, 101 positions and 81 gradation values
from $-2$ to $2$, with spacing $0.05$. The spectra and sums use double
precision. At zero gradation the exact homogeneous Fourier representation is
used. For optional calls with non-zero $|\Lambda|<0.01$, the same Bessel
cross-product is evaluated by its large-argument expansion to avoid loss of
precision in the phase difference. This branch is outside the non-zero
gradation samples of the figure; it does not change the plotted formulation.

For panel (b), define $t_{90}$ as the first positive dimensional time satisfying

$$
\theta(1/4,a_0t_{90}/L^2;\Lambda)=0.9S(1/4;\Lambda).
$$

The threshold uses each gradation's own steady temperature. $L$, $k_0$ and $a_0$ remain fixed at the cold edge throughout the gradation sweep. The time conversion remains $t=\tau L^2/a_0$.

For constant diffusivity, changing $\Lambda$ to $-\Lambda$ preserves every eigenvalue and multiplies the steady profile and each modal product by the same factor $e^{-\Lambda(1-\xi)}$. Hence

$$
\frac{\theta(\xi,\tau;-\Lambda)}{S(\xi;-\Lambda)}
=\frac{\theta(\xi,\tau;\Lambda)}{S(\xi;\Lambda)}
\qquad(0<\xi<1,\ \tau>0).
$$

The resulting $t_{90}$ is even in $\Lambda$, with $t_{90}(\pm2)=25.50\,\mathrm{s}$ to two decimals. For constant capacity, the corresponding values are $10.02\,\mathrm{s}$ at $\Lambda=2$ and $78.66\,\mathrm{s}$ at $\Lambda=-2$, a ratio of $7.85$ to three significant figures. At zero gradation, the two models coincide.

## 8. Reading the verification evidence

| Evidence | What it establishes | Scope limit |
| --- | --- | --- |
| Exact modal coefficient identity | Projection coefficients for the stated lifted problem without numerical projection quadrature | Depends on the stated boundary data, initial field and eigenfunction normalisation |
| Table 1 tail bound with 40 working digits | Control of the omitted continuous spectral modes at the selected times | Excludes rootfinding error, arithmetic round-off and printed-value rounding |
| Finite-volume comparison | Independent spatial check of the 18 sampled temperatures | Does not resolve the smallest high-precision Padé errors |
| Finite-volume matrix-tail bound | Control of discarded matrix modes | Excludes spatial discretisation, eigensolver error and round-off |
| Figure 2 mode doubling | Stability of the reported maximum estimates at three selected times | Does not certify the continuous global maximum or every retained output digit |
| Seventeen-second 60-digit value check | Resolves the rounding of the stored Figure 2 datum at the estimated maximiser | Does not independently certify the maximiser |
| Constant-diffusivity sign identity | Exact invariance of the fraction of the local steady rise under $\Lambda\mapsto-\Lambda$ | Uses the specified model, fixed cold-edge properties and interior points |

