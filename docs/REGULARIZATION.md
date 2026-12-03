# ER-Decon II: formula, solver and parameters

This document summarizes deconvolution formulas, including the regularization and penalty functions, used in ER-Decon II. They have been mostly described in Arigovindan et al. (2013) and its supplementary information. Some details that were not described in the original paper are reconstructed from the ER-Decon II source code, which was finalized after the original publication.

ER-Decon II in this release, `core2_decon`, is a standalone program and compiles on Linux (tested on Ubuntu and conda-forge) and macOS. The original source code of ER-Decon II was part of UCSF Priism and relied on its library. Because UCSF Priism is no longer available or maintained, the original ER-Decon II source code could no longer be compiled. This release removes all library dependence on UCSF Priism. In our tests, the deconvolution results produced by this release are either bit-identical to the results produced by the original ER-Decon II binaries or differ by only 1–2 units in the last place (ULPs) in float32 representation.

If you use `core2_decon`, please cite Arigovindan et al. (2013) (see [README](../README.md#citation)). If you use it through [AR-Decon](https://github.com/yifancheng-ucsf/AR-Decon), please also cite the AR-Decon paper (Li et al., 2026), which defines the Optical Transfer Function (OTF) derived from cryo-EM reconstructions and additional parameters that AR-Decon uses.

## 1. Data

Before deconvolution, the measured volume $m$ is background-subtracted and normalized:

$$
f = \frac{m - b}{s}.
$$

Here, $b$ is the minimum intensity of a smoothed copy of the volume (`-sub`, `-lamsmooth`), and $s$ is the intensity exceeded by a fraction `-cuth` of the voxels.

## 2. The formulation used in ER-Decon II

ER-Decon II seeks a restored volume $g$ that minimizes the following cost function. Here, $\mathbf r$ is a voxel position, $h$ is the 3D point spread function, and $\ast$ denotes convolution.

$$
\Phi(g) = \sum_{\mathbf r}\big[(h \ast g)(\mathbf r) - f(\mathbf r)\big]^2 + \frac{\lambda}{\alpha}\sum_{\mathbf r}\log\big(1 + \alpha\,E^2(\mathbf r)\big) + \lambda\lambda_+\sum_{\mathbf r}\min\big(g(\mathbf r),0\big)^2
$$

The three terms are the data fidelity (deconvolution), the smoothness (entropy-type) regularizer and the positivity penalty, with

$$
E^2 = \lambda_I\,g^2 + (D_{xx}g)^2 + (D_{yy}g)^2 + \delta^4 (D_{zz}g)^2 + 2\big[(D_{xy}g)^2 + \delta^2 (D_{yz}g)^2 + \delta^2 (D_{xz}g)^2\big].
$$

- $D_{xx}g(\mathbf r) = g(\mathbf r-\mathbf e_x) - 2g(\mathbf r) + g(\mathbf r+\mathbf e_x)$ (likewise $D_{yy}$, $D_{zz}$), and $D_{xy}g(\mathbf r) = g(\mathbf r) - g(\mathbf r-\mathbf e_x) - g(\mathbf r-\mathbf e_y) + g(\mathbf r-\mathbf e_x-\mathbf e_y)$ (likewise $D_{yz}$, $D_{xz}$), with periodic boundaries.
- The derivative part of $E^2$ is the squared norm of the Hessian. The mixed terms have weight 2 because each appears twice in the symmetric matrix.
- $\delta$ = lateral / axial voxel size, from the file header.

The solution is the $g$ that satisfies the stationarity condition $\tfrac12\nabla\Phi(g) = 0$:

$$
h^{\top}\ast(h \ast g - f) + \lambda\Big[\lambda_I\,W g + \sum_{i=1}^{6} L_i^{\top}\big(W\,L_i g\big) + \lambda_+\min(g,0)\Big] = 0, \qquad W = \frac{1}{1 + \alpha E^2},
$$

where $L_1,\dots,L_6 = D_{xx},\ D_{yy},\ \delta^2 D_{zz},\ \sqrt2 D_{xy},\ \sqrt2\delta D_{yz},\ \sqrt2\delta D_{xz}$, $h^{\top}(\mathbf r) = h(-\mathbf r)$ and $L_i^{\top}(\mathbf r) = L_i(-\mathbf r)$ (Arigovindan et al. 2013, SI Eqs. S1–S6). In the code, the $\lambda_I g^2$ term of $E^2$ inside $W$ uses $\max(g,0)^2$; this is the same wherever $g \ge 0$.

**How the regularizer behaves.** Where $\alpha E^2 \ll 1$ (background, noise), $W \approx 1$ and the penalty is ordinary quadratic smoothing of strength $\lambda$. Where $\alpha E^2 \gg 1$ (strong signal, sharp features), the penalty grows only logarithmically, so these features are preserved. The switch-over is at $E \approx \alpha^{-1/2}$, i.e. 1% of the normalized intensity scale for $\alpha = 10^4$.

## 3. Solver

1. **Initial guess** (closed form):

   $$
   \hat g^{(0)} = \frac{\hat H^{\ast}\hat f}{|\hat H|^2 + \lambda(\lambda_I + \hat V) + \lambda_{pc}|\hat H_c|^2},
   \qquad \hat V = \sum_i |\hat L_i|^2 .
   $$

   Here, $\hat H$, $\hat f$ and $\hat L_i$ are the Fourier transforms of $h$, $f$ and $L_i$, respectively, and the superscript $\ast$ denotes complex conjugation. The last denominator term is present only when the missing-cone weight $\lambda_{pc}$ (`-lampc`) is positive; $\hat H_c$ is the missing-cone filter computed from `-na` and `-nimm`. The same denominator defines the Fourier preconditioner.
2. **Direction:** the residual of the stationarity condition, preconditioned (the Fourier filter above plus a voxel-wise diagonal).
3. **Step length:** Newton line search along the direction.
4. **Iterations:** a fixed number (`-ncycl`); no early stopping.

The iteration stops changing $g$ only when the direction is zero, i.e. at a solution of the stationarity condition. The missing-cone filter enters only the initial guess and the preconditioner, not $\Phi$.

**Note on the logged cost.** The line search, as in the original program, minimizes a cost of the same form as $\Phi$ but with weight 4 instead of 2 on the mixed derivatives. This is the `cost` printed in the log. It affects only the step lengths, not the equation being solved. See [`SPECIFICATION.md`](SPECIFICATION.md) §4 for this and the other small differences between the logged cost and the update.

## 4. Parameters

This table lists default parameter settings used in ER-Decon II and AR-Decon. Default parameters of AR-Decon were identified after parameter optimization described in Li et al. (2026).

| Parameter | Symbol | `core2_decon` default | AR-Decon setting | Option |
|---|---|---|---|---|
| Smoothing weight | $\lambda$ | 1.0 | 0.5 | `-lamf` (AR-Decon `--smooth`) |
| Nonlinearity | $\alpha$ | $10^4$ | $10^4$ | `-alpha` (AR-Decon `--nonlin`) |
| Intensity weight | $\lambda_I$ | 1 | 1 | `-lamratio` (second value) |
| Positivity weight | $\lambda_+$ | 1 | 1 | `-lampos` (effective weight $\lambda\lambda_+$) |
| Missing-cone weight | $\lambda_{pc}$ | 100 | 0 (off) | `-lampc` |
| Extra quadratic term | — | 0 | 0 | `-laml2` |
| Background smoothing | — | 100 | 100 | `-lamsmooth` (background estimate only) |
| Background factor | — | 1 (estimated $b$) | 1 | `-sub` |
| Normalization fraction | — | 0.001 | 0.001 | `-cuth` |
| Iterations | — | 50 | 50 | `-ncycl` (AR-Decon `--iter`) |

$\delta$ comes from the file header ($\delta = 1$ for cryo-EM maps). The options `-tol`, `-omega` and the first value of `-lamratio` apply only to the line search algorithm described in the 2013 publication (`-linesearch=2013`). With `-regtype=tv2`, $\log(1+u)$ is replaced by $\sqrt{1+u}$ and $\lambda_I = 0$.
