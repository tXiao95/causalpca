# Nabi causal SDR comparators

## Choosing the target

| Entry point | Population target | Interpretation of `subspace` |
|---|---|---|
| `fit_nabi_published` | Coefficients in the published polynomial marginal structural model (MSM) | Two transformed-exposure summaries embedded in $(X,X^{\circ2})$ coordinates |
| `fit_nabi_polynomial_fast` | Same polynomial coefficients and same empirical squared-score objective | Same feature-space convention |
| `fit_nabi_general` | A linear causal central mean subspace at supplied dimension $d$, subject to identification by the selected moments | Orthonormal $p\times d$ basis in original exposure coordinates |
| `fit_nabi_optimized` | Same linear-index target | Same original-exposure coordinates |

The paper gives a class of estimating equations indexed by a feature function and a normalized intervention density. The published Simulation 1 specializes the response to $x^\top b_1+(x^{\circ2})^\top b_2$ and fixes the feature centering to zero. The original two columns have distinct roles as linear and square coefficients. For the published truth, the Hessian has six nonzero diagonal entries and the linear term lies in their span. Its original-exposure linear central mean subspace therefore has dimension six, including for $p=12$. For comparisons of original-exposure planes, use the two linear-index implementations. For the polynomial benchmark, compare its coefficients or its predicted marginal response with the corresponding polynomial truth. [Paper, Sections 3–5](https://proceedings.mlr.press/v180/nabi22a/nabi22a.pdf) · [Original Sim1 code](https://github.com/raziehna/multidimensional-treatments/tree/608fc3540e3ef9e05b1e7c9dd6639192d68e2740/Simulations/Sim1)

All four entry points return `subspace`, `target`, `d`, `estimated_dimension`, `objective`, `score`, `converged`, `iterations`, `nuisance`, `runtime` in seconds, and `warnings`. The polynomial methods also return `coefficients`. Here $d$ is supplied or fixed by the MSM. `estimated_dimension = NA_integer_` records that dimension selection was outside these fits. The paper treats bootstrap dimension selection as a separate procedure.

## Published reference implementation (2A)

```r
source("R/nabi_published.R")
s <- nabi_case2(n = 200, p = 6, seed = 0)
case2 <- nabi_published_prepare(s$Y, s$X, s$C)
fit <- fit_nabi_published(prepared = case2, method = "AIPW", maxit = 100)
fit$history
```

The adaptation follows the top-level `Simulations/Sim1` directory at revision `608fc3540e3ef9e05b1e7c9dd6639192d68e2740`. It implements the driver's active Case 2 Gaussian GPS and Gaussian GLM specifications for $p=6,12$. The code uses the original four confounders, AR(1) exposure innovations, interaction with the sum of confounders, and order of random draws.

- The reference is zero-mean Gaussian with the sample exposure covariance. Its conditional GPS uses the sample joint covariance and the Gaussian Schur complement, with a zero-intercept conditional mean. The weights use the original lower floor of $10^{-4}$ and the smallest boxplot outlier as the upper bound. In the absence of outliers the bound is the sample maximum. The fitted GLM has no intercept and includes all exposure main effects, coordinatewise squares, four confounders and each exposure times the confounder sum. The upstream rule for aliased coefficients is retained.
- The default integration uses 100 shared `MASS::mvrnorm` draws. Each subject's augmentation averages conditional predictions at exactly those draws. `prepared` makes it possible to share the arrays across fits. `method` accepts `Reg`, `IPW` or `AIPW`. Clipping can change the IPW population target. A correctly specified outcome model makes the conditional augmented residual mean zero even with clipped weights.
- The initial columns are all $+1$ and all $-1$. The central difference increment is 0.001. Each Newton update adds $0.01I$ to the numerical Hessian and divides the step by the iteration count. Stopping requires both parameter change and the new gradient norm rounded to three decimal places to be at most 0.1. This reproduces the source stopping rule. An optional `maxit` is a caller-imposed cap and defaults to infinity.
- The adaptation removes plotting, file-writing and the outer simulation loop. It returns the fitted nuisance arrays, iteration history, score, and timing. The side-by-side test supplies identical data, integration draws, predictions, weights and initial coefficients. The archived BART alternatives and mixed-treatment Case 1 are outside the active Case 2 specification. [Original driver](https://github.com/raziehna/multidimensional-treatments/blob/608fc3540e3ef9e05b1e7c9dd6639192d68e2740/Simulations/Sim1/main_sim1.R) · [Supplement, numerical derivatives](https://proceedings.mlr.press/v180/nabi22a/nabi22a-supp.pdf)

## General estimating equation (2B)

Let $r$ be the intervention density, $\pi(x\mid c)$ the observed GPS, $m(x,c)=E[Y\mid x,c]$, and $q(y,x,c)=p(y\mid x,c)r(x)p(c)$. For $z=B^\top x$, define $\ell_B(z)=E_q[Y\mid z]$, $\nu_B(z)=E_r[\alpha(X)\mid z]$, and $f_B(x)=\alpha(x)-\nu_B(B^\top x)$. Equation (8) gives the following empirical moment with fixed intervention draws $a_j$.

$$
S(B)=\frac1n\sum_i\left[
\frac{r(X_i)}{\pi(X_i\mid C_i)}\{Y_i-m(X_i,C_i)\}f_B(X_i)
+\frac1M\sum_j\{m(a_j,C_i)-\ell_B(B^\top a_j)\}f_B(a_j)
\right].
$$

This follows by subtracting $E[U\mid X,C]$ from $U$ in the weighted term. The reference implementation of the linear-index equation forms both terms explicitly and averages each subject's augmentation. The numerical objective is $S(B)^\top S(B)$ with identity weighting. Consistency, positivity relative to $r$, conditional exchangeability, correct dimension, and moments identifying the target are substantive assumptions. [Nabi et al., Equation (8)](https://proceedings.mlr.press/v180/nabi22a/nabi22a.pdf)

```r
source("R/tractable_csdr.R")
source("R/tractable_nuisance.R")
source("R/nabi_general.R")
source("R/nabi_optimized.R")
s <- simulate_tractable_csdr(160, p = 4, response = "quadratic", seed = 721)
ref <- nabi_gaussian_reference(numeric(4), diag(4))
pr <- nabi_prepare(s$Y, s$X, s$C, reference = ref, features = "quadratic", seed = 43)
literal <- fit_nabi_general(d = 2, prepared = pr, bandwidth = 0.4)
cached <- fit_nabi_optimized(d = 2, prepared = pr, bandwidth = 0.4, nu = "kernel")
cached$diagnostics
```

| Component | Implementation and choices |
|---|---|
| Causal nuisance functions | `nabi_practical_nuisance` fits the generic WP1 quadratic ridge outcome model and a linear, intercept-inclusive Gaussian GPS with a residual covariance ridge of $10^{-8}$. It uses only observed columns. Supply `nuisance_args` to change the outcome learner, or `nuisance_fitter(Y,X,C)` returning `outcome(x,c)` and `log_gps(x,c)` to replace both. `nabi_oracle_nuisance(s$truth)` supplies these two functions for validation. |
| Intervention distribution | Supply `reference$sample(n)` and `reference$log_density(x)`, or use `nabi_gaussian_reference`. The default is a Gaussian with empirical mean and covariance. It requires positive-definite covariance. The general estimators use the raw ratio and report its maximum and effective sample size. |
| Features | `nabi_features` provides `"linear"` and `"quadratic"`. The latter includes all main effects and every unordered pair, including squares. A custom function must return fixed-order numeric features, one row per exposure row. The features index moments. The fitted index remains $B^\top X$. |
| Standardization and index regression | `nabi_prepare` fits or accepts causal nuisances once. It generates separate, fixed intervention and link-training samples. On training exposures it averages $m(a,C_i)$ over observed confounders. `nabi_index_regressions` smooths these averages for $\ell_B$ and smooths features for $\nu_B$ using an isotropic Gaussian kernel on orthonormal index coordinates. This estimates both regressions under $q$. Optional `ell(B,z,prepared)` and `nu(B,z,prepared)` callbacks permit independent checks. |
| Objective and optimization | `nabi_score_general` supplies the vector moment. `nabi_objective` gives its squared norm. `nabi_chart_optimizer` uses PORT's `nlminb` on $d(p-d)$ free parameters in a local graph chart around the start, with QR orthonormalization. The default bandwidth is the root mean marginal training variance times $M_{\rm train}^{-1/(d+4)}$. |
| Initialization | `nabi_initial_basis` fits a generic quadratic approximation to the standardized mean on training exposures and takes the leading eigenvectors of the average gradient outer product. Callers can supply another full-rank start. The practical initializer has no access to the generating directions. |
| Diagnostics | Both general fits report initial and final objective, the full final score, start, iterations, evaluations, termination message, bandwidth, and weight diagnostics. `check_jacobian = TRUE` computes singular values and numerical rank of the moment Jacobian and the objective gradient norm in tangent coordinates. A small sample singular value can be informative even when the matrix has full numerical rank. |

Pass `draws` and `training_draws` explicitly or reuse `prepared` when varying starts and tolerances. A supplied seed sets the R RNG before reference sampling and nuisance fitting. Prepared objects contain fixed arrays and their original preparation timings. Rebuild the object when changing causal nuisances, draws, or features. The fitter uses a plug-in outcome law to construct a compatible link under $q$. Misspecifying the outcome nuisance can therefore also misspecify the fitted link. The paper's robustness conditions then depend on the GPS and feature regression. This work implements point estimators with in-sample causal nuisance fits. The supplement describes a separate inverted structural nested mean model.

## Computational alternatives (2C)

- `nabi_score_optimized` caches $w_i(Y_i-\hat m_i)$ and the confounder average of $\hat m(a_j,C_i)$ at each draw. Because $f_B(a_j)$ depends only on the draw, the subject average can be taken once before optimization. The fast entry point streams the averages during preparation. Kernel prediction uses row blocks and shares the weight matrix across outputs. `nu = "kernel"` reproduces the literal sample score up to floating-point arithmetic under the same smoothers.
- For $r=N(\mu,\Sigma)$, the default optimized $\nu_B$ uses the conditional Gaussian mean $h=\mu+\Sigma B(B^\top\Sigma B)^{-1}(z-B^\top\mu)$ and covariance $V=\Sigma-\Sigma B(B^\top\Sigma B)^{-1}B^\top\Sigma$. The moments of $X_jX_k$ are $h_jh_k+V_{jk}$. This changes the finite-sample nuisance approximation and preserves the population equation. To compare the engines at exactly the same finite-sample objective, pass `nu = nabi_gaussian_nu` to the literal fit as well. Custom references and features use kernel estimates unless a callback is supplied.
- `optimizer = "chart"` uses the same local optimizer as the literal implementation. `optimizer = "grassmann"` computes finite-difference tangent gradients with $d(p-d)$ components, an Armijo line search, and QR retraction to a moving frame. This avoids the fixed chart's boundary. It can take more evaluations per fit. Controls for the Grassmann solver include `maxit`, `grad_tol`, `fd`, and `step_min`. Both choices optimize a basis-invariant objective for the provided smoothers. Custom callbacks must respect changes of basis for that property to hold.
- For the polynomial comparator, `fit_nabi_polynomial_fast` exploits the affine score $t-Hb$. It minimizes the same empirical squared score by SVD and reports rank deficiency. It returns a direct solution (zero iterations). The published Newton stopping rule can terminate above that minimum even when its implementation matches upstream exactly.

## Validation results

From the repository root run the three scripts below. The published test needs MASS and mvtnorm. Set `NABI_SIM1_DIR` to the local original `Simulations/Sim1` directory at the pinned revision, with zoo installed, to enable independent upstream comparisons. The general validation uses base R. The optimized suite also exercises the published polynomial GPS.

```sh
Rscript --vanilla code/validation/test_nabi_published.R
Rscript --vanilla code/validation/test_nabi_general.R
Rscript --vanilla code/validation/test_nabi_optimized.R
```

**Published comparator.** At $n=72$, both $p=6$ and $p=12$ matched the original generator, exposure ratios, draws and outcome predictions. Scores for Reg, IPW and AIPW matched within $10^{-11}$ at truth and at perturbed coefficients. At $p=6$ all three complete optimizations had identical stopping iteration counts and maximum coefficient difference zero. AIPW took two updates with objective $3.29\times10^{-6}$. One Case 2 data set at the original $n=200$, $p=6$, seed 0 and 100 draws took two updates with objective $3.42\times10^{-6}$ and polynomial coefficient Frobenius error 0.1482. These errors refer to MSM coefficients.

**Population identification.** Under a spherical Gaussian reference, use a true standardized response $b^\top x+x^\top Hx$ and let $P=BB^\top$. The population linear moments are $(I-P)b$ and the quadratic moments are the upper triangle of $2(H-PHP)$. Equal-weight Gaussian cubature through degree five evaluated Equation (8) independently for sparse and dense directions. The largest objective at truth was $8.4\times10^{-32}$. A 45-degree tilt yielded 1.0 for the linear response and 0.5 for the quadratic response. Rotated bases gave the same score. For the two-index quadratic response, the tangent Jacobian at truth had rank four with full quadratic features and rank two with linear features.

**Augmentation.** With 8,192 observations, a deliberately misspecified outcome regression made the inverse-density correction and the augmentation individually nonzero. The resulting moment was −0.0189 with the correct GPS (population value zero) and −0.6817 with unit weights (population value −0.64). Both were within six Monte Carlo standard errors of their independently derived targets.

**Estimation.** Values below are Frobenius distances between original-exposure projection matrices. Each column uses one fixed-seed data set per configuration. The columns use different noise levels, sample sizes, and intervention choices and should be read independently.

| WP1 response and loadings | Literal, $n=160$, noise SD 0.35, spherical reference | Optimized, $n=200$, noise SD 1, fitted Gaussian reference |
|---|---:|---:|
| Linear, dense ($d=1$) | 0.0306 | 0.2173 |
| Linear, sparse ($d=1$) | 0.0374 | 0.1980 |
| Quadratic, dense ($d=2$) | 0.0722 | 0.3865 |
| Quadratic, sparse ($d=2$) | 0.1380 | 0.2235 |

**One-factor sensitivity.** The literal fit below uses the same sparse quadratic data and nuisance models throughout. Its baseline has 144 integration draws, a separate 144-draw smoother training sample, bandwidth 0.35, quadratic features, and chart relative tolerance $10^{-10}$. The smaller integration run takes the first half of the original draws.

| Change | Projector error | Squared score | Iterations |
|---|---:|---:|---:|
| Baseline | 0.1380 | 0.065572 | 12 |
| Random start | 0.3198 | 0.061671 | 22 |
| 72 integration draws | 0.1737 | 0.010572 | 12 |
| Bandwidth 0.7 | 0.4455 | 0.53479 | 13 |
| Linear features | 0.5077 | 0.000487 | 25 |
| Relative tolerance $10^{-5}$ | 0.1380 | 0.065572 | 9 |

Each optimizer reported convergence. Changing features changes the number and scale of the moments. Comparing objective magnitudes across those configurations does not measure recovery. Even with features held fixed, the random start achieved a smaller sample objective with a larger projector error.

**Optimized checks.** Matched literal and cached scores agreed within $10^{-11}$ for Gaussian conditional moments, kernel nuisance fits, and a custom feature map with a logistic reference. With 30,000 conditional Gaussian draws, maximum absolute discrepancies from analytic linear and quadratic feature moments were 0.00198 and 0.00763. On a common $n=180$ problem, the graph-chart and Grassmann fits both attained objective 0.0269174 and projector error 0.0747. Twenty score evaluations with matched analytic $\nu_B$ took 0.14 s literal and 0.04 s cached on one local run. Timing depends on BLAS and machine load. The direct polynomial solver attained squared score below $10^{-18}$ for all three reference methods at full empirical rank.

## Statistical and numerical limits

Finite features can fail to identify the CCMS. For $\sin(x_1)+\sin(x_2)$ under the spherical Gaussian, the first-order moment detects only the sum direction and all second-order moments vanish by odd symmetry. The tests exhibit a wrong plane containing the sum direction with zero full-quadratic score, and two exposures with equal projected values and different causal means. Richer features require their own identification checks. A numerical Jacobian at a noisy fitted point cannot establish population identification.

The chart is local and the objective is nonconvex. Smoothing and finite intervention samples affect the fitted plane. Small GPS values can make the general score unstable, and limited effective sample size is reported in the fit. The reference polynomial solver can be expensive because its Hessian nests numerical derivatives. These experiments check implementation and selected population targets. They provide no repeated-sample performance or coverage estimates.
