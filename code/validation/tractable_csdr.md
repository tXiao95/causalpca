# Tractable CSDR simulation

From the repository root, source the generator to draw data or construct the population law directly.

```r
source("R/tractable_csdr.R")
s <- simulate_tractable_csdr(n = 100, p = 8, response = "quadratic", seed = 12)
law <- s$truth                         # also available from tractable_csdr_truth()
law$ers(s$X[1:3, ])                    # marginal intervention means
law$outcome(s$X[1:3, ], s$C[1:3, ])    # E[Y | X, C]
law$observational_mean(s$X[1:3, ])     # E[Y | X]

A <- qr.Q(qr(matrix(rnorm(8 * 3), 8, 3)))
T <- s$X %*% A
red <- law$reduce(A)
red$outcome(T, s$C)                    # E[Y | T, C]
red$gps(T, s$C, log = TRUE)            # log f(T | C)
red$marginal_density(T)                # f(T)
red$ers(T)                             # integrate E[Y | T=t, C] over marginal C
```

Observations occupy rows. Analytic functions accept numeric matrices or data frames in the original variable order. A vector represents one multivariate point, or multiple points for a one-dimensional exposure. Paired exposure and confounder inputs must have equal row counts. The fitted S3 wrappers also support prediction with reordered named columns. A supplied seed calls `set.seed` before sampling. Omitting it uses the caller's RNG stream.

## Data and estimands

Write $B=(\beta_1,\beta_2)$, $D=(a\beta_1,a\beta_2,\kappa v,0)$, and $b=(1,1,\tau,0)^\top$. Generate independent $C\sim N(0,I_4)$, $U\sim N(0,I_p)$ and $\epsilon\sim N(0,\text{noise_sd}^2)$. Then $X=DC+U$ and $Y=g(B^\top X)+b^\top C+\gamma C_4\beta_1^\top X+\epsilon$. Defaults are $a=0.5$, $\kappa=0.6$, $\tau=2$, $\gamma=0$, and `noise_sd = 1`. Setting `noise_sd = 0` gives a deterministic outcome conditional on $X,C$.

Both loading configurations accept positive $p$ divisible by four. The dense directions repeat the sign patterns $(+,+,+,+)$, $(+,-,+,-)$ and $(+,+,-,-)$ with scale $1/\sqrt p$. The sparse choice uses the first three coordinate axes. All three directions are mutually orthonormal. The following choices specify the response families left open in the work package.

| `response` | Marginal ERS $g(z)$ | Minimal linear causal subspace | $d$ |
|---|---|---|---:|
| `linear` | $z_1+z_2$ | $\operatorname{span}(\beta_1+\beta_2)$ | 1 |
| `quadratic` (default) | $z_1+z_2^2$ | $\operatorname{span}(B)$ | 2 |
| `interaction` | $z_1z_2$ | $\operatorname{span}(B)$ | 2 |
| `sinusoidal` | $\sin z_1+\sin z_2$ | $\operatorname{span}(B)$ | 2 |

The simulated list contains `X`, `C`, `Y`, `beta_true` (orthonormal basis), `P_beta`, `d`, `Z = X %*% beta_true` and `mu_X = truth$ers(X)`. As in the existing simulation scripts, `h_Z_fun` takes one coordinate vector per column of `Z`. For the linear choice it multiplies the single normalized index by $\sqrt 2$. The original generating directions are always available in `truth$directions`. At fixed $x$, integrating the conditional outcome over $C$ gives $g(B^\top x)$, including for nonzero $\gamma$. The marginal law of $B^\top X$ is $N(0,(1+a^2)I_2)$ for every supported $p$.

`truth$conditional_mean(C)` gives the row means of $X\mid C$. The fields `conditional_cov`, `marginal_mean` and `marginal_cov` contain $I_p$, $0$ and $\Sigma=I_p+DD^\top$. The conditional mean of $Y$ given $C$ is `mean_y_c(C)`. Use `truth$reduce(diag(p))` to obtain full-exposure density evaluators.

## Observational mean and projection errors

Set $h=a/(1+a^2)$ and $t=\tau\kappa/(1+\kappa^2)$. Gaussian conditioning gives $E[C\mid X=x]=D^\top\Sigma^{-1}x$. The observational mean is $g(B^\top x)+w^\top x$ with $w=h(\beta_1+\beta_2)+t v$. The modifier drops out since $C_4$ is independent of $X$. The varying gradients of this mean give the following minimal observational subspaces, returned as orthonormal columns in `truth$observational_basis`.

| Response | Observational central mean subspace |
|---|---|
| Linear | Span of $\beta_1+\beta_2+w$ |
| Quadratic | Span of $\beta_2$ and $(1+h)\beta_1+t v$ |
| Interaction or sinusoidal | Span of $\beta_1,\beta_2,t v$ (dimension two when $t=0$) |

For the quadratic response, conventional mean-MAVE targets the observational central mean subspace at dimension two. The two subspaces share $\beta_2$. The sine of the angle between their other directions is $|t|/\sqrt{(1+h)^2+t^2}$. Thus the population Frobenius distance between projectors is $\sqrt{2}|t|/\sqrt{(1+h)^2+t^2}$.

For rank-one pCCA on unscaled exposures, linear residualization on $C$ leaves $U$ with covariance $I_p$. Its covariance with the residualized outcome is $\beta_1$. The quadratic and modifier contributions have zero covariance by Gaussian symmetry. The leading canonical direction therefore spans $\beta_1$ and the projector distance to the causal plane is 1. These values are in `truth$projection_errors`. They use the same unnormalized Frobenius norm as `Delta(..., "F")` and describe population targets.

## A fixed candidate subspace

Use any $p\times r$ matrix $A$ with orthonormal columns and $1\le r\le p$. For $T=A^\top X$, `reduce(A)` returns the same four exposure distribution parameters in $r$ dimensions. In particular $T\mid C=c\sim N(A^\top Dc,I_r)$ and $T\sim N(0,A^\top\Sigma A)$. Both density evaluators support `log = TRUE` and return the exact Gaussian density without flooring.

Write $P=AA^\top$. Conditional on $T=u,C=c$, the generating indices $B^\top X$ have mean $m=B^\top Au+B^\top(I-P)Dc$ and covariance $V=B^\top(I-P)B$. For these Gaussian moments let $G(m,V)=E[g(Z)]$.

| Response | $G(m,V)$ |
|---|---|
| Linear | $m_1+m_2$ |
| Quadratic | $m_1+m_2^2+V_{22}$ |
| Interaction | $m_1m_2+V_{12}$ |
| Sinusoidal | $e^{-V_{11}/2}\sin(m_1)+e^{-V_{22}/2}\sin(m_2)$ |

The reduced outcome is $G(m,V)+b^\top c+\gamma c_4m_1$. Its marginal standardization over $C$ uses mean $B^\top Au$ and covariance $V+HH^\top$, where $H=B^\top(I-P)D$. The fourth column of $H$ is zero, so the modifier averages to zero here too. For an arbitrary candidate, `red$ers(u)` describes the intervention that fixes $T=u$ and draws the remaining exposure components from their conditional law given $T=u,C$. It agrees with the full causal ERS at $x$ when $u=A^\top x$ and $A$ contains the causal subspace for these response functions.

## Nuisance fitters

Source `R/tractable_nuisance.R` alongside the repository's nuisance wrappers and estimator scripts. Bind the same fixed $A$ for training and prediction. Using the identity is the default for full-exposure fits.

```r
source("R/tractable_nuisance.R")
o <- csdr_oracle_fitters(s$truth, A)
fit <- crossfit_ERS(s$Y, T, s$C, x_eval = T[1:3, , drop = FALSE],
                    estimator = "DR", outcome_fitter = o$outcome_fitter,
                    gps_fitter = o$gps_fitter)
```

- `csdr_linear_fitter` fits main effects by least squares and works as either `outcome_fitter` or `C_fitter`. A linear outcome regression is a working model for nonlinear responses.
- `csdr_gaussian_gps_fitter` uses the repository's `mvn_fitter` with a linear conditional mean and estimated residual covariance. It adds `ridge = 1e-8` to the covariance diagonal by default and inherits the existing fitted GPS prediction floor.
- `csdr_sl_fitter` combines `SL.mean` and `SL.glm` using three internal folds by default. Set `args_outcome = list(quadratic = TRUE)` to include `SL.csdr_quadratic`. The same fitter works for a scalar confounder-only target.
- `csdr_quadratic_fitter` fits all numeric main effects, squares, and pairwise products, including exposure–confounder products. It minimizes weighted mean squared error plus a ridge penalty on standardized coefficients (default `lambda = 1e-3`), leaving the intercept unpenalized. It materializes a quadratic feature matrix, so its memory use grows quadratically with the number of input columns. All practical learners use only their training outcomes and observed predictor columns.
- For oracle residualization, pass `C_fitter = o$C_fitter` in the multi-method pipeline. The nuisance trainer passes a target index to fitters declaring the `uses_target_index` attribute. Index zero denotes $Y$ and positive indices select columns of the supplied exposure matrix. This lets the oracle select the appropriate conditional mean for every fold. Practical fitters use the existing two-argument interface.

## Nabi polynomial benchmark

Source `R/nabi_polynomial_benchmark.R` after the generator and call `simulate_nabi_polynomial(n, p = 6, seed = ...)`. The authors' Sim1 score uses $x^\top b_1+(x^{\circ 2})^\top b_2$, where each coordinate is squared separately. The benchmark uses their normalized constant and alternating coefficients on the first six exposures, with zeros beyond six. It returns `A`, `C`, `Y`, `dat` and `true_beta` for their code. The two MSM coefficient columns also appear in `truth$msm_coef`. [Original Sim1 score](https://github.com/raziehna/multidimensional-treatments/blob/608fc3540e3ef9e05b1e7c9dd6639192d68e2740/Simulations/Sim1/derivatives_sim1.R)

The benchmark simplifies the exposure law to $D=(0.5e_1,0.5e_2,0.6e_3,0)$ and uses additive confounding $C_1+C_2+2C_3$. Its conditional outcome fits the original GLM's feature set. This benchmark uses a Gaussian exposure law distinct from the authors' two simulation designs. It supports $p\ge6$, including their $p=6,12$. Its causal Hessian has rank six and its linear term lies in the same six-coordinate span. Thus the actual linear causal subspace, returned in `beta_true`, has `d = 6` for every supported $p$. Its two MSM coefficient columns describe the linear and squared feature blocks. The benchmark shares the full and reduced analytic truth API.

## Running the checks

```sh
Rscript --vanilla code/validation/test_tractable_csdr.R
Rscript --vanilla code/validation/test_tractable_csdr.R --integration
```

The first command uses base R and the repository's projector and pCCA functions. Fixed-seed Gaussian moment checks allow six Monte Carlo standard errors. They include 8,000 draws for exposure covariances, 4,096 conditional draws for means and densities, and 4,000 draws per exposure dimension for signal variance. Finite-difference gradients check the observational subspace. Antithetic observations check the leading direction through the existing pCCA implementation.

Integration mode requires `data.table`, `mvtnorm`, `MAVE` and `SuperLearner`. It runs small held-out predictions, full and reduced ERS estimation, two-fold RA/DR/PO/RP transformations, csMAVE, and polynomial Super Learner prediction. The test loads the repository's outcome S3 definitions directly to avoid initializing its unrelated Torch runtime.

Optionally set `NABI_SIM1_DERIVATIVES` to the local path of the pinned score file linked above. Either command then evaluates the original augmented estimating equation on 32 centered, noiseless benchmark rows at the true and perturbed coefficients. The tests write their diagnostics to standard output.
