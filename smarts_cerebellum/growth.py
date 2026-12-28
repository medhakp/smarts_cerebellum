"""Parallel-process latent growth model, fitted by full-information maximum likelihood (FIML).

For each measure m (e.g. individuation, cerebellar GMV asymmetry) and session at week t:

    y_imt = i_im + lambda_mt * s_im + e_imt,     e_imt ~ N(0, sigma2_m)

i_im is the latent level at the first week and s_im the latent change from the first to the last week
(lambda = 0 at the first week, 1 at the last). With free loadings (latent basis) the lambdas of the weeks in
between are estimated, so the shape of the trajectory is learned from the data, not assumed.

The latent factors of all measures depend on a per-subject covariate x_i (e.g. CST FA asymmetry) and, optionally,
on each other through structural paths B:

    eta_i = (i_1, s_1, i_2, s_2, ...) = B eta_i + alpha + gamma * x_i + zeta_i,     zeta_i ~ N(0, Psi)
          = (I - B)^-1 (alpha + gamma * x_i + zeta_i)

- Unstructured (paths = None, the default): B = 0 and Psi unstructured. Regressions between latent factors
  (e.g. recovery on degeneration) are derived from Psi (`latent_regression`).
- Structural (paths given): B has one free entry per path (target <- predictor), B must be recursive (no
  loops). Psi has free variances and free covariances only for `covariances` (by default, between the latent
  factors that no path points to), so each path is a parameter that can be dropped to test it (`lrt`).

`covariate_paths` restricts which latent factors the covariate affects directly (gamma = 0 for the others).

Each subject contributes the likelihood of the sessions it has, so subjects with missing weeks are kept.
Standard errors come from the numerical Hessian, and those of derived quantities from the delta method.
`simulate` draws data sets from the model (fitted or chosen parameters), in the same long format as the input.

With one measure and fixed loadings this is a mixed model with a random intercept and slope per subject,
y ~ lambda * x with re_formula '~lambda' (statsmodels MixedLM, ML fit): log-likelihood, fixed effects and their
standard errors match it, which is how the likelihood was checked.
"""
import numpy as np
import pandas as pd
from scipy import optimize, stats
from statsmodels.tools.numdiff import approx_fprime, approx_hess3


class GrowthModel:

    def __init__(self, df, measures, covariate, weeks, subject = 'subj_id', free_loadings = True,
                 paths = None, covariances = None, covariate_paths = None):
        """df: long format, one row per subject and week, with columns `subject`, 'Week', `measures` and `covariate`
        (the covariate is constant within subject). Subjects without a covariate are dropped.

        Latent factors are named 'i_{measure}' (level at the first week) and 's_{measure}' (change to the last week).
        paths: None (unstructured Psi, no B) or a list of (target, predictor) latent names, e.g.
               ('s_indiv_norm', 's_GMV_AI') for degeneration -> recovery.
        covariances: with paths, the pairs of latent names whose residuals covary; default: every pair of latent
               factors that no path points to. Pass it explicitly when comparing models that differ in their paths:
               dropping a path can make a factor exogenous, which with the default adds covariances, so the two
               models would not be nested.
        covariate_paths: latent names the covariate affects directly; default: all."""
        self.measures, self.covariate, self.weeks = list(measures), covariate, list(weeks)
        self.subject, self.free_loadings = subject, free_loadings
        self.latents = [f'{k}_{m}' for m in self.measures for k in ('i', 's')]
        q = len(self.latents)

        # ---- structure
        self.paths = None if paths is None else [tuple(p) for p in paths]
        cov_x = self.latents if covariate_paths is None else list(covariate_paths)
        self.gamma_idx = np.array([self.idx(l) for l in cov_x], dtype = int)
        if self.paths is not None:
            self.path_idx = np.array([(self.idx(t), self.idx(p)) for t, p in self.paths], dtype = int).reshape(-1, 2)
            pattern = np.zeros((q, q))
            pattern[self.path_idx[:, 0], self.path_idx[:, 1]] = 1
            if np.any(np.linalg.matrix_power(pattern, q)):
                raise ValueError('paths must be recursive (no loops)')
            if covariances is None:
                exo = [l for l in self.latents if l not in {t for t, _ in self.paths}]
                covariances = [(a, b) for k, a in enumerate(exo) for b in exo[k + 1:]]
            self.cov_idx = np.array([sorted((self.idx(a), self.idx(b))) for a, b in covariances], dtype = int).reshape(-1, 2)

        # ---- data
        df = df[df['Week'].isin(self.weeks)].dropna(subset = [covariate])
        wide = df.pivot_table(index = subject, columns = 'Week', values = self.measures)
        cols = [(m, w) for m in self.measures for w in self.weeks]
        self.y = wide.reindex(columns = pd.MultiIndex.from_tuples(cols)).to_numpy()
        self.x = df.groupby(subject)[covariate].first().reindex(wide.index).to_numpy()
        self.subjects = wide.index
        keep = ~np.isnan(self.y).all(axis = 1)
        self.y, self.x, self.subjects = self.y[keep], self.x[keep], self.subjects[keep]
        self.obs = ~np.isnan(self.y)
        self.n_subj, self.n_obs = len(self.y), int(self.obs.sum())
        # subjects grouped by which sessions they have: one covariance factorisation per pattern in negloglik
        patterns, which = np.unique(self.obs, axis = 0, return_inverse = True)
        self.patterns = [(pat, np.flatnonzero(which.ravel() == k)) for k, pat in enumerate(patterns)]
        # fixed loadings when not free: log time, 0 at the first week and 1 at the last
        t = np.asarray(self.weeks, float)
        self.fixed_lam = np.log1p(t - t[0]) / np.log1p(t[-1] - t[0])
        self.param_names = self._param_names()

    # ---------------------------------------------------------------- parameters
    def _sizes(self):
        """Blocks of the parameter vector, in order."""
        q, m = len(self.latents), len(self.measures)
        s = {'alpha': q, 'gamma': len(self.gamma_idx)}
        if self.paths is None:
            s['chol'] = q * (q + 1) // 2
        else:
            s.update({'log_psi_sd': q, 'psi_cor': len(self.cov_idx), 'beta': len(self.path_idx)})
        s['log_sigma2'] = m
        s['lam'] = m * (len(self.weeks) - 2) if self.free_loadings else 0
        return s

    def _param_names(self):
        """One name per entry of theta (on the scale of theta: log SDs, atanh correlations, log variances)."""
        L, names = self.latents, {}
        names['alpha'] = [f'alpha {l}' for l in L]
        names['gamma'] = [f'gamma {L[k]} <- {self.covariate}' for k in self.gamma_idx]
        if self.paths is None:
            names['chol'] = [f'chol {L[i]},{L[j]}' for i, j in zip(*np.tril_indices(len(L)))]
        else:
            names['log_psi_sd'] = [f'log psi sd {l}' for l in L]
            names['psi_cor'] = [f'atanh psi cor {L[i]},{L[j]}' for i, j in self.cov_idx]
            names['beta'] = [f'beta {t} <- {p}' for t, p in self.paths]
        names['log_sigma2'] = [f'log sigma2 {m}' for m in self.measures]
        names['lam'] = [f'lam {m} W{w}' for m in self.measures for w in self.weeks[1:-1]] if self.free_loadings else []
        return [n for block in self._sizes() for n in names[block]]

    def unpack(self, theta):
        """Parameter vector -> dict of model matrices.
        alpha, gamma, B, Psi: structural intercepts, direct covariate effects, paths and residual covariance;
        A = (I - B)^-1; mean, gamma_total, Psi_eta: implied mean (at x = 0), total covariate effects and covariance
        (given x) of the latent factors."""
        out, k = {}, 0
        for name, n in self._sizes().items():
            out[name] = np.asarray(theta[k:k + n])
            k += n
        q = len(self.latents)
        B = np.zeros((q, q))
        if self.paths is None:
            L = np.zeros((q, q))
            L[np.tril_indices(q)] = out.pop('chol')
            L[np.diag_indices(q)] = np.exp(L[np.diag_indices(q)])  # positive diagonal: Psi positive definite
            out['Psi'] = L @ L.T
        else:
            sd = np.exp(out.pop('log_psi_sd'))
            R = np.eye(q)
            R[self.cov_idx[:, 0], self.cov_idx[:, 1]] = R[self.cov_idx[:, 1], self.cov_idx[:, 0]] = np.tanh(out.pop('psi_cor'))
            out['Psi'] = R * np.outer(sd, sd)
            B[self.path_idx[:, 0], self.path_idx[:, 1]] = out.pop('beta')
        gamma = np.zeros(q)
        gamma[self.gamma_idx] = out['gamma']
        out['gamma'] = gamma
        A = np.linalg.inv(np.eye(q) - B)
        out.update({'B': B, 'A': A, 'mean': A @ out['alpha'], 'gamma_total': A @ gamma, 'Psi_eta': A @ out['Psi'] @ A.T})
        out['sigma2'] = np.exp(out.pop('log_sigma2'))
        lam = np.tile(self.fixed_lam, (len(self.measures), 1))
        if self.free_loadings:
            lam[:, 1:-1] = out['lam'].reshape(len(self.measures), -1)
        out['lam'] = lam
        return out

    def design(self, lam):
        """Loading matrix: one row per (measure, week), one column per latent factor."""
        nw, q = len(self.weeks), len(self.latents)
        Lam = np.zeros((len(self.measures) * nw, q))
        for j in range(len(self.measures)):
            Lam[j * nw:(j + 1) * nw, 2 * j] = 1
            Lam[j * nw:(j + 1) * nw, 2 * j + 1] = lam[j]
        return Lam

    def negloglik(self, theta):
        p = self.unpack(theta)
        if self.paths is not None and np.linalg.eigvalsh(p['Psi']).min() <= 0:
            return np.inf  # residual covariance not positive definite
        Lam = self.design(p['lam'])
        resid = np.repeat(p['sigma2'], len(self.weeks))
        Sigma = Lam @ p['Psi_eta'] @ Lam.T + np.diag(resid)
        mu = (p['mean'] + np.outer(self.x, p['gamma_total'])) @ Lam.T
        ll = 0.
        for oi, rows in self.patterns:
            try:
                C = np.linalg.cholesky(Sigma[np.ix_(oi, oi)])
            except np.linalg.LinAlgError:
                return np.inf
            Z = np.linalg.solve(C, (self.y[np.ix_(rows, oi)] - mu[np.ix_(rows, oi)]).T)   # whitened residuals, one column per subject
            ll += -.5 * (len(rows) * (oi.sum() * np.log(2 * np.pi) + 2 * np.log(np.diag(C)).sum()) + (Z ** 2).sum())
        return -ll

    def _start(self):
        nw, q = len(self.weeks), len(self.latents)
        alpha, log_s2, log_sd = [], [], []
        for j in range(len(self.measures)):
            y = self.y[:, j * nw:(j + 1) * nw]
            first, change = np.nanmean(y[:, 0]), np.nanmean(y[:, -1]) - np.nanmean(y[:, 0])
            alpha += [first, change]
            log_s2.append(np.log(np.nanvar(y) / 2))
            v = np.nanvar(y)
            log_sd += [np.log(np.sqrt(v / 2)), np.log(np.sqrt(v / 4))]
        L0 = np.diag(log_sd)
        start = {'alpha': alpha, 'gamma': np.zeros(len(self.gamma_idx)), 'log_sigma2': log_s2,
                 'lam': np.tile(self.fixed_lam[1:-1], len(self.measures)) if self.free_loadings else []}
        if self.paths is None:
            start['chol'] = L0[np.tril_indices(q)]
        else:
            start.update({'log_psi_sd': log_sd, 'psi_cor': np.zeros(len(self.cov_idx)), 'beta': np.zeros(len(self.path_idx))})
        return np.concatenate([np.asarray(start[block], float) for block in self._sizes()])

    # ---------------------------------------------------------------- fitting
    def fit(self, n_starts = 5, seed = 0, hessian = True):
        """ML fit from the default start and `n_starts - 1` jittered ones; keeps the best.
        hessian = False skips the numerical Hessian (no standard errors, `converged` from the optimiser only):
        enough for likelihood-ratio tests, and much faster in simulations."""
        rng = np.random.default_rng(seed)
        theta0 = self._start()
        best = None
        for k in range(n_starts):
            start = theta0 if k == 0 else theta0 + rng.normal(0, .1, len(theta0))
            res = optimize.minimize(self.negloglik, start, method = 'BFGS', options = {'maxiter': 5000, 'gtol': 1e-6})
            if best is None or res.fun < best.fun:
                best = res
        self.result, self.theta = best, best.x
        self.llf = -best.fun
        self.n_params = len(self.theta)
        self.converged = bool(best.success or np.max(np.abs(best.jac)) < 1e-3)
        if hessian:
            H = approx_hess3(self.theta, self.negloglik)
            self.cov_theta = np.linalg.pinv(H)
            # converged: optimiser success and a positive definite Hessian (not on a boundary / not identified)
            self.converged = self.converged and bool(np.all(np.linalg.eigvalsh(H) > 0))
        return self

    # ---------------------------------------------------------------- inference
    def estimate(self, fun, names):
        """Delta-method estimates of fun(params dict) -> array, one row per name, with Wald z-tests (two-sided)."""
        g = lambda th: np.atleast_1d(fun(self.unpack(th)))
        est = g(self.theta)
        J = np.atleast_2d(approx_fprime(self.theta, g, centered = True))
        se = np.sqrt(np.maximum(np.diag(J @ self.cov_theta @ J.T), 0))
        z = est / se
        return pd.DataFrame({'quantity': names, 'estimate': est, 'se': se, 'z': z, 'p': 2 * stats.norm.sf(np.abs(z))})

    def idx(self, latent):
        return self.latents.index(latent)

    def latent_regression(self, target, predictors):
        """Regression of one latent factor on others and on the covariate, derived from the implied covariance of the
        factors given x (Psi_eta) and the total covariate effects: target = b0 + b_x * x + sum_k b_k * predictor_k + residual.
        The b_k are partial slopes of the factors' covariance given x; b_x is the direct effect of the covariate.
        In a structural model these are implied by the paths; the paths themselves are in `summary`."""
        t, R = self.idx(target), [self.idx(p) for p in predictors]

        def fun(p):
            b = np.linalg.solve(p['Psi_eta'][np.ix_(R, R)], p['Psi_eta'][R, t])
            direct = p['gamma_total'][t] - b @ p['gamma_total'][R]
            return np.concatenate([b, [direct]])

        return self.estimate(fun, [f'{target} ~ {pr}' for pr in predictors] + [f'{target} ~ {self.covariate} (direct)'])

    def indirect_effect(self, target, mediator, others = ()):
        """Covariate -> mediator -> target: gamma_total[mediator] * b[target ~ mediator | others]."""
        t, R = self.idx(target), [self.idx(p) for p in (mediator, *others)]

        def fun(p):
            b = np.linalg.solve(p['Psi_eta'][np.ix_(R, R)], p['Psi_eta'][R, t])
            return b[0] * p['gamma_total'][R[0]]

        return self.estimate(fun, [f'{self.covariate} -> {mediator} -> {target}'])

    def summary(self):
        """Means of the latent factors (at covariate = 0), direct covariate effects (gamma), structural paths (B),
        residual factor SDs and correlations, and loadings."""
        L = self.latents
        cond = self.covariate if self.paths is None else f'{self.covariate}, parents'
        rows = [self.estimate(lambda p: p['mean'], [f'mean {l}' for l in L]),
                self.estimate(lambda p: p['gamma'][self.gamma_idx], [f'{L[k]} ~ {self.covariate}' for k in self.gamma_idx])]
        if self.paths is not None and len(self.path_idx):
            rows.append(self.estimate(lambda p: p['B'][self.path_idx[:, 0], self.path_idx[:, 1]], [f'{t} <- {pr}' for t, pr in self.paths]))
        rows.append(self.estimate(lambda p: np.sqrt(np.diag(p['Psi'])), [f'SD {l} | {cond}' for l in L]))
        if self.paths is not None and len(self.cov_idx):
            cor = lambda p: (p['Psi'] / np.sqrt(np.outer(np.diag(p['Psi']), np.diag(p['Psi']))))[self.cov_idx[:, 0], self.cov_idx[:, 1]]
            rows.append(self.estimate(cor, [f'r {L[i]},{L[j]} | {cond}' for i, j in self.cov_idx]))
        if self.free_loadings:
            names = [f'loading {m} W{w}' for m in self.measures for w in self.weeks[1:-1]]
            rows.append(self.estimate(lambda p: p['lam'][:, 1:-1].ravel(), names))
        out = pd.concat(rows, ignore_index = True)
        # a Wald test of an SD against 0 is not valid (boundary): drop those p-values
        out.loc[out.quantity.str.startswith('SD '), ['z', 'p']] = np.nan
        return out

    def mean_trajectory(self, x = 0.):
        """Model-implied mean of each measure at each week, for covariate value x."""
        p = self.unpack(self.theta)
        mu = (p['mean'] + x * p['gamma_total']) @ self.design(p['lam']).T
        nw = len(self.weeks)
        return pd.DataFrame({m: mu[j * nw:(j + 1) * nw] for j, m in enumerate(self.measures)}, index = pd.Index(self.weeks, name = 'Week'))

    # ---------------------------------------------------------------- simulation
    def simulate(self, theta = None, x = None, obs = None, seed = None, return_latents = False):
        """Draw one data set from the model.

        theta: parameter vector (default: the fitted one). To set a parameter, copy the fitted theta and change
               the entry `self.param_names.index(name)`, e.g. 'beta s_indiv_norm <- s_GMV_AI' (SDs, correlations and
               residual variances are on the log / atanh scale, as in `param_names`).
        x: covariate, one value per simulated subject (default: the observed one, so the same subjects).
        obs: boolean (subjects x measures*weeks) mask of the sessions to keep (default: the observed pattern when x is
             the observed covariate, otherwise observed patterns resampled with replacement; np.ones(...) for complete data).
        Returns a long data frame (`subject`, 'Week', covariate, measures) that can be passed to GrowthModel, and, with
        return_latents, a data frame of the simulated latent factors (one row per subject)."""
        rng = np.random.default_rng(seed)
        if theta is None:
            if not hasattr(self, 'theta'):
                raise ValueError('fit the model first, or pass theta')
            theta = self.theta
        p = self.unpack(np.asarray(theta, float))
        x = self.x if x is None else np.asarray(x, float)
        n, nw, q = len(x), len(self.weeks), len(self.latents)
        if obs is None:
            obs = self.obs if n == self.n_subj else self.obs[rng.integers(0, self.n_subj, n)]
        obs = np.asarray(obs, bool)

        zeta = rng.multivariate_normal(np.zeros(q), p['Psi'], n)
        eta = (p['alpha'] + np.outer(x, p['gamma']) + zeta) @ p['A'].T       # (I - B)^-1 (alpha + gamma x + zeta)
        y = eta @ self.design(p['lam']).T + rng.normal(size = (n, len(self.measures) * nw)) * np.sqrt(np.repeat(p['sigma2'], nw))
        y[~obs] = np.nan

        ids = [f'sim_{i:03d}' for i in range(n)]
        long = pd.DataFrame({self.subject: np.repeat(ids, nw), 'Week': np.tile(self.weeks, n), self.covariate: np.repeat(x, nw)})
        for j, m in enumerate(self.measures):
            long[m] = y[:, j * nw:(j + 1) * nw].ravel()
        if return_latents:
            return long, pd.DataFrame(eta, columns = self.latents, index = pd.Index(ids, name = self.subject))
        return long


def lrt(full, reduced):
    """Likelihood-ratio test of two nested GrowthModels fitted on the same data: chi2, df, p.
    Not valid when the constraint puts a variance on its boundary (e.g. an SD = 0)."""
    if full.n_subj != reduced.n_subj or full.n_obs != reduced.n_obs or not full.subjects.equals(reduced.subjects):
        raise ValueError('the two models are fitted on different data')
    chi2 = 2 * (full.llf - reduced.llf)
    df = full.n_params - reduced.n_params
    return chi2, df, stats.chi2.sf(chi2, df)
