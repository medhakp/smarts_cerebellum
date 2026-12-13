"""Parallel-process latent growth model, fitted by full-information maximum likelihood (FIML).

For each measure m (e.g. individuation, cerebellar GMV asymmetry) and session at week t:

    y_imt = i_im + lambda_mt * s_im + e_imt,     e_imt ~ N(0, sigma2_m)

i_im is the latent level at the first week and s_im the latent change from the first to the last week
(lambda = 0 at the first week, 1 at the last). With free loadings (latent basis) the lambdas of the weeks in
between are estimated, so the shape of the trajectory is learned from the data, not assumed.

The latent factors of all measures depend on a per-subject covariate x_i (e.g. CST FA asymmetry):

    eta_i = (i_1, s_1, i_2, s_2, ...) = alpha + gamma * x_i + zeta_i,     zeta_i ~ N(0, Psi), Psi unstructured

Psi is the covariance of the factors given x. Regressions between latent factors (e.g. recovery on
degeneration) are derived from it (`latent_regression`). Each subject contributes the likelihood of the
sessions it has, so subjects with missing weeks are kept. Standard errors come from the numerical Hessian,
and those of derived quantities from the delta method.

With one measure and fixed loadings this is a mixed model with a random intercept and slope per subject,
y ~ lambda * x with re_formula '~lambda' (statsmodels MixedLM, ML fit): log-likelihood, fixed effects and their
standard errors match it, which is how the likelihood was checked.
"""
import numpy as np
import pandas as pd
from scipy import optimize, stats
from statsmodels.tools.numdiff import approx_fprime, approx_hess3


class GrowthModel:

    def __init__(self, df, measures, covariate, weeks, subject = 'subj_id', free_loadings = True):
        """df: long format, one row per subject and week, with columns `subject`, 'Week', `measures` and `covariate`
        (the covariate is constant within subject). Subjects without a covariate are dropped."""
        self.measures, self.covariate, self.weeks = list(measures), covariate, list(weeks)
        self.free_loadings = free_loadings
        self.latents = [f'{k}_{m}' for m in self.measures for k in ('i', 's')]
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
        # fixed loadings when not free: log time, 0 at the first week and 1 at the last
        t = np.asarray(self.weeks, float)
        self.fixed_lam = np.log1p(t - t[0]) / np.log1p(t[-1] - t[0])

    # ---------------------------------------------------------------- parameters
    def _sizes(self):
        q, m = len(self.latents), len(self.measures)
        n_lam = m * (len(self.weeks) - 2) if self.free_loadings else 0
        return {'alpha': q, 'gamma': q, 'chol': q * (q + 1) // 2, 'log_sigma2': m, 'lam': n_lam}

    def unpack(self, theta):
        """Parameter vector -> dict of model matrices."""
        out, k = {}, 0
        for name, n in self._sizes().items():
            out[name] = theta[k:k + n]
            k += n
        q = len(self.latents)
        L = np.zeros((q, q))
        L[np.tril_indices(q)] = out.pop('chol')
        L[np.diag_indices(q)] = np.exp(L[np.diag_indices(q)])  # positive diagonal: Psi positive definite
        out['Psi'] = L @ L.T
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
        Lam = self.design(p['lam'])
        resid = np.repeat(p['sigma2'], len(self.weeks))
        Sigma = Lam @ p['Psi'] @ Lam.T + np.diag(resid)
        mu = (p['alpha'] + np.outer(self.x, p['gamma'])) @ Lam.T
        ll = 0.
        for yi, oi, mi in zip(self.y, self.obs, mu):
            S = Sigma[np.ix_(oi, oi)]
            sign, logdet = np.linalg.slogdet(S)
            if sign <= 0:
                return np.inf
            r = yi[oi] - mi[oi]
            ll += -.5 * (oi.sum() * np.log(2 * np.pi) + logdet + r @ np.linalg.solve(S, r))
        return -ll

    def _start(self):
        s = self._sizes()
        nw = len(self.weeks)
        alpha, chol, log_s2 = [], [], []
        for j in range(len(self.measures)):
            y = self.y[:, j * nw:(j + 1) * nw]
            first, change = np.nanmean(y[:, 0]), np.nanmean(y[:, -1]) - np.nanmean(y[:, 0])
            alpha += [first, change]
            log_s2.append(np.log(np.nanvar(y) / 2))
        q = len(self.latents)
        L0 = np.zeros((q, q))
        for j in range(len(self.measures)):
            v = np.nanvar(self.y[:, j * nw:(j + 1) * nw])
            L0[2 * j, 2 * j], L0[2 * j + 1, 2 * j + 1] = np.log(np.sqrt(v / 2)), np.log(np.sqrt(v / 4))
        theta = np.concatenate([alpha, np.zeros(s['gamma']), L0[np.tril_indices(q)], log_s2,
                                np.tile(self.fixed_lam[1:-1], len(self.measures)) if self.free_loadings else []])
        return theta

    # ---------------------------------------------------------------- fitting
    def fit(self, n_starts = 5, seed = 0):
        """ML fit from the default start and `n_starts - 1` jittered ones; keeps the best."""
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
        H = approx_hess3(self.theta, self.negloglik)
        self.cov_theta = np.linalg.pinv(H)
        # converged: optimiser success and a positive definite Hessian (not on a boundary / not identified)
        self.converged = bool(best.success or np.max(np.abs(best.jac)) < 1e-3) and bool(np.all(np.linalg.eigvalsh(H) > 0))
        self.n_params = len(self.theta)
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
        """Regression of one latent factor on others and on the covariate, derived from (gamma, Psi):
        target = b0 + b_x * x + sum_k b_k * predictor_k + residual.
        The b_k are partial slopes of the factors' covariance given x; b_x is the direct effect of the covariate."""
        t, R = self.idx(target), [self.idx(p) for p in predictors]

        def fun(p):
            b = np.linalg.solve(p['Psi'][np.ix_(R, R)], p['Psi'][R, t])
            direct = p['gamma'][t] - b @ p['gamma'][R]
            return np.concatenate([b, [direct]])

        return self.estimate(fun, [f'{target} ~ {pr}' for pr in predictors] + [f'{target} ~ {self.covariate} (direct)'])

    def indirect_effect(self, target, mediator, others = ()):
        """Covariate -> mediator -> target: gamma[mediator] * b[target ~ mediator | others]."""
        t, R = self.idx(target), [self.idx(p) for p in (mediator, *others)]

        def fun(p):
            b = np.linalg.solve(p['Psi'][np.ix_(R, R)], p['Psi'][R, t])
            return b[0] * p['gamma'][R[0]]

        return self.estimate(fun, [f'{self.covariate} -> {mediator} -> {target}'])

    def summary(self):
        """Means of the latent factors (at covariate = 0), covariate effects (gamma), residual factor SDs and loadings."""
        q = len(self.latents)
        rows = [self.estimate(lambda p: p['alpha'], [f'mean {l}' for l in self.latents]),
                self.estimate(lambda p: p['gamma'], [f'{l} ~ {self.covariate}' for l in self.latents]),
                self.estimate(lambda p: np.sqrt(np.diag(p['Psi'])), [f'SD {l} | {self.covariate}' for l in self.latents])]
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
        mu = (p['alpha'] + x * p['gamma']) @ self.design(p['lam']).T
        nw = len(self.weeks)
        return pd.DataFrame({m: mu[j * nw:(j + 1) * nw] for j, m in enumerate(self.measures)}, index = pd.Index(self.weeks, name = 'Week'))
