"""Shared helpers for the longitudinal notebooks: LME estimates vs observed means, asymmetry, paired t-tests.

Lesions are flipped to the right hemisphere, so region suffix L = contralesional and R = ipsilesional.
"""
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
import smarts_cerebellum.globals as gl

SIDE_COLOURS = {'contralesional': 'red', 'ipsilesional': 'blue'}
AI_COLOUR = 'orchid'
SUFFIX_TO_SIDE = {'L': 'contralesional', 'R': 'ipsilesional'}


def load_lme(path):
    """LME estimates, one row per region and week (the LME output repeats each row per subject)."""
    lme = pd.read_csv(path, sep = '\t')
    lme = lme.groupby(['regionname', 'Week'], as_index = False)[['beta', 'se']].first()
    lme['side'] = lme['regionname'].str[-1].map(SUFFIX_TO_SIDE)
    return lme.sort_values('Week').reset_index(drop = True)


def asymmetry_index(obs, value = 'mean'):
    """(contra - ipsi) / (contra + ipsi) per subject and week."""
    wide = obs.pivot(index = ['subj_id', 'Week'], columns = 'side', values = value)
    ai = (wide['contralesional'] - wide['ipsilesional']) / (wide['contralesional'] + wide['ipsilesional'])
    return ai.rename('asymmetry_index').dropna().reset_index()


def fit_ai_lme(obs_ai, value = 'asymmetry_index'):
    """LME on the asymmetry index, same model as roi_lme.fit_lme: y ~ 0 + Week (categorical), random intercept per subject."""
    df = obs_ai[['subj_id', 'Week', value]].rename(columns = {value: 'y'}).dropna()
    df = df[~df.subj_id.isin(gl.bad)].assign(Week = lambda d: d['Week'].astype(str))
    fit = smf.mixedlm('y ~ 0 + Week', data = df, groups = 'subj_id').fit(maxiter = 400)
    fe = fit.fe_params
    out = pd.DataFrame({'Week': [int(k[len('Week['):-1]) for k in fe.index], 'beta': fe.to_numpy(), 'se': fit.bse_fe.to_numpy()})
    return out.sort_values('Week').reset_index(drop = True)


def plot_by_side(ax, lme, obs, value = 'mean'):
    """LME estimates (solid, ± SE) and observed means (dashed) for each hemisphere."""
    for side, colour in SIDE_COLOURS.items():
        est = lme[lme.side == side]
        mean = obs[obs.side == side].groupby('Week')[value].mean()
        ax.errorbar(est['Week'], est['beta'], yerr = est['se'], fmt = '-o', linewidth = 2, color = colour, label = side)
        ax.plot(mean.index, mean.values, linestyle = '--', linewidth = 2, color = colour)
    ax.set_xticks(gl.weeks)
    ax.set_xlabel('Week')


def plot_asymmetry(ax, obs_ai, lme_ai = None):
    """Asymmetry index: LME estimates (solid, ± SE) and observed means (dashed), or observed mean ± SEM without an LME."""
    mean = obs_ai.groupby('Week')['asymmetry_index'].agg(['mean', 'sem'])
    if lme_ai is None:
        ax.errorbar(mean.index, mean['mean'], yerr = mean['sem'], fmt = '-o', linewidth = 2, color = AI_COLOUR, label = 'observed (± SEM)')
    else:
        ax.errorbar(lme_ai['Week'], lme_ai['beta'], yerr = lme_ai['se'], fmt = '-o', linewidth = 2, color = AI_COLOUR, label = 'estimated')
        ax.plot(mean.index, mean['mean'], linestyle = '--', linewidth = 2, color = AI_COLOUR, label = 'observed')
    ax.axhline(y = 0, linestyle = '--', color = 'k', linewidth = 1)
    ax.set_xticks(gl.weeks)
    ax.set_xlabel('Week')
    ax.set_ylabel('asymmetry index')


def paired_ttest(df, value, by, a, b):
    """Paired t-test of `value` between levels a and b of column `by`, matched on subj_id (a - b)."""
    wide = df.pivot(index = 'subj_id', columns = by, values = value)[[a, b]].dropna()
    t, p = stats.ttest_rel(wide[a], wide[b])
    return {'t': t, 'p': p, 'n': len(wide)}


def side_ttests(obs, value = 'mean'):
    """Contralesional vs ipsilesional at each week (t > 0: contra > ipsi)."""
    return pd.DataFrame([{'Week': w, **paired_ttest(obs[obs.Week == w], value, 'side', 'contralesional', 'ipsilesional')}
                         for w in gl.weeks])


def week_ttests(df, value = 'mean'):
    """Consecutive weeks within subjects (t > 0: earlier week > later week). Pass data for one region only."""
    return pd.DataFrame([{'weeks': f'{w1} vs {w2}', **paired_ttest(df, value, 'Week', w1, w2)}
                         for w1, w2 in zip(gl.weeks, gl.weeks[1:])])


def onesample_ttests(df, value = 'asymmetry_index'):
    """`value` against 0 at each week."""
    rows = []
    for w in gl.weeks:
        x = df.loc[df.Week == w, value].dropna()
        t, p = stats.ttest_1samp(x, popmean = 0)
        rows.append({'Week': w, 't': t, 'p': p, 'n': len(x)})
    return pd.DataFrame(rows)


def add_baseline(df, outcome, keys = 'subj_id', week = 0):
    """Add each subject's `outcome` at `week` as column `{outcome}_W{week}`, and drop the rows of that week.

    `keys` (a column or list of columns) identifies whose baseline it is, e.g. ['subj_id', 'measure'] for stacked
    outcomes. Subjects without a value at `week` are dropped.
    """
    keys = [keys] if isinstance(keys, str) else list(keys)
    base = df.loc[df['Week'] == week, keys + [outcome]].rename(columns = {outcome: f'{outcome}_W{week}'})
    if base.duplicated(keys).any():
        raise ValueError(f'more than one {outcome} value at Week {week} for some of {keys}')
    return df[df['Week'] != week].merge(base, on = keys)


def week_interaction_lme(df, outcome, predictor, group = 'subj_id', alternative = 'two-sided', baseline = False):
    """Does a per-subject `predictor` relate to `outcome` differently across weeks?

    full:    outcome ~ 0 + C(Week) + C(Week):predictor   (one predictor beta per week)
    reduced: outcome ~ C(Week) + predictor               (same predictor beta at every week)
    Both with a random intercept per subject. The likelihood-ratio test (ML fits) of full vs reduced is the single
    test of the hypothesis; per-week betas and their contrasts vs the first week come from the REML fit.
    Per-week beta p-values are Wald z-tests; `alternative` ('two-sided', 'less', 'greater') sets their tail
    (H1: beta < 0 for 'less'). The contrasts vs the first week and the LRT stay two-sided.
    baseline = True adjusts for the outcome at Week 0 (`add_baseline`): Week 0 rows become the covariate
    `{outcome}_W0` and leave the outcome, both models gain C(Week):{outcome}_W0 (one baseline slope per week),
    and the contrasts are against the first remaining week (column `diff_vs_W{first week}`).
    Returns (lrt dict, per-week beta DataFrame).
    """
    import numpy as np
    import statsmodels.formula.api as smf

    df = df[[group, 'Week', outcome, predictor]].dropna()
    base = ''
    if baseline:
        df = add_baseline(df, outcome, group)
        base = f' + C(Week):{outcome}_W0'
    f_full = f'{outcome} ~ 0 + C(Week){base} + C(Week):{predictor}'
    f_red = f'{outcome} ~ C(Week){base} + {predictor}'
    full_ml = smf.mixedlm(f_full, df, groups = group).fit(reml = False)
    red_ml = smf.mixedlm(f_red, df, groups = group).fit(reml = False)
    chi2 = 2 * (full_ml.llf - red_ml.llf)
    lrt_df = len(full_ml.fe_params) - len(red_ml.fe_params)
    full = smf.mixedlm(f_full, df, groups = group).fit(reml = True)
    lrt = {'outcome': outcome, 'predictor': predictor, 'baseline': baseline, 'chi2': chi2, 'df': lrt_df, 'p': stats.chi2.sf(chi2, lrt_df),
           'n_subj': df[group].nunique(), 'n_obs': len(df), 'converged': full.converged and full_ml.converged and red_ml.converged}

    fe = full.fe_params
    cov = full.cov_params().loc[fe.index, fe.index]
    weeks = sorted(df['Week'].unique())
    name = lambda w: f'C(Week)[{w}]:{predictor}'
    w0 = name(weeks[0])
    tail = {'two-sided': lambda z: 2 * stats.norm.sf(abs(z)), 'less': stats.norm.cdf, 'greater': stats.norm.sf}[alternative]
    rows = []
    for w in weeks:
        b, se = fe[name(w)], np.sqrt(cov.loc[name(w), name(w)])
        row = {'Week': w, 'beta': b, 'se': se, 'p': tail(b / se)}
        if w != weeks[0]:
            d = b - fe[w0]
            d_se = np.sqrt(cov.loc[name(w), name(w)] + cov.loc[w0, w0] - 2 * cov.loc[name(w), w0])
            row.update({f'diff_vs_W{weeks[0]}': d, 'diff_se': d_se, 'diff_p': 2 * stats.norm.sf(abs(d / d_se))})
        rows.append(row)
    return lrt, pd.DataFrame(rows)


def plot_week_betas(ax, beta_df, colour, label = None, dx = 0):
    """Per-week predictor betas ± SE from week_interaction_lme."""
    ax.errorbar(beta_df['Week'] + dx, beta_df['beta'], yerr = beta_df['se'], fmt = '-o', linewidth = 2,
                color = colour, label = label)
    ax.axhline(y = 0, linestyle = '--', color = 'k', linewidth = .8)
    ax.set_xticks(gl.weeks)
    ax.set_xlabel('Week')


def measure_comparison_lme(df, measures, predictor, group = 'subj_id', baseline = False):
    """Do two outcomes relate to a per-subject `predictor` with different betas?

    The outcomes (columns `measures`, same units) are stacked into one `score` column, labelled by `measure`.
    Each measure x week cell gets its own intercept; the subject has a random intercept per measure (correlated),
    so the within-subject correlation between the two measures is modelled.
      per-week: score ~ 0 + C(cell) + C(cell):predictor      (beta per measure and week)
      constant: score ~ 0 + C(cell) + C(measure):predictor   (beta per measure, same at every week)
      shared:   score ~ 0 + C(cell) + predictor              (one beta for both measures)
    LRTs (ML fits):
      'week'    per-week vs constant: do the betas change across weeks?
      'measure' constant vs shared:   do the (time-constant) betas differ between measures?
    Betas come from REML fits. Both the per-week and the constant fit also give the difference between the two
    measures' betas (rows labelled 'a - b'; Wald z, two-sided).
    baseline = True adjusts each measure for its own value at Week 0 (`add_baseline`): Week 0 rows become the
    covariate `score_W0` and leave the outcome, and all three models gain C(cell):score_W0 (one baseline slope per
    measure and week).
    Returns (lrt DataFrame, per-week beta DataFrame, constant beta DataFrame).
    """
    import numpy as np
    import statsmodels.formula.api as smf

    a, b = measures
    long = (df.melt(id_vars = [group, 'Week', predictor], value_vars = list(measures), var_name = 'measure', value_name = 'score')
              .dropna())
    base = ''
    if baseline:
        long = add_baseline(long, 'score', [group, 'measure'])
        base = ' + C(cell):score_W0'
    long['cell'] = long['measure'] + '_' + long['Week'].astype(str)

    def fit(rhs, reml):
        return smf.mixedlm(f'score ~ 0 + C(cell){base} + {rhs}', long, groups = group, re_formula = '~0 + C(measure)').fit(reml = reml)

    ml = {k: fit(rhs, False) for k, rhs in [('per-week', f'C(cell):{predictor}'), ('constant', f'C(measure):{predictor}'), ('shared', predictor)]}
    rows = []
    for test, (f, r) in {'week': ('per-week', 'constant'), 'measure': ('constant', 'shared')}.items():
        chi2 = 2 * (ml[f].llf - ml[r].llf)
        lrt_df = len(ml[f].fe_params) - len(ml[r].fe_params)
        rows.append({'test': test, 'full': f, 'reduced': r, 'chi2': chi2, 'df': lrt_df, 'p': stats.chi2.sf(chi2, lrt_df),
                     'converged': ml[f].converged and ml[r].converged})
    lrt = pd.DataFrame(rows)
    lrt.attrs.update({'baseline': baseline, 'n_subj': long[group].nunique(), 'n_obs': long[[group, 'Week']].drop_duplicates().shape[0]})

    wald = lambda est, se: 2 * stats.norm.sf(abs(est / se))

    full = fit(f'C(cell):{predictor}', True)
    fe, cov = full.fe_params, full.cov_params()
    weeks = sorted(long['Week'].unique())
    week_rows = []
    for m in measures:
        for w in weeks:
            n = f'C(cell)[{m}_{w}]:{predictor}'
            se = np.sqrt(cov.loc[n, n])
            week_rows.append({'measure': m, 'Week': w, 'beta': fe[n], 'se': se, 'p': wald(fe[n], se)})
    for w in weeks:  # per-week difference between the two measures' betas
        na, nb = (f'C(cell)[{m}_{w}]:{predictor}' for m in measures)
        d, d_se = fe[na] - fe[nb], np.sqrt(cov.loc[na, na] + cov.loc[nb, nb] - 2 * cov.loc[na, nb])
        week_rows.append({'measure': f'{a} - {b}', 'Week': w, 'beta': d, 'se': d_se, 'p': wald(d, d_se)})

    const = fit(f'C(measure):{predictor}', True)
    fe, cov = const.fe_params, const.cov_params()
    na, nb = (f'C(measure)[{m}]:{predictor}' for m in measures)
    const_rows = [{'measure': m, 'beta': fe[n], 'se': np.sqrt(cov.loc[n, n]), 'p': wald(fe[n], np.sqrt(cov.loc[n, n]))}
                  for m, n in zip(measures, (na, nb))]
    d, d_se = fe[na] - fe[nb], np.sqrt(cov.loc[na, na] + cov.loc[nb, nb] - 2 * cov.loc[na, nb])
    const_rows.append({'measure': f'{a} - {b}', 'beta': d, 'se': d_se, 'p': wald(d, d_se)})
    return lrt, pd.DataFrame(week_rows), pd.DataFrame(const_rows)
