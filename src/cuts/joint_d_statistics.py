"""Source-aware conditional Joint D refits and covariance arithmetic.

No archive readers or scientific reference values live here. Callers own source
admission, geometry, model configuration and stable population identities.
"""
from copy import deepcopy
import math
import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares
from joint_d_fit import fit_joint_d, PIONS, LAMBDA, SIGMA

MODELS = ("nominal_1.0", "W01", "W11", "L27")
EXPERIMENTAL = ("physical_pion", "kaon_pre_pion")


class StatisticsUnavailable(ValueError):
    """A required identity, common support or covariance invariant failed."""


class WeightedHistogram:
    """Weighted histogram protocol, preserving normal bins and both flows."""
    def __init__(self, edges, values, variances=None, name="joint_d"):
        self.edges = np.asarray(edges, float).copy()
        self.values = np.asarray(values, float).copy()
        self.variances = (np.zeros_like(self.values) if variances is None
                          else np.asarray(variances, float).copy())
        self.name = name
        if (self.edges.ndim != 1 or not np.isfinite(self.edges).all()
                or (np.diff(self.edges) <= 0).any()
                or self.values.shape != (len(self.edges)+1,)
                or self.variances.shape != self.values.shape
                or not np.isfinite(self.values).all()
                or not np.isfinite(self.variances).all() or (self.variances < 0).any()):
            raise StatisticsUnavailable("invalid weighted histogram moments/edges")
    def GetNbinsX(self): return len(self.edges)-1
    def GetBinContent(self, i): return float(self.values[i])
    def GetBinError(self, i): return math.sqrt(float(self.variances[i]))
    def GetBinCenter(self, i): return float((self.edges[i-1]+self.edges[i])/2)
    def GetXaxis(self): return self
    def GetXmin(self): return float(self.edges[0])
    def GetXmax(self): return float(self.edges[-1])
    def GetBinLowEdge(self, i): return float(self.edges[i-1])
    def FindBin(self, x): return int(np.searchsorted(self.edges, x, side="right"))
    def SetBinContent(self, i, value): self.values[i] = value
    def SetBinError(self, i, value): self.variances[i] = value*value
    def Integral(self): return float(self.values[1:-1].sum())
    def Clone(self, name): return WeightedHistogram(self.edges, self.values, self.variances, name)
    def Reset(self): self.values.fill(0); self.variances.fill(0)
    def Add(self, other, scale=1.):
        if not np.array_equal(self.edges, other.edges):
            raise StatisticsUnavailable("histogram edge mismatch")
        self.values += scale*other.values
        self.variances += scale*scale*other.variances
    def Scale(self, scale): self.values *= scale; self.variances *= scale*scale
    def GetName(self): return self.name


def event_keys(population):
    """Original source/tree/entry, shared across every occurrence and role."""
    for field in ("source", "tree", "entry", "w"):
        if field not in population:
            raise StatisticsUnavailable("missing original event identity: "+field)
    n = len(population["w"])
    if any(np.asarray(population[f]).shape != (n,) for f in ("source", "tree", "entry")):
        raise StatisticsUnavailable("event identity length mismatch")
    result = []
    for source, tree, entry in zip(population["source"], population["tree"], population["entry"]):
        if not str(source) or not str(tree) or int(entry) != entry or entry < 0:
            raise StatisticsUnavailable("invalid original event identity")
        result.append((str(source), str(tree), int(entry)))
    return result


def shared_event_draw(populations, rng):
    """Draw once per physical event. Duplicate occurrences reuse multiplicity.

    Sorted keys make the runtime law independent of role and projection order.
    This runtime schedule is distinct from the archived ordered-role schedule.
    """
    keys = {role: event_keys(pop) for role, pop in populations.items()}
    original = sorted(set(key for rows in keys.values() for key in rows))
    draws = dict(zip(original, rng.poisson(1, len(original))))
    return {role: np.asarray([draws[k] for k in rows], dtype=np.int64)
            for role, rows in keys.items()}


def ordered_conditional_draw(populations, order, sizes, rng):
    """Reviewed historical conditional law, explicitly selected for replay.

    Experimental source/tree/entry duplicates share a draw. The archive lacks
    original MC tree fields; its MC row order is conditional input authority,
    never a fabricated runtime original identity. Reject experimental cross-role
    overlap because that archived role-stratified law cannot represent it.
    """
    seen = set()
    result = {}
    for role in order:
        pop = populations[role]
        q = rng.poisson(1, int(sizes[role]))
        if role in EXPERIMENTAL:
            keys = event_keys(pop)
            if seen.intersection(keys):
                raise StatisticsUnavailable("archived schedule has cross-role original-event overlap")
            seen.update(keys)
            records = np.rec.fromarrays([pop[f] for f in ("source", "tree", "entry")],
                                        names=["source", "tree", "entry"])
            unique, inverse = np.unique(records, return_inverse=True)
            if len(unique) != len(q):
                raise StatisticsUnavailable("archived unique original-event count mismatch")
            result[role] = q[inverse]
        else:
            if len(q) != len(pop["w"]):
                raise StatisticsUnavailable("archived MC row count mismatch")
            result[role] = q
    return result


def effective_poisson_sigma(values, variances, rng):
    values, variances = np.asarray(values, float), np.asarray(variances, float)
    if (values.shape != variances.shape or not np.isfinite(values).all()
            or not np.isfinite(variances).all() or (values < 0).any()
            or (variances < 0).any() or ((values > 0) != (variances > 0)).any()):
        raise StatisticsUnavailable("invalid conditional Sigma parent moments")
    rate = np.divide(values**2, variances, out=np.zeros_like(values), where=variances > 0)
    factor = np.divide(variances, values, out=np.zeros_like(values), where=values > 0)
    counts = rng.poisson(rate)
    return counts*factor, counts*factor**2


def weighted_histogram(population, edges, multiplicity, name):
    w = np.asarray(population["w"], float)
    bins = np.asarray(population["bins"])
    m = np.asarray(multiplicity, float)
    if (m.shape != w.shape or bins.shape != w.shape or not np.isfinite(w).all()
            or not np.isfinite(m).all() or (m < 0).any() or (m != np.floor(m)).any()
            or (bins != bins.astype(int)).any() or ((bins < 0) | (bins > len(edges))).any()):
        raise StatisticsUnavailable("invalid weighted population/draw")
    return WeightedHistogram(edges,
        np.bincount(bins.astype(int), weights=w*m, minlength=len(edges)+1),
        np.bincount(bins.astype(int), weights=w*w*m, minlength=len(edges)+1), name)


def refit_parent(operand, multiplicity, sigma_moments, owners, *, model="nominal_1.0"):
    """Refit preliminary neutron, data-derived gauge, certified control and signal.

    Rebuild aligned MC shapes from the SAME realization used by application and
    Lambda reference. No frozen amplitudes or independent denominator draw.
    """
    from pion_component_subtraction import (
        apply_joint_d_candidate_parent, joint_d_candidate_digest)
    edges = np.asarray(operand["binding"]["mm_edges"], float)
    populations = {**operand["populations"], **operand["raw_pion_populations"]}
    if set(multiplicity) != set(populations):
        raise StatisticsUnavailable("draw role set mismatch")
    hs = {role: weighted_histogram(populations[role], edges, multiplicity[role], role)
          for role in populations}
    shapes = {}
    alignment = operand["alignment"]
    config = alignment["resolved_config"]
    for name in PIONS:
        h = hs[name].Clone(name)
        if h.Integral() <= 0:
            return dict(available=False, reason="empty fluctuated pion template: "+name)
        h.Scale(1/h.Integral())
        shapes[name] = owners["build_shifted_template_histogram"](
            h, alignment["components"][name]["total_shift_gev"],
            "positive_moves_peak_higher_mm", name,
            interpolation_mode=config["interpolation_mode"],
            renormalize=config["renormalize_shifted_templates"])[0]
    lh = hs["klambda_simc"].Clone("lambda_reference_shape")
    sv, sv2 = sigma_moments
    sg = WeightedHistogram(edges, sv, sv2, "genuine_sigma")
    if min(lh.Integral(), sg.Integral()) <= 0:
        return dict(available=False, reason="empty fluctuated hyperon template")
    lh.Scale(1/lh.Integral()); sg.Scale(1/sg.Integral())
    fit = fit_joint_d(hs["physical_pion"], hs["kaon_pre_pion"], shapes, lh, sg,
                     owners=owners, **operand["parameters"][model])
    if not fit["available"]:
        return dict(available=False, reason=fit["failure_reason"], fit=fit)
    application = {}
    for role, pop in operand["populations"].items():
        application[role] = dict(pop, multiplicity=multiplicity[role])
    raw = np.asarray(operand["sigma_raw"]["values"], float)
    composition = np.divide(raw, raw.sum(axis=0), out=np.zeros_like(raw), where=raw.sum(axis=0) > 0)
    parent = dict(estimator="Joint D/W03/F120", production_admitted=False,
        population_fingerprint=joint_d_candidate_digest(application),
        sigma_raw=dict(values=composition*sv), models={m: fit for m in MODELS})
    spectra = apply_joint_d_candidate_parent(parent, application)[model]
    return dict(available=True, reason="defined constrained proposal", fit=fit, spectra=spectra)


def window_vector(result, window, field="Liso"):
    if not result["available"]:
        return None
    return np.sum(result["spectra"][field][:, window], axis=1)


def common_covariance(draws, keys, *, validity=None):
    """Sample covariance on ONE common support, without pairwise deletion/repair."""
    draws = np.asarray(draws, float)
    if draws.ndim != 2 or len(keys) != draws.shape[1] or len(set(map(str, keys))) != len(keys):
        raise StatisticsUnavailable("covariance key/order mismatch")
    common = np.isfinite(draws).all(axis=1)
    if validity is not None:
        validity = np.asarray(validity, bool)
        if validity.shape != draws.shape:
            raise StatisticsUnavailable("draw validity shape mismatch")
        common &= validity.all(axis=1)
    if common.sum() < 2:
        raise StatisticsUnavailable("fewer than two common valid realizations")
    cov = np.atleast_2d(np.cov(draws[common], rowvar=False, ddof=1))
    return dict(keys=tuple(keys), common=common, count=int(common.sum()),
                covariance=cov, rank=int(np.linalg.matrix_rank(cov)),
                mean=draws[common].mean(axis=0))


def combine_strata(strata, *, retained=True):
    """Exact ratio pushforward of independent empirical joint source strata.

    Every Cartesian combination of common valid source draws has equal weight.
    This explicitly CONDITIONAL independence inference never pairs unrelated draw
    IDs or asserts unknown physical cross-setting covariance is measured zero.
    Numerator/denominator share the original Lambda-MC draw within each stratum.
    """
    from itertools import product, islice
    if not strata: raise StatisticsUnavailable("no matching contributors")
    keys=tuple(strata[0]["keys"]); n=len(keys)
    numerator=np.zeros(n); denominator=np.zeros(n)
    contributors=[[] for _ in keys]; empirical=[]; source_support=[]; seen=set()
    for s in strata:
        if tuple(s["keys"])!=keys: raise StatisticsUnavailable("stratum key/grid/order mismatch")
        original=set(map(tuple,s.get("event_keys",())))
        if seen.intersection(original):
            raise StatisticsUnavailable("overlapping original events require a common cross-stratum draw stream")
        seen.update(original)
        use=np.asarray(s["retained"] if retained else s["valid"],bool)
        if use.shape!=(n,) or (use & ~np.asarray(s["valid"],bool)).any():
            raise StatisticsUnavailable("contributor mask/unavailable state mismatch")
        data,simc=np.asarray(s["data"],float),np.asarray(s["simc"],float)
        if data.shape!=(n,) or simc.shape!=(n,) or not np.isfinite(data[use]).all() or not np.isfinite(simc[use]).all():
            raise StatisticsUnavailable("invalid selected central yield")
        numerator[use]+=data[use];denominator[use]+=simc[use]
        for j in np.flatnonzero(use): contributors[j].append(s["stratum_id"])
        ids=np.flatnonzero(use)
        if not len(ids): continue
        dd=np.asarray(s["data_draws"],float); mm=np.asarray(s["simc_draws"],float)
        if dd.ndim!=2 or mm.shape!=dd.shape or dd.shape[1]!=n:
            raise StatisticsUnavailable("joint stratum realization geometry mismatch")
        common=np.isfinite(dd[:,ids]).all(axis=1)&np.isfinite(mm[:,ids]).all(axis=1)
        if common.sum()<2: raise StatisticsUnavailable("fewer than two common valid stratum realizations")
        d=np.zeros((common.sum(),n));m=np.zeros_like(d)
        d[:,ids]=dd[common][:,ids];m[:,ids]=mm[common][:,ids]
        empirical.append((d,m));source_support.append(dict(stratum=s["stratum_id"],common_draw_ids=np.flatnonzero(common)))
    valid=np.asarray([bool(c) for c in contributors])&np.isfinite(denominator)&(denominator>0)
    ratio=np.full(n,np.nan);ratio[valid]=numerator[valid]/denominator[valid]
    ids=np.flatnonzero(valid)
    if not len(ids): raise StatisticsUnavailable("no defined combined ratio cells")
    combinations=product(*(range(len(d)) for d,m in empirical))
    count=0;mean=np.zeros(len(ids));moment=np.zeros((len(ids),len(ids)));unavailable=0
    while True:
        batch=list(islice(combinations,4096))
        if not batch: break
        d=np.zeros((len(batch),n));m=np.zeros_like(d)
        for j,(sd,sm) in enumerate(empirical):
            index=np.asarray([row[j] for row in batch])
            d+=sd[index];m+=sm[index]
        common=np.isfinite(d[:,ids]).all(axis=1)&np.isfinite(m[:,ids]).all(axis=1)&(m[:,ids]>0).all(axis=1)
        unavailable+=int((~common).sum())
        r=d[common][:,ids]/m[common][:,ids]
        k=len(r)
        if not k: continue
        local=r.mean(axis=0);centered=r-local;local_moment=centered.T@centered
        delta=local-mean;total=count+k
        moment+=local_moment+np.outer(delta,delta)*(count*k/total)
        mean+=delta*(k/total);count=total
    if count<2: raise StatisticsUnavailable("fewer than two common valid combined realizations")
    covariance=np.full((n,n),np.nan);covariance[np.ix_(ids,ids)]=moment/(count-1)
    return dict(keys=keys,data=numerator,simc=denominator,ratio=ratio,valid=valid,
        contributors=contributors,covariance=covariance,common_count=count,
        unavailable_combinations=unavailable,source_support=source_support,
        uncertainty_interpretation="conditional independent empirical strata; exact nonlinear ratio pushforward; physical cross-stratum covariance unavailable")


def transform_cross_section(ratio, covariance, factors):
    ratio, factors, covariance = map(lambda x: np.asarray(x,float), (ratio,factors,covariance))
    if (ratio.ndim != 1 or factors.shape != ratio.shape or covariance.shape != (len(ratio),)*2
            or not all(np.isfinite(x).all() for x in (ratio,factors,covariance))):
        raise StatisticsUnavailable("invalid matched cross-section factors/order")
    return factors*ratio, factors[:,None]*covariance*factors[None,:]


def fit_lt_covariance(phi_degrees, epsilon, values, covariance, *, mode="traditional", initial=None):
    """Existing Rosenbluth parameterization with full-covariance residuals.

    Degrees are physical phi. No phase rotation or covariance diagonal fallback.
    External point-to-point and normalization systematics do not enter this fit.
    """
    phi, eps, values, cov = map(lambda x: np.asarray(x,float),
                              (phi_degrees,epsilon,values,covariance))
    n = len(values)
    if (phi.shape != (n,) or eps.shape != (n,) or cov.shape != (n,n) or n <= 4
            or not all(np.isfinite(x).all() for x in (phi,eps,values,cov))
            or ((eps < 0) | (eps > 1)).any()
            or not np.allclose(cov,cov.T,rtol=0,atol=32*np.finfo(float).eps*max(1.,float(np.max(abs(cov)))))):
        raise StatisticsUnavailable("invalid LT keyed input/support")
    if np.linalg.matrix_rank(cov) != n:
        raise StatisticsUnavailable("singular LT covariance")
    try: chol = np.linalg.cholesky(cov)
    except np.linalg.LinAlgError as exc: raise StatisticsUnavailable("nonpositive LT covariance") from exc
    phi = np.deg2rad(phi)
    # Same coefficient convention as LT_sep_x_fun in the existing fit owner.
    design = np.column_stack((np.ones(n),eps,
        np.sqrt(2*eps*(1+eps))*np.cos(phi),eps*np.cos(2*phi)))
    if np.linalg.matrix_rank(design) != 4:
        raise StatisticsUnavailable("rank-deficient Rosenbluth design")
    if mode not in ("traditional","cauchy"):
        raise StatisticsUnavailable("unsupported Rosenbluth parameterization")
    def physical(p):
        return (np.array([p[0],p[1],p[2]*np.sqrt(p[0]*p[1]),p[3]*p[0]])
                if mode == "cauchy" else p)
    def residual(p): return solve_triangular(chol,design@physical(p)-values,lower=True)
    lower = [.001,.001,-.999,-.999] if mode == "cauchy" else [.001,.001,-1e3,-1e3]
    upper = [1e3,1e3,.999,.999] if mode == "cauchy" else [1e3]*4
    p0 = [1.,1.,0.,0.] if initial is None else initial
    fit = least_squares(residual,p0,bounds=(lower,upper),xtol=1e-12,ftol=1e-12,gtol=1e-12)
    positivity_refit=False
    if mode=="cauchy":
        sample_phi=np.deg2rad(np.tile([0.,90.,180.,270.],2))
        sample_eps=np.repeat([eps.min(),eps.max()],4)
        sample=np.column_stack((np.ones(8),sample_eps,np.sqrt(2*sample_eps*(1+sample_eps))*np.cos(sample_phi),sample_eps*np.cos(2*sample_phi)))
        if np.min(sample@physical(fit.x))<0:
            # Existing check_sigma_positive: tighten BOTH rho limits by .90
            # and refit ONCE, with the same residual/covariance. No GOF switch.
            lower[2:]=[value*.90 for value in lower[2:]]
            upper[2:]=[value*.90 for value in upper[2:]]
            fit=least_squares(residual,np.clip(fit.x,lower,upper),bounds=(lower,upper),xtol=1e-12,ftol=1e-12,gtol=1e-12)
            positivity_refit=True
            if np.min(sample@physical(fit.x))<0:
                raise StatisticsUnavailable("negative cross section after existing positivity refit")
    if not fit.success or np.linalg.matrix_rank(fit.jac) != 4:
        raise StatisticsUnavailable("unsupported LT solve/rank")
    if np.any(fit.active_mask):
        raise StatisticsUnavailable("active-bound LT statistical covariance unavailable")
    pcov = np.linalg.inv(fit.jac.T@fit.jac)
    # Transform fitted rho parameters to physical LT/TT coefficients.
    jac = np.eye(4)
    if mode == "cauchy":
        t,l,r,s = fit.x
        jac[2] = [r*.5*np.sqrt(l/t),r*.5*np.sqrt(t/l),np.sqrt(t*l),0.]
        jac[3] = [s,0.,0.,t]
    return dict(parameters=fit.x,coefficients=physical(fit.x),
                covariance=jac@pcov@jac.T,parameter_covariance=pcov,
                influence=jac@pcov@fit.jac.T@solve_triangular(chol,np.eye(n),lower=True),
                active_bounds=fit.active_mask,ndof=n-4,chi2=float(fit.fun@fit.fun),
                mode=mode,positivity_refit=positivity_refit,statistical_scope="conditional; external systematics separate")


def parent_ensembles(operand, owners, *, order, sizes, rng, sigma_rng, draws=128,
                     schedule="runtime_shared_original_event"):
    """Yield paired U3/U5 refits, preserving unavailable draws and their reasons.

    The caller owns the parent order/RNG advances. Yielding preserves the full
    provenance/validity of every refit without retaining all fitted histograms.
    """
    if not isinstance(draws, int) or draws < 2:
        raise StatisticsUnavailable("at least two explicitly configured draws required")
    populations = {**operand["populations"], **operand["raw_pion_populations"]}
    if set(order) != set(populations):
        raise StatisticsUnavailable("source order differs from population roles")
    one = {role: np.ones(len(pop["w"]), dtype=np.int64) for role,pop in populations.items()}
    raw = operand["sigma_raw"]
    rv = np.asarray(raw["values"]).sum(axis=0)
    r2 = np.asarray(raw["variances"]).sum(axis=0)
    for draw in range(draws):
        if schedule == "archived_conditional_ordered_roles":
            pair = ordered_conditional_draw(populations, order, sizes, rng)
        elif schedule == "runtime_shared_original_event":
            pair = shared_event_draw(populations, rng)
        else:
            raise StatisticsUnavailable("unknown draw schedule")
        sv, sv2 = effective_poisson_sigma(rv,r2,sigma_rng)
        for mode in ("U3","U5"):
            mult = {role: (pair[role] if mode == "U5" or role in EXPERIMENTAL else one[role])
                    for role in order}
            result = refit_parent(operand,mult,(rv,r2) if mode == "U3" else (sv,sv2),owners)
            yield dict(ensemble=mode, draw=draw, result=result,
                       schedule=schedule, multiplicity=mult,
                       sigma_scope="conditional parent-MM effective Poisson; fixed child composition")


