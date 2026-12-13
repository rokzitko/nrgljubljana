"""Symmetry-resolved strip matching and same-parity infrared fits."""

import math
from collections import defaultdict
from fractions import Fraction

import numpy as np
from scipy.optimize import least_squares, linear_sum_assignment


def targets(states, limit):
    sectors = defaultdict(dict)
    for s in states:
        if s.gap > limit:
            continue
        group = sectors[s.spin, s.bath].setdefault(s.gap, [])
        group.append(s)
    return sectors


def match_sector(energies, predicted, tolerance):
    """Maximum cardinality, then minimum squared residual, with a hard gate.

    Slots represent copies, not magnetic substates. Assignments to slots
    with identical dimension and irrep have no observable parent ordering.
    """
    slots = [gap for gap, states in predicted.items() for _ in range(sum(s.copies for s in states))]
    n, m = len(energies), len(slots)
    assignments = {}
    if n and m:
        delta = np.asarray(energies)[:, None] - np.array(slots, dtype=float)
        cost = np.where(abs(delta) <= tolerance, (delta/tolerance)**2, np.inf)
        dummy = np.full((n, n), min(n, m)+1.)
        rows, cols = linear_sum_assignment(np.hstack((cost, dummy)))
        assignments = {i: slots[j] for i, j in zip(rows, cols) if j < m}
    found = defaultdict(list)
    result = []
    for i, energy in enumerate(energies):
        gap = assignments.get(i)
        if gap is None:
            result.append(dict(status="unmatched", measured=energy, gap="", residual=None,
                               parents="", expected=0, alternatives=""))
        else:
            found[gap].append(energy)
    for gap, states in predicted.items():
        count = sum(s.copies for s in states)
        parents = ";".join(f"{s.primary_spin},{s.a},{s.grade}:{s.copies}" for s in states)
        common = dict(gap=str(gap), parents=parents, expected=count)
        for energy in found[gap]:
            other = [str(g) for g in predicted if g != gap and abs(energy-float(g)) <= tolerance]
            competing = any(i not in assignments and abs(v-float(gap)) <= tolerance for i, v in enumerate(energies))
            status = "ambiguous" if other or competing else "shared" if count > 1 else "matched"
            result.append(dict(**common, status=status, measured=energy, residual=energy-float(gap),
                               alternatives=";".join(other)))
        for _ in range(count-len(found[gap])):
            result.append(dict(**common, status="missing", measured=None, residual=None, alternatives=""))
    return result


def match_run(run, parity_targets, limit, tolerance):
    rows, coverage = [], []
    for n, shell in sorted(run.shells.items()):
        scale = run.strip_scale(n)
        if scale is None:
            continue
        ground = min(e for e, _, _ in shell)
        measured = defaultdict(list)
        top = (max(e for e, _, _ in shell)-ground)/scale
        for e, j, bath in shell:
            energy = (e-ground)/scale
            if energy <= limit+tolerance:
                measured[j, bath].append(energy)
        odd = bool((n+1)%2)
        coverage.append(dict(shell=n, sites=n+1, parity="odd" if odd else "even", free_scale=scale,
                             shell_scale=run.seed_scale*run.lam**(-n/2), recorded_max=top,
                             recorded_multiplets=len(shell)))
        sectors = parity_targets[odd]
        for j, bath in sorted(measured.keys() | sectors.keys()):
            predicted = {g: s for g, s in sectors.get((j, bath), {}).items() if float(g) <= top+tolerance}
            entries = match_sector(sorted(measured[j, bath]), predicted, tolerance)
            for entry in entries:
                rows.append(dict(shell=n, parity=coverage[-1]["parity"], spin2=j, dynkin=",".join(map(str, bath)), **entry))
    if not coverage:
        raise ValueError("No shell long enough to calibrate the strip energy")
    return rows, coverage


def fit_window(shells, values, lam, exponent, logarithmic, quadratic=False):
    """Return the extrapolated gap, correction exponent, RMS and model.

    In the underscreened case the leading running coupling is 1/log(D0/D);
    the log origin is fixed at the seed, rather than fitted on short windows.
    """
    y = np.asarray(values, dtype=float)
    logd = -np.asarray(shells)*math.log(lam)/2
    if logarithmic:
        if any(logd >= 0):
            return None
        basis = 1/(-logd)
        model = "logarithmic"
    elif exponent is not None:
        basis = np.exp(exponent*(logd-logd[0]))
        model = "two-power" if quadratic else "fixed-power"
    else:
        # A free exponent is not identified by a constant or reversing trace.
        diff = np.diff(y)
        if np.ptp(y) < 1e-10 or not (np.all(diff > 0) or np.all(diff < 0)):
            return None
        t = logd-logd[0]
        scale = np.ptp(y)
        normalized = (y-y[-1])/scale

        def residual(p):
            return p[0]+p[1]*np.exp(p[2]*t)-normalized

        fit = least_squares(residual, [0., normalized[0], 0.5], bounds=([-np.inf, -np.inf, 0.005], [np.inf, np.inf, 4.]))
        if not fit.success or fit.active_mask[2] or np.linalg.cond(fit.jac) > 1e8:
            return None
        return (y[-1]+scale*fit.x[0], fit.x[2], scale*np.sqrt(np.mean(fit.fun**2)), "free-power")
    design = np.column_stack((np.ones(len(y)), basis))
    if quadratic:
        design = np.column_stack((design, basis**2))
    if np.linalg.cond(design) > 1e8:
        return None
    coefficients = np.linalg.lstsq(design, y, rcond=None)[0]
    rms = np.sqrt(np.mean((design @ coefficients-y)**2))
    return coefficients[0], exponent, rms, model


def extrapolate(run, rows, coverage, window, ground_weights):
    groups = defaultdict(lambda: defaultdict(list))
    for row in rows:
        if row["gap"]:
            key = row["parity"], row["spin2"], row["dynkin"], row["gap"]
            groups[key][row["shell"]].append(row)
    results = []
    for (parity, j, bath, gap), series in groups.items():
        last = max(c["shell"] for c in coverage if c["parity"] == parity)
        shells, values = [], []
        for n in range(last, last-4*window, -2):
            # Only complete, unambiguous groups on consecutive shells.
            entries = series.get(n, [])
            if not entries or any(r["status"] not in ("matched", "shared") for r in entries):
                break
            values.append(np.mean([r["measured"] for r in entries]))
            shells.append(n)
        shells.reverse()
        values.reverse()
        if len(values) < window:
            continue
        under = run.spin2 > run.k
        delta = 2/(run.k+2) if 0 < run.spin2 < run.k else 1.
        models = [(None, False)] if under else [(delta, False), (delta, True), (None, False)]
        for exponent, quadratic in models:
            fit = fit_window(shells[-window:], values[-window:], run.lam, exponent, under, quadratic)
            if fit is None:
                continue
            intercept, power, rms, model = fit
            alt = None
            if len(values) >= window+2:
                alt = fit_window(shells[-window-2:-2], values[-window-2:-2], run.lam, exponent, under, quadratic)
            results.append(dict(parity=parity, spin2=j, dynkin=bath, gap=gap, model=model,
                                first=shells[-window], last=last, gap_limit=float(intercept),
                                weight_limit=float(intercept+ground_weights[parity]), exponent=power, rms=float(rms),
                                window_shift=None if alt is None else float(intercept-alt[0]),
                                residual=float(intercept-Fraction(gap))))
    return results


def compare_grids(results):
    """Compare same-parity, same-irrep intercepts on the supplied numerical grids."""
    def index(run):
        return {(r["parity"], r["spin2"], r["dynkin"], r["gap"], r["model"]): r for r in run["fits"]}

    main = index(results[0])
    comparisons = []
    for other in results[1:]:
        for key, fit in index(other).items():
            if key in main:
                comparisons.append(dict(other=other["source"], parity=key[0], spin2=key[1], dynkin=key[2],
                                        gap=key[3], model=key[4], main_limit=main[key]["gap_limit"],
                                        other_limit=fit["gap_limit"], shift=fit["gap_limit"]-main[key]["gap_limit"]))
    return comparisons
