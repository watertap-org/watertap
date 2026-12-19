#################################################################################
# WaterTAP Copyright (c) 2020-2026, The Regents of the University of California,
# through Lawrence Berkeley National Laboratory, Oak Ridge National Laboratory,
# National Laboratory of the Rockies, and National Energy Technology
# Laboratory (subject to receipt of any required approvals from the U.S. Dept.
# of Energy). All rights reserved.
#
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license
# information, respectively. These files are also available online at the URL
# "https://github.com/watertap-org/watertap/"
#################################################################################
"""
Multi-root ("smart") initialization of the anaerobic digester (ADM1 / modified ADM1).

Why this is needed
------------------
Every growing-biomass balance of a CSTR at steady state has the form

    X * (mu(S) - D - k_dec) + D * X_in = 0

so with little or no biomass in the feed the steady-state equations have
*washout* roots (X ~ 0) besides the methane-producing root, and with
inhibition (pH, ammonia, H2) also *soured* roots in which part of the
community is inhibited. A square Newton/interior-point solve converges to
whichever root is closest to the initial guess, so which steady state a
flowsheet reports depends on the initial guess, not on the physics.

What this module does
---------------------
1. Generates candidate steady states (roots) of the digester by applying
   several strategies (see ``ROOT_STRATEGIES``) from one or more starting
   points (see ``ROOT_STARTS``: the current values and/or the result of the
   unit's own sequential ``initialize_build``):

   * ``"standard"``: the result of the standard initialization;
   * ``"max_methane"``: the biomass balances are relaxed to
     ``growth + inflow >= washout + decay`` and methane production plus
     total biomass is maximized; at the optimum the relaxed balances are tight,
     so the result is a root of the original equations. This escapes
     *unstable* roots (where more biomass could grow), but stops at stable ones,
     which is why more than one starting point is useful;
   * ``"biomass_restart"``: square solve restarted with every growing biomass
     raised to at least ``biomass_seed``;
   * ``"alkali_startup"``: a start-up with alkali dosing. Cations are added to
     the feed (``alkali_dose`` kmol/m3) so that the digester cannot sour, the
     ``"max_methane"`` solve finds the active state of the dosed digester, and
     the dose is then removed in ``alkali_steps`` continuation steps that track
     that branch back to the actual feed. This reaches the active state of
     weakly buffered digesters (e.g. BSM2) whose soured state is itself
     stable, so that no local search started near it can leave it.

2. Classifies each root by its local stability: the eigenvalues of the
   reduced Jacobian of the liquid-phase concentration dynamics
   ``dC/dt = F(C, y) / V`` with the algebraic equations ``G(C, y) = 0``
   eliminated, ``A = (F_C - F_y G_y^-1 G_C) / V``. A root is stable if all
   eigenvalues have negative real part, i.e. it is a steady state a real
   (or dynamic) digester can settle in.

3. Keeps the stable root with the highest methane production (or, if none is
   stable, the converged root with the highest methane production and a
   warning).

Stability is a local property: a digester can be bistable (e.g. BSM2 has a
stable soured state and a stable methane-producing state). In that case the
selected root is the *best* stable state found, and every root found is kept
in ``unit.steady_state_roots`` for inspection.

Usage
-----
With the unit's own routine::

    m.fs.AD.initialize(find_methane_producing_state=True)

With the Initializer API (e.g. in a sequential-decomposition loop)::

    from watertap.unit_models.anaerobic_digester_initializer import ADSmartInitializer
    ADSmartInitializer().initialize(m.fs.AD)
    for root in m.fs.AD.steady_state_roots:
        print(root)
"""

from dataclasses import dataclass, field
from math import nan

import numpy as np
import scipy.sparse.linalg as spla

from pyomo.common.config import ConfigValue, Bool
from pyomo.environ import (
    Constraint,
    Objective,
    Var,
    check_optimal_termination,
    maximize,
    value,
)

import idaes.logger as idaeslog
from idaes.core.initialization import BlockTriangularizationInitializer
from idaes.core.util.exceptions import InitializationError
from idaes.core.util.scaling import get_constraint_transform_applied_scaling_factor

from watertap.core.solvers import get_solver

__author__ = "Alexander V. Dudchenko"

_log = idaeslog.getLogger(__name__)

# Growing biomass of ADM1 / modified ADM1
GROWING_BIOMASS = ("X_su", "X_aa", "X_fa", "X_c4", "X_pro", "X_ac", "X_h2")
# Weight of methane (kg per m3 of feed) against total biomass (kg/m3) in the
# "max_methane" objective. Methane alone can leave slow growers with little
# methane yield (X_c4) at zero, biomass alone trades acetoclastic methanogens
# (X_ac) for other biomass; 0.2-0.5 reached the fully active state of the
# electroNP and BSM2 digesters.
DEFAULT_METHANE_WEIGHT = 0.3
# Lower limit (kg/m3) on the starting biomass of the "max_methane" and
# "biomass_restart" strategies: with no biomass in the feed a washed-out
# species sits near 0, where an interior-point solver does not move it.
DEFAULT_BIOMASS_SEED = 1e-2
ROOT_STRATEGIES = ("standard", "max_methane", "biomass_restart", "alkali_startup")
# "alkali_startup": cations (kmol/m3) temporarily added to the feed, and number
# of continuation steps used to remove them again
DEFAULT_ALKALI_DOSE = 0.1
DEFAULT_ALKALI_STEPS = 20
# Starting points the strategies are applied from:
#   "current": the values in the model when the search starts
#   "unit_routine": the result of the unit's own sequential initialize_build
ROOT_STARTS = ("current", "unit_routine")
# Options for square solves started from a point that is already close to a
# root: the default interior-point bound push (1e-2, absolute for values below
# 1) would move trace species such as S_h2 (~1e-7 kg/m3) far from that point.
WARM_START_OPTIONS = {"bound_push": 1e-8, "bound_frac": 1e-8}
# relative tolerance on biomass for two roots to be the same root
_SAME_ROOT_RTOL = 1e-3
# biomass below this (kg/m3) is treated as washed out when comparing roots
_SAME_ROOT_ATOL = 1e-6


@dataclass
class SteadyStateRoot:
    """A steady state of the digester found by :func:`find_steady_states`."""

    strategy: str  # "<start>/<strategy>"
    converged: bool
    stable: bool = None
    max_eigenvalue: float = nan  # 1/d
    leading_mode: str = ""  # component with the largest weight in that mode
    methane: float = nan  # kg/d
    pH: float = nan
    biomass: dict = field(default_factory=dict)  # kg/m3
    _values: list = field(default_factory=list, repr=False)

    def restore(self):
        """Load this root back into the model."""
        for v, val in self._values:
            v.set_value(val, skip_validation=True)

    def __str__(self):
        if not self.converged:
            return f"{self.strategy:30s} did not converge"
        verdict = {True: "STABLE", False: "UNSTABLE", None: "unknown"}[self.stable]
        bio = " ".join(f"{j}={x:.3g}" for j, x in self.biomass.items())
        return (
            f"{self.strategy:30s} {verdict:8s} max Re(eig) {self.max_eigenvalue:+.3g}/d"
            f" (mode ~{self.leading_mode}) | pH {self.pH:.2f}"
            f" CH4 {self.methane:.4g} kg/d | {bio}"
        )


def _time_point(unit):
    return unit.flowsheet().time.first()


def _growing_biomass(unit):
    comps = unit.liquid_phase.properties_out[_time_point(unit)].conc_mass_comp
    return [j for j in GROWING_BIOMASS if j in comps]


def digester_eigenvalues(unit):
    """
    Eigenvalues (1/d) of the liquid-phase concentration dynamics of an
    anaerobic digester, linearized at the current (steady-state) point.

    The unit must be square with its inlet fixed. Returns the eigenvalues
    sorted by decreasing real part and the component with the largest
    weight in the eigenvector of the leading eigenvalue.
    """
    # deferred: pynumero needs the ASL extension from `idaes get-extensions`
    from pyomo.contrib.pynumero.interfaces.pyomo_nlp import PyomoNLP

    t = _time_point(unit)
    out = unit.liquid_phase.properties_out[t]
    bal = unit.liquid_phase.material_balances
    comps = [
        j
        for j in out.conc_mass_comp
        if (t, "Liq", j) in bal and bal[t, "Liq", j].active
    ]

    unit._stability_objective = Objective(expr=0)
    try:
        nlp = PyomoNLP(unit)
    finally:
        unit.del_component(unit._stability_objective)

    jac = nlp.evaluate_jacobian_eq().tocsr()
    con_index = {id(c): i for i, c in enumerate(nlp.get_pyomo_equality_constraints())}
    var_index = {id(v): i for i, v in enumerate(nlp.get_pyomo_variables())}
    F = [con_index[id(bal[t, "Liq", j])] for j in comps]
    X = [var_index[id(out.conc_mass_comp[j])] for j in comps]
    F_set, X_set = set(F), set(X)
    G = [i for i in range(jac.shape[0]) if i not in F_set]
    Y = [i for i in range(jac.shape[1]) if i not in X_set]
    if len(G) != len(Y):
        raise ValueError(
            f"{unit.name}: stability analysis needs a square unit with a fixed "
            f"inlet ({len(G)} algebraic equations for {len(Y)} variables)."
        )

    # undo in-place constraint scaling (iscale.constraint_scaling_transform)
    # of the balances; scaling of the algebraic equations G cancels in
    # G_y^-1 G_x
    row_scale = np.array(
        [
            1 / (get_constraint_transform_applied_scaling_factor(bal[t, "Liq", j]) or 1)
            for j in comps
        ]
    )
    F_x = jac[F][:, X].toarray() * row_scale[:, None]
    F_y = jac[F][:, Y].multiply(row_scale[:, None]).tocsr()
    G_x = jac[G][:, X].toarray()
    G_y = jac[G][:, Y].tocsc()
    # balances are mass flows (kg/s): V dC/dt = in - out + generation
    A = (F_x - F_y @ spla.splu(G_y).solve(G_x)) / value(unit.volume_liquid[t]) * 86400

    eig, vec = np.linalg.eig(A)
    order = np.argsort(-eig.real)
    lead = comps[int(np.argmax(abs(vec[:, order[0]])))]
    return eig[order], lead


def _snapshot(unit):
    return [
        (v, v.value)
        for v in unit.component_data_objects(Var, descend_into=True)
        if not v.fixed
    ]


def _restore(snapshot):
    for v, val in snapshot:
        v.set_value(val, skip_validation=True)


def _describe(unit, strategy, results):
    root = SteadyStateRoot(
        strategy=strategy, converged=check_optimal_termination(results)
    )
    if not root.converged:
        return root
    t = _time_point(unit)
    out = unit.liquid_phase.properties_out[t]
    vap = unit.vapor_phase[t]
    root.methane = value(vap.flow_vol * vap.conc_mass_comp["S_ch4"]) * 86400
    root.pH = value(unit.liquid_phase.reactions[t].pH)
    root.biomass = {j: value(out.conc_mass_comp[j]) for j in _growing_biomass(unit)}
    try:
        eig, root.leading_mode = digester_eigenvalues(unit)
        root.max_eigenvalue = float(eig[0].real)
        root.stable = root.max_eigenvalue < 0
    except Exception as err:  # pylint: disable=broad-except
        _log.warning(
            f"{unit.name}: stability analysis of root {strategy} failed: {err}"
        )
    root._values = _snapshot(unit)
    return root


def _same_root(a, b):
    return all(
        abs(a.biomass[j] - b.biomass[j])
        <= _SAME_ROOT_RTOL * max(abs(a.biomass[j]), abs(b.biomass[j]))
        or max(a.biomass[j], b.biomass[j]) < _SAME_ROOT_ATOL
        for j in a.biomass
    )


def _solve(solver, unit, solve_log, options=None):
    with idaeslog.solver_log(solve_log, idaeslog.DEBUG) as slc:
        if options:
            return solver.solve(unit, tee=slc.tee, options=options)
        return solver.solve(unit, tee=slc.tee)


def _seed_biomass(unit, seed):
    out = unit.liquid_phase.properties_out[_time_point(unit)]
    for j in _growing_biomass(unit):
        x = out.conc_mass_comp[j]
        x.set_value(max(x.value, seed))


def _solve_max_methane(unit, solver, solve_log, methane_weight, biomass_seed):
    """
    Relaxed-balance solve: biomass balances become ``>= 0`` and methane plus
    biomass is maximized, followed by a square solve with the balances restored.
    """
    t = _time_point(unit)
    out = unit.liquid_phase.properties_out[t]
    vap = unit.vapor_phase[t]
    balances = unit.liquid_phase.material_balances
    biomass = _growing_biomass(unit)
    # methane per volume of feed (kg/m3), same units as the biomass terms
    methane = (
        methane_weight
        * vap.flow_vol
        * vap.conc_mass_comp["S_ch4"]
        / unit.liquid_phase.properties_in[t].flow_vol
    )
    unit._methane_ss_balances = Constraint(
        biomass, rule=lambda b, j: balances[t, "Liq", j].body >= 0
    )
    unit._methane_ss_objective = Objective(
        expr=methane + sum(out.conc_mass_comp[j] for j in biomass), sense=maximize
    )
    for j in biomass:
        balances[t, "Liq", j].deactivate()
    _seed_biomass(unit, biomass_seed)
    try:
        results = _solve(solver, unit, solve_log)
    finally:
        for j in biomass:
            balances[t, "Liq", j].activate()
        unit.del_component(unit._methane_ss_objective)
        unit.del_component(unit._methane_ss_balances)
    if check_optimal_termination(results):
        results = _solve(solver, unit, solve_log, WARM_START_OPTIONS)
    return results


def _unit_routine_start(unit, outlvl):
    """Re-initialize the unit from its inlet with its own sequential routine."""
    try:
        unit.initialize_build(outlvl=outlvl, find_methane_producing_state=False)
    except InitializationError:
        return False
    return True


def _solve_alkali_startup(
    unit, solver, solve_log, methane_weight, biomass_seed, dose, steps
):
    """
    Start-up with alkali dosing: find the active state with extra cations in
    the feed, then remove them in continuation steps.
    """
    cations = unit.liquid_phase.properties_in[_time_point(unit)].cations
    actual = value(cations)
    was_fixed = cations.fixed
    try:
        cations.fix(actual + dose)
        results = _solve_max_methane(
            unit, solver, solve_log, methane_weight, biomass_seed
        )
        for k in range(1, steps + 1):
            if not check_optimal_termination(results):
                break
            cations.fix(actual + dose * (1 - k / steps))
            results = _solve(solver, unit, solve_log, WARM_START_OPTIONS)
    finally:
        cations.set_value(actual)
        if not was_fixed:
            cations.unfix()
    return results


def find_steady_states(
    unit,
    solver=None,
    strategies=ROOT_STRATEGIES,
    starts=("current",),
    methane_weight=DEFAULT_METHANE_WEIGHT,
    biomass_seed=DEFAULT_BIOMASS_SEED,
    alkali_dose=DEFAULT_ALKALI_DOSE,
    alkali_steps=DEFAULT_ALKALI_STEPS,
    outlvl=idaeslog.NOTSET,
):
    """
    Search for steady states of an anaerobic digester, classify their
    stability and load the best one into the model.

    The unit must be square with its inlet fixed. Each strategy is applied
    from each starting point; the ``"standard"`` strategy is a plain square
    solve from the starting point.

    Args:
        unit: anaerobic digester (``AD``) unit model
        solver: solver object (default: ``watertap.core.solvers.get_solver()``)
        strategies: root strategies to try, from ``ROOT_STRATEGIES``
        starts: starting points, from ``ROOT_STARTS``
        methane_weight: weight of methane in the ``"max_methane"`` objective
        biomass_seed: lower limit (kg/m3) on the starting growing biomass of
            the ``"max_methane"`` and ``"biomass_restart"`` strategies
        alkali_dose: cations (kmol/m3) added to the feed by ``"alkali_startup"``
        alkali_steps: continuation steps used by ``"alkali_startup"``
        outlvl: IDAES output level

    Returns:
        (selected root, list of distinct roots found). The list is also stored
        as ``unit.steady_state_roots``.
    """
    init_log = idaeslog.getInitLogger(unit.name, outlvl, tag="unit")
    solve_log = idaeslog.getSolveLogger(unit.name, outlvl, tag="unit")
    if solver is None:
        solver = get_solver()
    unknown = set(strategies) - set(ROOT_STRATEGIES)
    unknown |= set(starts) - set(ROOT_STARTS)
    if unknown:
        raise ValueError(f"Unknown root strategies or starts {sorted(unknown)}")

    initial = _snapshot(unit)
    roots = []
    for start_name in starts:
        _restore(initial)
        if start_name == "unit_routine" and not _unit_routine_start(unit, outlvl):
            init_log.info(f"Start {start_name} failed, skipping it")
            continue
        start = _snapshot(unit)
        for strategy in strategies:
            _restore(start)
            if strategy == "standard":
                results = _solve(solver, unit, solve_log)
            elif strategy == "max_methane":
                results = _solve_max_methane(
                    unit, solver, solve_log, methane_weight, biomass_seed
                )
            elif strategy == "biomass_restart":
                _seed_biomass(unit, biomass_seed)
                results = _solve(solver, unit, solve_log)
            else:  # alkali_startup
                results = _solve_alkali_startup(
                    unit,
                    solver,
                    solve_log,
                    methane_weight,
                    biomass_seed,
                    alkali_dose,
                    alkali_steps,
                )
            root = _describe(unit, f"{start_name}/{strategy}", results)
            init_log.info(f"Root {root}")
            if root.converged and not any(_same_root(root, r) for r in roots):
                roots.append(root)

    unit.steady_state_roots = roots
    if not roots:
        _restore(initial)
        raise InitializationError(f"{unit.name}: no steady state found.")

    stable = [r for r in roots if r.stable]
    best = max(stable or roots, key=lambda r: r.methane)
    if not stable:
        init_log.warning(
            f"No stable steady state found for {unit.name}; using the root with "
            f"the highest methane production ({best.strategy})."
        )
    elif len(stable) > 1:
        init_log.info(
            f"{unit.name} has {len(stable)} stable steady states (multistability); "
            f"using the one with the highest methane production ({best.strategy})."
        )
    best.restore()
    init_log.info(f"Selected steady state: {best}")
    return best, roots


class ADSmartInitializer(BlockTriangularizationInitializer):
    """
    Initializer for the anaerobic digester that runs block triangularization
    and then searches for multiple steady states, keeping the stable one with
    the highest methane production (see :func:`find_steady_states`).
    The roots found are stored in ``unit.steady_state_roots``.
    """

    CONFIG = BlockTriangularizationInitializer.CONFIG()
    CONFIG.declare(
        "root_strategies",
        ConfigValue(
            default=ROOT_STRATEGIES,
            domain=lambda x: tuple(x),
            description="Strategies used to search for steady states",
        ),
    )
    CONFIG.declare(
        "root_starts",
        ConfigValue(
            default=("current",),
            domain=lambda x: tuple(x),
            description="Starting points the root strategies are applied from",
        ),
    )
    CONFIG.declare(
        "methane_weight",
        ConfigValue(
            default=DEFAULT_METHANE_WEIGHT,
            domain=float,
            description="Weight of methane against biomass in the max_methane objective",
        ),
    )
    CONFIG.declare(
        "biomass_seed",
        ConfigValue(
            default=DEFAULT_BIOMASS_SEED,
            domain=float,
            description="Lower limit (kg/m3) on starting growing biomass",
        ),
    )
    CONFIG.declare(
        "alkali_dose",
        ConfigValue(
            default=DEFAULT_ALKALI_DOSE,
            domain=float,
            description="Cations (kmol/m3) added to the feed by alkali_startup",
        ),
    )
    CONFIG.declare(
        "alkali_steps",
        ConfigValue(
            default=DEFAULT_ALKALI_STEPS,
            domain=int,
            description="Continuation steps used by alkali_startup",
        ),
    )
    CONFIG.declare(
        "require_stable",
        ConfigValue(
            default=False,
            domain=Bool,
            description="Raise an InitializationError if no stable steady state is found",
        ),
    )

    def initialization_routine(self, model):
        outlvl = self.config.output_level
        if not isinstance(outlvl, int):
            outlvl = idaeslog.NOTSET
        blocks = model.values() if model.is_indexed() else [model]
        try:
            super().initialization_routine(model)
        except InitializationError as err:
            _log.info(
                f"Block triangularization failed for {model.name} ({err}); "
                f"using the unit's own initialization routine instead."
            )
            for unit in blocks:
                unit.initialize_build(outlvl=outlvl)
        for unit in blocks:
            best, _ = find_steady_states(
                unit,
                strategies=self.config.root_strategies,
                starts=self.config.root_starts,
                methane_weight=self.config.methane_weight,
                biomass_seed=self.config.biomass_seed,
                alkali_dose=self.config.alkali_dose,
                alkali_steps=self.config.alkali_steps,
                outlvl=outlvl,
            )
            if self.config.require_stable and not best.stable:
                raise InitializationError(f"{unit.name}: no stable steady state found.")
