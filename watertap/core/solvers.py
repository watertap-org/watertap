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

__all__ = [
    "get_solver",
]
import warnings

from pyomo_pounce.v2 import LegacyPounceSolver
from pyomo.contrib.solver.common.util import NoSolutionError
import pyomo.environ as pyo
import idaes

from watertap.core.util.linear_presolve import prepare_presolved_solve
from watertap_solvers import get_solver as _watertap_get_solver

# TEMPORARY (pounce_v2_test): the default solver (ipopt-watertap) is replaced by
# pounce_v2, configured as the "pounce_v2_presolve" row of
# https://github.com/avdudchenko/pse_nlp_benchmarker
# Requires: pip install pounce-solver "pyomo-pounce[pyomo-v2]"
POUNCE_V2_OPTIONS = {
    # ipopt-watertap scaling: user scaling factors + Jacobian constraint factors
    # computed on the presolved rows (see _WaterTAPPounce)
    "nlp_scaling_method": "user-scaling",
    "tol": 1e-8,
    "constr_viol_tol": 1e-8,
    "acceptable_constr_viol_tol": 1e-8,
    "bound_relax_factor": 1e-10,  # Pounce NLP arm needs > 0 (ipopt-watertap uses 0)
    "honor_original_bounds": "no",
    "linear_solver": "feral",
    "max_iter": 3000,
    # Pounce internal retries on
    "mu_strategy_fallback": "yes",
    "infeasibility_mu_strategy_retry": "yes",
    "infeasibility_perturbed_start_retry": "yes",
    "dual_divergence_retry": "yes",
}
POUNCE_V2_WRITER_CONFIG = {
    "scale_model": True,  # used only with gradient-based; user-scaling exports suffixes
    "linear_presolve": True,
    "skip_trivial_constraints": True,
}


def _user_scaling(solver):
    # plain dict: v2 options.get() returns UninitializedConfigValue
    return dict(solver.options.items()).get("nlp_scaling_method") == "user-scaling"


class _WaterTAPPounce(LegacyPounceSolver):
    """pounce_v2 that returns an infeasible result, as ipopt-watertap does, when
    the NL writer (linear presolve / trivial constraints) proves the model
    infeasible, instead of raising NoSolutionError.

    With nlp_scaling_method="user-scaling" the scaling_factor suffixes go to
    Pounce (scale_model is turned off in get_solver). With linear presolve as
    well, constraints without a scaling factor get ipopt-watertap's Jacobian
    factor computed on the presolved rows (prepare_presolved_solve)."""

    def solve(self, model, *args, **kwds):
        options = dict(self.options.items())
        writer_config = self.config.writer_config.value()
        with warnings.catch_warnings():
            # no scaling_factor suffix (nothing to scale) is fine, as in ipopt-watertap
            warnings.filterwarnings("ignore", "pounce solve: nlp_scaling_method")
            if not (writer_config.get("linear_presolve") and _user_scaling(self)):
                return self._solve(model, *args, **kwds)
            with prepare_presolved_solve(
                model,
                writer_config,
                max_grad=options.get("nlp_scaling_max_gradient", 100),
                min_scale=options.get("nlp_scaling_min_value", 1e-8),
            ):
                return self._solve(model, *args, **kwds)

    def _solve(self, model, *args, **kwds):
        try:
            return super().solve(model, *args, **kwds)
        except NoSolutionError as err:
            try:
                return super().solve(model, *args, **{**kwds, "load_solutions": False})
            except KeyError:  # emptyModel has no legacy status in Pyomo; keep err
                raise err


def get_solver(solver=None, options=None):
    solver = _WaterTAPPounce()
    solver.options.update({**POUNCE_V2_OPTIONS, **(options or {})})
    writer_config = dict(POUNCE_V2_WRITER_CONFIG)
    if _user_scaling(solver):
        writer_config["scale_model"] = False  # export the suffixes to Pounce instead
    solver.config.writer_config.set_value(writer_config)
    return solver


# IDAES unit models (Mixer, Separator, ...) call IDAES's own get_solver() inside
# initialize(), which uses idaes.cfg.default_solver, and some flowsheets pass
# solver="ipopt-watertap" explicitly. Route both to the pounce_v2 above.
def _pounce_watertap(**kwds):
    return get_solver(options=kwds.get("options"))


_doc = "pounce_v2 configured for WaterTAP (pounce_v2_test)"
pyo.SolverFactory.register("pounce-watertap", doc=_doc)(_pounce_watertap)
pyo.SolverFactory.unregister("ipopt-watertap")
pyo.SolverFactory.register("ipopt-watertap", doc=_doc)(_pounce_watertap)
idaes.cfg.default_solver = "pounce-watertap"
