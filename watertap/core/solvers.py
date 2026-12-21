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

from pyomo.contrib.solver.solvers.ipopt import LegacyIpoptSolver
from pyomo.contrib.solver.common.util import NoSolutionError
import pyomo.environ as pyo
import idaes

from watertap.core.util.linear_presolve import prepare_presolved_solve

# TEMPORARY (ipopt_v2_with_lin_fixes): the default solver (ipopt-watertap) is
# replaced by Pyomo's ipopt_v2 (pyomo.contrib.solver Ipopt) with the NL writer's
# linear presolve, configured as on the pounce_v2_test branch (Pounce-only
# options removed: linear_solver=feral and the Pounce internal retries).
IPOPT_V2_OPTIONS = {
    # ipopt-watertap scaling: user scaling factors + Jacobian constraint factors
    # computed on the presolved rows (see _WaterTAPIpoptV2)
    "nlp_scaling_method": "user-scaling",
    "tol": 1e-8,
    "constr_viol_tol": 1e-8,
    "acceptable_constr_viol_tol": 1e-8,
    "bound_relax_factor": 1e-10,  # as on pounce_v2_test (ipopt-watertap uses 0)
    "honor_original_bounds": "no",
    "max_iter": 3000,
}
IPOPT_V2_WRITER_CONFIG = {
    "scale_model": True,  # used only with gradient-based; user-scaling exports suffixes
    "linear_presolve": True,
    "skip_trivial_constraints": True,
}


def _user_scaling(solver):
    # plain dict: v2 options.get() returns UninitializedConfigValue
    return dict(solver.options.items()).get("nlp_scaling_method") == "user-scaling"


class _WaterTAPIpoptV2(LegacyIpoptSolver):
    """ipopt_v2 that returns an infeasible result, as ipopt-watertap does, when
    the NL writer (linear presolve / trivial constraints) proves the model
    infeasible, instead of raising NoSolutionError.

    With nlp_scaling_method="user-scaling" the scaling_factor suffixes go to
    Ipopt (scale_model is turned off in get_solver). With linear presolve as
    well, constraints without a scaling factor get ipopt-watertap's Jacobian
    factor computed on the presolved rows (prepare_presolved_solve)."""

    def solve(self, model, *args, **kwds):
        options = dict(self.options.items())
        writer_config = self.config.writer_config.value()
        with warnings.catch_warnings():
            # no scaling_factor suffix (nothing to scale) is fine, as in ipopt-watertap
            warnings.filterwarnings("ignore", ".*nlp_scaling_method")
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
    solver = _WaterTAPIpoptV2()
    solver.options.update({**IPOPT_V2_OPTIONS, **(options or {})})
    writer_config = dict(IPOPT_V2_WRITER_CONFIG)
    if _user_scaling(solver):
        writer_config["scale_model"] = False  # export the suffixes to Ipopt instead
    solver.config.writer_config.set_value(writer_config)
    return solver


# IDAES unit models (Mixer, Separator, ...) call IDAES's own get_solver() inside
# initialize(), which uses idaes.cfg.default_solver, and some flowsheets pass
# solver="ipopt-watertap" explicitly. Route both to the ipopt_v2 above.
def _ipopt_v2_watertap(**kwds):
    return get_solver(options=kwds.get("options"))


_doc = "ipopt_v2 with linear presolve configured for WaterTAP (ipopt_v2_with_lin_fixes)"
pyo.SolverFactory.register("ipopt-v2-watertap", doc=_doc)(_ipopt_v2_watertap)
pyo.SolverFactory.unregister("ipopt-watertap")
pyo.SolverFactory.register("ipopt-watertap", doc=_doc)(_ipopt_v2_watertap)
idaes.cfg.default_solver = "ipopt-v2-watertap"
