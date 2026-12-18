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
# registers "pounce_v2" with the SolverFactory
import pyomo_pounce  # pylint: disable=unused-import
import pyomo.environ as pyo
import idaes

from watertap_solvers import get_solver as _watertap_get_solver

# TEMPORARY (pounce_v2_test): the default solver (ipopt-watertap) is replaced by
# pounce_v2, configured as the "pounce_v2_presolve" row of
# https://github.com/avdudchenko/pse_nlp_benchmarker
# Requires: pip install pounce-solver "pyomo-pounce[pyomo-v2]"
POUNCE_V2_OPTIONS = {
    "nlp_scaling_method": "gradient-based",
    "tol": 1e-8,
    "constr_viol_tol": 1e-8,
    "acceptable_constr_viol_tol": 1e-8,
    "bound_relax_factor": 0.0,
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
    "scale_model": True,  # NL writer applies scaling_factor suffixes
    "linear_presolve": True,
    "skip_trivial_constraints": True,
}


def get_solver(solver=None, options=None):
    solver = pyo.SolverFactory("pounce_v2")
    solver.options.update({**POUNCE_V2_OPTIONS, **(options or {})})
    solver.config.writer_config.set_value(POUNCE_V2_WRITER_CONFIG)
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
