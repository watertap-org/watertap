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
    # if solver not in (None, "ipopt-watertap"):
    #   return _watertap_get_solver(solver, options)

    import pyomo_pounce  # noqa: F401  (registers "pounce_v2" with the SolverFactory)
    from idaes.core.solvers import get_solver as idaes_get_solver

    return idaes_get_solver(
        solver="pounce_v2",
        solver_options={**POUNCE_V2_OPTIONS, **(options or {})},
        writer_config=dict(POUNCE_V2_WRITER_CONFIG),
    )
