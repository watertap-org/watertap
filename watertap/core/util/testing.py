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
"""Helpers for comparing solved values in tests."""

from pyomo.core.expr.calculus.derivatives import Modes, differentiate
from pyomo.core.expr.visitor import identify_variables
from idaes.core.util.scaling import get_scaling_factor

__all__ = ["scaled_abs_tol"]

# tolerance in scaled variable units: values within this of each other are the
# same solution as far as the solver can tell (e.g. 1e-8 vs 0 for a variable at
# a bound of zero)
SCALED_TOL = 1e-6


def scaled_abs_tol(component, scaled_tol=SCALED_TOL):
    """Absolute tolerance for checking ``value(component)``, from variable scaling.

    For a variable ``v`` it is ``scaled_tol / sf(v)``. For an expression it is
    ``sum(|d component / d v| * scaled_tol / sf(v))`` over the variables in it, so
    that e.g. a concentration ``flow / volume`` gets the flow's tolerance divided
    by the volume. Variables without a scaling factor use ``sf = 1``.

    Usage: ``pytest.approx(expected, rel=1e-5, abs=scaled_abs_tol(c)) == value(c)``
    """
    if component.is_variable_type():
        return scaled_tol / get_scaling_factor(component, default=1)
    expr = component.expr if component.is_named_expression_type() else component
    variables = list(identify_variables(expr, include_fixed=False))
    derivs = differentiate(expr, wrt_list=variables, mode=Modes.reverse_numeric)
    return sum(
        abs(d) * scaled_tol / get_scaling_factor(v, default=1)
        for v, d in zip(variables, derivs)
    )
