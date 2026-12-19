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
Helpers for solving WaterTAP models through Pyomo's NL writer with
``linear_presolve=True`` (pyomo-pounce v2, ``pyomo.contrib.solver`` Ipopt, ...).

``prepare_presolved_solve`` writes the NL file once with the solver's own writer
options (so it sees exactly the presolved problem the solver will get) and sets
ipopt-watertap's Jacobian constraint scaling on the presolved rows.
ipopt-watertap computes constraint factors on the full model
(``_constraint_autoscale_large_jac``); with presolve the remaining rows have
substituted coefficients. Here the Jacobian of the rows the solver receives is
evaluated at the starting point (pynumero ``AmplNLP``), columns are divided by
the user variable factors, rows with a user factor keep it, and any other row
gets ``max(min_scale, max_grad / max|row|)`` when ``max|row| > max_grad``. The
factors go to the ``scaling_factor`` suffix (use
``nlp_scaling_method="user-scaling"`` and the writer's ``scale_model=False``)
and are restored on exit.

Usage::

    with prepare_presolved_solve(m, solver.config.writer_config.value()):
        solver.solve(m)

Costs one extra NL write and ASL load per solve.
"""

__all__ = ["prepare_presolved_solve"]

from contextlib import contextmanager
import io
import logging
import os
import tempfile

import numpy as np
import pyomo.environ as pyo
from pyomo.common.modeling import unique_component_name
from pyomo.repn.plugins.nl_writer import NLWriter
from pyomo.contrib.pynumero.interfaces.ampl_nlp import AmplNLP
from idaes.core.util.scaling import (
    get_scaling_factor,
    set_scaling_factor,
    unset_scaling_factor,
)

_log = logging.getLogger(__name__)


@contextmanager
def prepare_presolved_solve(
    blk,
    writer_options=None,
    max_grad=100,
    min_scale=1e-8,
):
    """Prepare ``blk`` for a solve through the NL writer (see module docstring).

    Args:
        blk: Pyomo block that will be solved.
        writer_options: dict of NL writer options; pass the solver's own
            (``solver.config.writer_config.value()``) so the rows match.
        max_grad: maximum scaled row gradient (``nlp_scaling_max_gradient``).
        min_scale: minimum constraint factor (``nlp_scaling_min_value``).

    If the NL file cannot be written or evaluated (e.g. presolve proves the
    model infeasible, nothing left to solve, AMPL evaluation error) no factors
    are set and the solve runs unchanged.
    """
    cache = [
        (c, get_scaling_factor(c))
        for c in blk.component_data_objects(pyo.Constraint, active=True)
    ]
    try:
        _prepare(blk, writer_options or {}, max_grad, min_scale)
    except Exception as err:
        _log.debug("presolve preparation not applied: %r", err)
    try:
        yield
    finally:
        for c, sf in cache:
            if sf is None:
                unset_scaling_factor(c)
            else:
                set_scaling_factor(c, sf)


def _prepare(blk, writer_options, max_grad, min_scale):
    n_obj = sum(1 for _ in blk.component_data_objects(pyo.Objective, active=True))
    if n_obj > 1:
        raise ValueError(f"{n_obj} active objectives; PyNumero needs exactly one")
    dummy = None
    if n_obj == 0:
        # The PyNumero ASL library terminates the whole process (exit(1)) on an
        # NL file without exactly one objective (Linux builds), so write square
        # problems with a constant objective; it does not change the Jacobian.
        dummy = unique_component_name(blk, "_presolve_scaling_objective")
        blk.add_component(dummy, pyo.Objective(expr=0))
    try:
        with tempfile.TemporaryDirectory() as tmp:
            nl_file = os.path.join(tmp, "presolved.nl")
            with open(nl_file, "w", newline="\n") as f:
                info = NLWriter().write(
                    blk, f, io.StringIO(), io.StringIO(), **writer_options
                )
            if info.constraints and info.variables:
                jac = _jacobian(nl_file, info)
                _set_jacobian_factors(info, jac, max_grad, min_scale)
    finally:
        if dummy is not None:
            blk.del_component(dummy)


def _jacobian(nl_file, info):
    """Jacobian of the presolved rows at the x0 written to the NL file (the
    starting point the solver will see)."""
    amplfunc = os.environ.get("AMPLFUNC")
    if info.external_function_libraries:
        os.environ["AMPLFUNC"] = "\n".join(info.external_function_libraries)
    try:
        nlp = AmplNLP(nl_file)
        nlp.set_primals(nlp.init_primals())
        jac = nlp.evaluate_jacobian().tocsr()
    finally:
        if amplfunc is None:
            os.environ.pop("AMPLFUNC", None)
        else:
            os.environ["AMPLFUNC"] = amplfunc
    if jac.shape != (len(info.constraints), len(info.variables)):
        raise ValueError(f"Jacobian shape {jac.shape} does not match the NL file")
    return jac


def _set_jacobian_factors(info, jac, max_grad, min_scale):
    sv = np.array([get_scaling_factor(v, default=1) for v in info.variables])
    jac = abs(jac.multiply(1.0 / sv[None, :])).tocsr()
    max_row = np.asarray(jac.max(axis=1).todense()).ravel()
    for c, mg in zip(info.constraints, max_row):
        if get_scaling_factor(c) is None:
            set_scaling_factor(c, max(min_scale, max_grad / mg) if mg > max_grad else 1)
