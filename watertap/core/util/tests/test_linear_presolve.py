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
import pytest
import pyomo.environ as pyo
from idaes.core.util.scaling import get_scaling_factor, set_scaling_factor

from watertap.core.util.linear_presolve import prepare_presolved_solve

WRITER = {"linear_presolve": True, "scale_model": False}


@pytest.fixture
def model():
    m = pyo.ConcreteModel()
    m.x = pyo.Var(initialize=1e-3)
    m.y = pyo.Var(initialize=1)
    m.z = pyo.Var(initialize=5)
    m.link = pyo.Constraint(expr=m.y == 1000 * m.x)  # presolve eliminates y
    m.prod = pyo.Constraint(expr=m.y * m.z == 5)  # sent as 1000*x*z == 5
    m.other = pyo.Constraint(expr=1e4 * m.z * m.x == 50)  # max|grad| 5e4
    return m


@pytest.mark.unit
def test_factor_from_presolved_row(model):
    m = model
    with prepare_presolved_solve(m, WRITER):
        # full-model row max|grad| = z = 5 (< 100) -> 1; presolved row
        # max|grad| = 1000*z = 5000 -> 100/5000
        assert get_scaling_factor(m.prod) == pytest.approx(0.02)
        assert get_scaling_factor(m.other) == pytest.approx(2e-3)
        assert get_scaling_factor(m.link) is None  # eliminated row
    for c in (m.link, m.prod, m.other):
        assert get_scaling_factor(c) is None


@pytest.mark.unit
def test_user_factors_kept_and_variable_scaling(model):
    m = model
    set_scaling_factor(m.other, 3)
    set_scaling_factor(m.x, 1e3)  # scaled column: 1000*z / 1e3 = 5 -> 1
    with prepare_presolved_solve(m, WRITER):
        assert get_scaling_factor(m.other) == 3
        assert get_scaling_factor(m.prod) == 1
    assert get_scaling_factor(m.other) == 3
    assert get_scaling_factor(m.prod) is None


@pytest.mark.unit
def test_no_rows_left():
    m = pyo.ConcreteModel()
    m.x = pyo.Var()
    m.c = pyo.Constraint(expr=m.x == 2)  # removed by presolve
    with prepare_presolved_solve(m, WRITER):
        assert get_scaling_factor(m.c) is None
