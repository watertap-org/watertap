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
Tests for the multi-root ("smart") initialization of the anaerobic digester.
"""

import pytest
from pyomo.environ import value

from watertap.unit_models.anaerobic_digester_initializer import (
    ADSmartInitializer,
    GROWING_BIOMASS,
    digester_eigenvalues,
    find_steady_states,
)
from watertap.unit_models.tests.test_anaerobic_digester import build


def _methane(unit):
    vap = unit.vapor_phase[0]
    return value(vap.flow_vol * vap.conc_mass_comp["S_ch4"]) * 86400


def _build_without_biomass_in_feed():
    m = build()
    for j in GROWING_BIOMASS:
        m.fs.unit.inlet.conc_mass_comp[0, j].fix(0)
    return m


@pytest.mark.requires_idaes_solver
@pytest.mark.component
def test_digester_eigenvalues():
    m = build()
    m.fs.unit.initialize()
    eig, lead = digester_eigenvalues(m.fs.unit)
    # slowest mode of a healthy digester: dilution of inerts at D = Q / V
    dilution_rate = 170 / 3400  # 1/d
    assert eig[0].real == pytest.approx(-dilution_rate, rel=1e-3)
    assert lead in m.fs.unit.liquid_phase.properties_out[0].conc_mass_comp


@pytest.mark.requires_idaes_solver
@pytest.mark.component
def test_find_methane_producing_state():
    m = build()
    m.fs.unit.initialize(find_methane_producing_state=True)
    roots = m.fs.unit.steady_state_roots
    assert len(roots) >= 1
    assert all(r.converged for r in roots)
    best = max((r for r in roots if r.stable), key=lambda r: r.methane)
    assert best.max_eigenvalue < 0
    # the selected root is loaded in the model
    assert _methane(m.fs.unit) == pytest.approx(best.methane, rel=1e-6)
    assert _methane(m.fs.unit) == pytest.approx(4550, rel=1e-2)


@pytest.mark.requires_idaes_solver
@pytest.mark.component
def test_smart_initializer_escapes_washout():
    m = _build_without_biomass_in_feed()
    ADSmartInitializer().initialize(m.fs.unit)
    roots = m.fs.unit.steady_state_roots
    # an unstable washout root and the stable methane-producing root
    assert any(r.stable is False for r in roots)
    stable = [r for r in roots if r.stable]
    assert stable
    out = m.fs.unit.liquid_phase.properties_out[0]
    for j in GROWING_BIOMASS:
        assert value(out.conc_mass_comp[j]) > 0.1
    assert _methane(m.fs.unit) == pytest.approx(
        max(r.methane for r in stable), rel=1e-6
    )
    assert digester_eigenvalues(m.fs.unit)[0][0].real < 0


@pytest.mark.requires_idaes_solver
@pytest.mark.component
def test_alkali_startup_restores_feed():
    m = _build_without_biomass_in_feed()
    m.fs.unit.initialize()
    cations = m.fs.unit.liquid_phase.properties_in[0].cations
    cations.fix()
    before = value(cations)
    best, roots = find_steady_states(m.fs.unit, strategies=("alkali_startup",))
    assert best.converged and best.stable
    assert value(cations) == before
    assert cations.fixed


@pytest.mark.unit
def test_unknown_strategy():
    m = build()
    with pytest.raises(ValueError, match="Unknown root strategies"):
        find_steady_states(m.fs.unit, strategies=("guess",))
