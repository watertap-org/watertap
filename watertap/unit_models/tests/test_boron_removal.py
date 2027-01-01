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
import idaes.core.util.scaling as iscale
from watertap.property_models.multicomp_aq_sol_prop_pack import MCASParameterBlock
from watertap.unit_models.boron_removal import BoronRemoval, BoronRemovalData
from pyomo.environ import (
    ConcreteModel,
    SolverStatus,
    TerminationCondition,
    units as pyunits,
    value,
)
from pyomo.opt import SolverResults
from idaes.core import (
    FlowsheetBlock,
)
from idaes.core.util.exceptions import ConfigurationError
from watertap.unit_models.tests.unit_test_harness import UnitTestHarness
from watertap.core.solvers import get_solver
import re

__author__ = "Austin Ladshaw"

solver = get_solver()


# Helper function for multiple test setup
def model_setup(
    m,
    chem_add=1.8e-5,
    state={
        "H2O": 100,
        "H_+": 1e-7,
        "OH_-": 1e-7,
        "B[OH]3": 2e-4,
        "B[OH]4_-": 1e-6,
        "Na_+": 1e-4,
        "HCO3_-": 1e-4,
    },
):

    m.fs.unit.inlet.pressure.fix(101325)
    m.fs.unit.inlet.temperature.fix(298.15)
    for j in state:
        idx = (0, "Liq", j)
        if idx in m.fs.unit.inlet.flow_mol_phase_comp:
            m.fs.unit.inlet.flow_mol_phase_comp[idx].fix(state[j])
    m.fs.unit.caustic_dose_rate.fix(chem_add)
    m.fs.unit.reactor_volume.fix(1)


# Helper function to automate scaling
def scaling_setup(
    m,
    state={
        "H2O": 100,
        "H_+": 5e-5,
        "OH_-": 5e-5,
        "B[OH]3": 2e-4,
        "B[OH]4_-": 1e-6,
        "Na_+": 1e-4,
        "HCO3_-": 1e-4,
    },
):
    # Set some scaling factors and look for 'bad' scaling
    for j in state:
        idx = (0, "Liq", j)
        if idx in m.fs.unit.inlet.flow_mol_phase_comp:
            m.fs.properties.set_default_scaling(
                "flow_mol_phase_comp", 1 / state[j], index=("Liq", j)
            )

    iscale.calculate_scaling_factors(m.fs)


# -----------------------------------------------------------------------------
# Start test class
def min_boron_removal_model():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    # create dict to define ions (the prop pack requires this)
    ion_dict = {
        "solute_list": ["B[OH]3", "B[OH]4_-", "Na_+"],
        "mw_data": {
            "H2O": 18e-3,
            "B[OH]3": 61.83e-3,
            "B[OH]4_-": 78.83e-3,
            "Na_+": 23e-3,
        },
        "charge": {
            "B[OH]4_-": -1,
            "Na_+": 1,
            "B[OH]3": 0,
        },
    }

    # attach prop pack to flowsheet
    m.fs.properties = MCASParameterBlock(**ion_dict)

    map = {
        "boron_name": "B[OH]3",  # [is required]
        "borate_name": "B[OH]4_-",  # [is required]
        "caustic_additive": {
            "cation_name": "Na_+",  # [is optional]
            "mw_additive": (40, pyunits.g / pyunits.mol),  # [is required]
            "moles_cation_per_additive": 1,  # [is required]
        },
    }
    m.fs.unit = BoronRemoval(
        property_package=m.fs.properties, chemical_mapping_data=map
    )
    state = {
        "H2O": 100,
        "H_+": 1e-7,
        "OH_-": 1e-7,
        "B[OH]3": 2e-4,
        "B[OH]4_-": 1e-6,
        "Na_+": 1e-5,
        "HCO3_-": 1e-4,
    }

    # For this test, we don't actually know how much
    #   of the base to add. Instead, we have a target
    #   exit flow of boron (see below). We will initially
    #   guess that we want 5 mg/L of additive, but the
    #   actual solution is 10 mg/L.
    model_setup(m, chem_add=0.9e-5, state=state)

    # Modified this test to fix the desired outlet flow
    #   of Boron and unfix the dosage needed to get that outlet
    m.fs.unit.outlet.flow_mol_phase_comp[(0, "Liq", "B[OH]3")].fix(1.98677e-5)
    m.fs.unit.caustic_dose_rate.unfix()

    scaling_setup(m)

    return m


class TestBoronRemoval_IonPropPack_Min(UnitTestHarness):
    def configure(self):
        m = min_boron_removal_model()

        self.unit_solutions[
            m.fs.unit.outlet.flow_mol_phase_comp[0, "Liq", "B[OH]3"]
        ] = 1.98677e-5
        self.unit_solutions[
            m.fs.unit.outlet.flow_mol_phase_comp[0, "Liq", "B[OH]4_-"]
        ] = 1.81133e-4
        self.unit_solutions[m.fs.unit.outlet_pH()] = 10.171
        self.unit_solutions[m.fs.unit.outlet_pOH()] = 3.8257
        self.unit_solutions[m.fs.unit.caustic_dose_rate[0]] = 1.8e-5

        self.conservation_equality = {
            "Check 1": {
                "in": m.fs.unit.inlet.flow_mol_phase_comp[0, "Liq", "B[OH]3"]
                + m.fs.unit.inlet.flow_mol_phase_comp[0, "Liq", "B[OH]3"],
                "out": m.fs.unit.inlet.flow_mol_phase_comp[0, "Liq", "B[OH]3"]
                + m.fs.unit.inlet.flow_mol_phase_comp[0, "Liq", "B[OH]3"],
            },
        }

        return m


def alk_boron_removal_model():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)

    # create dict to define ions (the prop pack requires this)
    ion_dict = {
        "solute_list": ["B[OH]3", "B[OH]4_-", "Na_+", "HCO3_-"],
        "mw_data": {
            "H2O": 18e-3,
            "B[OH]3": 61.83e-3,
            "B[OH]4_-": 78.83e-3,
            "Na_+": 23e-3,
            "HCO3_-": 61e-3,
        },
        "charge": {"B[OH]3": 0, "B[OH]4_-": -1, "Na_+": 1, "HCO3_-": -1},
    }

    # attach prop pack to flowsheet
    m.fs.properties = MCASParameterBlock(**ion_dict)

    map = {
        "boron_name": "B[OH]3",  # [is required]
        "borate_name": "B[OH]4_-",  # [is required]
        "caustic_additive": {
            "cation_name": "Na_+",  # [is optional]
            "mw_additive": (40, pyunits.g / pyunits.mol),  # [is required]
            "moles_cation_per_additive": 1,  # [is required]
        },
    }
    m.fs.unit = BoronRemoval(
        property_package=m.fs.properties, chemical_mapping_data=map
    )

    model_setup(m, chem_add=1.8e-4)
    scaling_setup(m)

    return m


class TestBoronRemoval_IonPropPack_with_ResAlk(UnitTestHarness):
    def configure(self):
        m = alk_boron_removal_model()

        self.unit_solutions[
            m.fs.unit.outlet.flow_mol_phase_comp[0, "Liq", "B[OH]3"]
        ] = 1.36911e-6
        self.unit_solutions[
            m.fs.unit.outlet.flow_mol_phase_comp[0, "Liq", "B[OH]4_-"]
        ] = 1.99642e-4
        self.unit_solutions[m.fs.unit.outlet_pH()] = 11.375
        self.unit_solutions[m.fs.unit.outlet_pOH()] = 2.6218

        self.conservation_equality = {
            "Check 1": {
                "in": m.fs.unit.inlet.flow_mol_phase_comp[0, "Liq", "B[OH]3"]
                + m.fs.unit.inlet.flow_mol_phase_comp[0, "Liq", "B[OH]3"],
                "out": m.fs.unit.inlet.flow_mol_phase_comp[0, "Liq", "B[OH]3"]
                + m.fs.unit.inlet.flow_mol_phase_comp[0, "Liq", "B[OH]3"],
            },
        }

        return m


def base_boron_removal_model():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)

    # create dict to define ions (the prop pack requires this)
    ion_dict = {
        "solute_list": ["B[OH]3", "B[OH]4_-", "Na_+"],
        "mw_data": {
            "H2O": 18e-3,
            "B[OH]3": 61.83e-3,
            "B[OH]4_-": 78.83e-3,
            "Na_+": 23e-3,
        },
        "charge": {
            "B[OH]3": 0,
            "B[OH]4_-": -1,
            "Na_+": 1,
        },
    }

    # attach prop pack to flowsheet
    m.fs.properties = MCASParameterBlock(**ion_dict)

    map = {
        "boron_name": "B[OH]3",  # [is required]
        "borate_name": "B[OH]4_-",  # [is required]
        "caustic_additive": {
            "cation_name": "Na_+",  # [is optional]
            "mw_additive": (40, pyunits.g / pyunits.mol),  # [is required]
            "moles_cation_per_additive": 1,  # [is required]
        },
    }
    m.fs.unit = BoronRemoval(
        property_package=m.fs.properties, chemical_mapping_data=map
    )

    model_setup(m, chem_add=0)
    scaling_setup(m)

    return m


class TestBoronRemoval_IonPropPack_with_ResBase(UnitTestHarness):
    def configure(self):
        m = base_boron_removal_model()

        self.unit_solutions[
            m.fs.unit.outlet.flow_mol_phase_comp[0, "Liq", "B[OH]3"]
        ] = 1.20642e-4
        self.unit_solutions[
            m.fs.unit.outlet.flow_mol_phase_comp[0, "Liq", "B[OH]4_-"]
        ] = 8.03579e-5
        self.unit_solutions[m.fs.unit.outlet_pH()] = 9.0343
        self.unit_solutions[m.fs.unit.outlet_pOH()] = 4.9621

        self.conservation_equality = {
            "Check 1": {
                "in": m.fs.unit.inlet.flow_mol_phase_comp[0, "Liq", "B[OH]3"]
                + m.fs.unit.inlet.flow_mol_phase_comp[0, "Liq", "B[OH]3"],
                "out": m.fs.unit.inlet.flow_mol_phase_comp[0, "Liq", "B[OH]3"]
                + m.fs.unit.inlet.flow_mol_phase_comp[0, "Liq", "B[OH]3"],
            },
        }

        return m


# -----------------------------------------------------------------------------
# Start test class with bad config
class TestBoronRemoval_BadConfigs:
    @pytest.fixture(scope="class")
    @classmethod
    def boron_removal_bad_configs(cls):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)

        # create dict to define ions (the prop pack requires this)
        ion_dict = {
            "solute_list": ["B[OH]3", "B[OH]4_-", "H_+", "OH_-", "Na_+"],
            "mw_data": {
                "H2O": 18e-3,
                "B[OH]3": 61.83e-3,
                "B[OH]4_-": 78.83e-3,
                "H_+": 1e-3,
                "OH_-": 17e-3,
                "Na_+": 23e-3,
            },
            "charge": {
                "B[OH]4_-": -1,
            },
        }

        # attach prop pack to flowsheet
        m.fs.properties = MCASParameterBlock(**ion_dict, ignore_neutral_charge=True)

        return m

    @pytest.mark.unit
    def test_build_failures(self, boron_removal_bad_configs):
        m = boron_removal_bad_configs

        # Invalid name of boron
        map = {
            "boron_name": "Boron",  # [is required]
            "borate_name": "B[OH]4_-",  # [is required]
            "caustic_additive": {
                "cation_name": "Na_+",  # [is optional]
                "mw_additive": (40, pyunits.g / pyunits.mol),  # [is required]
                "moles_cation_per_additive": 1,  # [is required]
            },
        }
        error_msg = (
            "Given 'boron_name' {Boron} does not match any species "
            "name from the property package "
        )
        with pytest.raises(ConfigurationError, match=re.escape(error_msg)):
            m.fs.unit = BoronRemoval(
                property_package=m.fs.properties, chemical_mapping_data=map
            )

        # Invalid name of borate
        map = {
            "boron_name": "B[OH]3",  # [is required]
            "borate_name": "Borate",  # [is required]
            "caustic_additive": {
                "cation_name": "Na_+",  # [is optional]
                "mw_additive": (40, pyunits.g / pyunits.mol),  # [is required]
                "moles_cation_per_additive": 1,  # [is required]
            },
        }
        error_msg = (
            "Given 'borate_name' {Borate} does not match any species "
            "name from the property package "
        )
        with pytest.raises(ConfigurationError, match=re.escape(error_msg)):
            m.fs.unit = BoronRemoval(
                property_package=m.fs.properties, chemical_mapping_data=map
            )

        # Empty dict
        map = {}
        error_msg = "Did not provide a 'dict' for 'chemical_mapping_data' "
        with pytest.raises(ConfigurationError, match=re.escape(error_msg)):
            m.fs.unit = BoronRemoval(
                property_package=m.fs.properties, chemical_mapping_data=map
            )

        # Invalid name of hydroxide
        map = {
            "boron_name": "B[OH]3",  # [is required]
            "borate_name": "B[OH]4_-",  # [is required]
            "hydroxide_name": "Raccoon_City",
            "caustic_additive": {
                "cation_name": "Na_+",  # [is optional]
                "mw_additive": (40, pyunits.g / pyunits.mol),  # [is required]
                "moles_cation_per_additive": 1,  # [is required]
            },
        }
        error_msg = (
            "Given 'hydroxide_name' {Raccoon_City} does not match any species "
            "name from the property package "
        )
        with pytest.raises(ConfigurationError, match=re.escape(error_msg)):
            m.fs.unit = BoronRemoval(
                property_package=m.fs.properties, chemical_mapping_data=map
            )

        # Invalid name of protons
        map = {
            "boron_name": "B[OH]3",  # [is required]
            "borate_name": "B[OH]4_-",  # [is required]
            "proton_name": "Pulled_Pork",
            "caustic_additive": {
                "cation_name": "Na_+",  # [is optional]
                "mw_additive": (40, pyunits.g / pyunits.mol),  # [is required]
                "moles_cation_per_additive": 1,  # [is required]
            },
        }
        error_msg = (
            "Given 'proton_name' {Pulled_Pork} does not match any species "
            "name from the property package "
        )
        with pytest.raises(ConfigurationError, match=re.escape(error_msg)):
            m.fs.unit = BoronRemoval(
                property_package=m.fs.properties, chemical_mapping_data=map
            )

        # Invalid name of cation
        map = {
            "boron_name": "B[OH]3",  # [is required]
            "borate_name": "B[OH]4_-",  # [is required]
            "caustic_additive": {
                "cation_name": "Im_Batman",  # [is optional]
                "mw_additive": (40, pyunits.g / pyunits.mol),  # [is required]
                "moles_cation_per_additive": 1,  # [is required]
            },
        }
        error_msg = (
            "Given 'cation_name' {Im_Batman} does not match any species "
            "name from the property package "
        )
        with pytest.raises(ConfigurationError, match=re.escape(error_msg)):
            m.fs.unit = BoronRemoval(
                property_package=m.fs.properties, chemical_mapping_data=map
            )

        # Missing information (borate_name)
        map = {
            "boron_name": "B[OH]3",  # [is required]
            "caustic_additive": {
                "mw_additive": (40, pyunits.g / pyunits.mol),  # [is required]
                "moles_cation_per_additive": 1,  # [is required]
            },
        }
        error_msg = "Missing some required information in 'chemical_mapping_data' "
        with pytest.raises(ConfigurationError, match=re.escape(error_msg)):
            m.fs.unit = BoronRemoval(
                property_package=m.fs.properties, chemical_mapping_data=map
            )

        # Missing information (mw_additive)
        map = {
            "boron_name": "B[OH]3",  # [is required]
            "borate_name": "B[OH]4_-",  # [is required]
            "caustic_additive": {
                "moles_cation_per_additive": 1,  # [is required]
            },
        }
        error_msg = "Missing some required information in 'chemical_mapping_data' "
        with pytest.raises(ConfigurationError, match=re.escape(error_msg)):
            m.fs.unit = BoronRemoval(
                property_package=m.fs.properties, chemical_mapping_data=map
            )

        # Improper data type (mw_additive must be a tuple with value and units)
        map = {
            "boron_name": "B[OH]3",  # [is required]
            "borate_name": "B[OH]4_-",  # [is required]
            "caustic_additive": {
                "cation_name": "Na_+",  # [is required]
                "mw_additive": 40,  # [is required]
                "moles_cation_per_additive": 1,  # [is required]
            },
        }
        error_msg = "Did not provide a tuple for 'mw_additive' "
        with pytest.raises(ConfigurationError, match=re.escape(error_msg)):
            m.fs.unit = BoronRemoval(
                property_package=m.fs.properties, chemical_mapping_data=map
            )


class TestBoronRemoval_InitAndPropagation:
    @pytest.mark.unit
    def test_initial_oh_guess_units(self, monkeypatch):
        m = base_boron_removal_model()
        unit = m.fs.unit
        observed = {}

        class _SpySolver:
            def solve(self, blk, tee=False):
                observed["conc_mol_H"] = blk.conc_mol_H[0].value
                observed["conc_mol_OH"] = blk.conc_mol_OH[0].value
                res = SolverResults()
                res.solver.status = SolverStatus.ok
                res.solver.termination_condition = TerminationCondition.optimal
                return res

        monkeypatch.setattr(
            "watertap.unit_models.boron_removal.get_solver",
            lambda solver=None, optarg=None: _SpySolver(),
        )
        unit.initialize_build()

        assert observed["conc_mol_H"] == pytest.approx(1e-4, rel=1e-12)
        # Kw at 25 C is 1e-14 (mol/L)^2 = 1e-8 (mol/m^3)^2 -> [OH-] = 1e-4 mol/m^3
        assert observed["conc_mol_OH"] == pytest.approx(1e-4, rel=1e-12)

    @pytest.mark.unit
    def test_zero_boron_rescale_no_zero_division(self, monkeypatch):
        m = base_boron_removal_model()
        unit = m.fs.unit
        unit.inlet.flow_mol_phase_comp[0, "Liq", "B[OH]3"].fix(0.0)
        unit.inlet.flow_mol_phase_comp[0, "Liq", "B[OH]4_-"].fix(0.0)

        class _ZeroBoronSolver:
            def solve(self, blk, tee=False):
                blk.conc_mol_Boron[0].set_value(0.0)
                blk.conc_mol_Borate[0].set_value(0.0)
                blk.conc_mol_H[0].set_value(1e-4)
                blk.conc_mol_OH[0].set_value(1e-4)
                res = SolverResults()
                res.solver.status = SolverStatus.ok
                res.solver.termination_condition = TerminationCondition.optimal
                return res

        monkeypatch.setattr(
            "watertap.unit_models.boron_removal.get_solver",
            lambda solver=None, optarg=None: _ZeroBoronSolver(),
        )
        unit.initialize_build()

        assert iscale.get_scaling_factor(unit.conc_mol_Boron[0]) == pytest.approx(100.0)
        assert iscale.get_scaling_factor(unit.conc_mol_Borate[0]) == pytest.approx(
            100.0
        )
        assert iscale.get_scaling_factor(unit.conc_mol_H[0]) == pytest.approx(1e6)
        assert iscale.get_scaling_factor(unit.conc_mol_OH[0]) == pytest.approx(1e6)

    @pytest.mark.unit
    def test_propogate_initial_state_preserves_prop_in(self):
        m = alk_boron_removal_model()
        unit = m.fs.unit
        prop_in = unit.control_volume.properties_in[0]
        prop_out = unit.control_volume.properties_out[0]

        prop_in.conc_mol_phase_comp["Liq", "B[OH]3"].set_value(0.321)
        prop_in.flow_vol_phase["Liq"].set_value(0.0025)
        prop_out.conc_mol_phase_comp["Liq", "B[OH]3"].set_value(999.0)

        unit.propogate_initial_state()

        # Inlet derived properties must not be overwritten
        assert prop_in.conc_mol_phase_comp["Liq", "B[OH]3"].value == pytest.approx(
            0.321
        )
        assert prop_in.flow_vol_phase["Liq"].value == pytest.approx(0.0025)
        # Outlet receives propagated estimate from inlet flows
        expected_c_b = 55000.0 * (2e-4 / (100.0 + 2e-4 + 1e-6 + 1e-4 + 1e-4))
        assert prop_out.conc_mol_phase_comp["Liq", "B[OH]3"].value == pytest.approx(
            expected_c_b, rel=1e-9
        )

    @pytest.mark.unit
    def test_propogate_initial_state_multi_time(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False, time_set=[0, 1])
        ion_dict = {
            "solute_list": ["B[OH]3", "B[OH]4_-", "Na_+"],
            "mw_data": {
                "H2O": 18e-3,
                "B[OH]3": 61.83e-3,
                "B[OH]4_-": 78.83e-3,
                "Na_+": 23e-3,
            },
            "charge": {"B[OH]4_-": -1, "Na_+": 1, "B[OH]3": 0},
        }
        m.fs.properties = MCASParameterBlock(**ion_dict)
        cmap = {
            "boron_name": "B[OH]3",
            "borate_name": "B[OH]4_-",
            "caustic_additive": {
                "cation_name": "Na_+",
                "mw_additive": (40, pyunits.g / pyunits.mol),
                "moles_cation_per_additive": 1,
            },
        }
        m.fs.unit = unit = BoronRemoval(
            property_package=m.fs.properties, chemical_mapping_data=cmap
        )
        for t, h2o, b_flow in [(0, 100.0, 2e-4), (1, 100.0, 6e-4)]:
            unit.inlet.pressure[t].fix(101325)
            unit.inlet.temperature[t].fix(298.15)
            unit.inlet.flow_mol_phase_comp[t, "Liq", "H2O"].fix(h2o)
            unit.inlet.flow_mol_phase_comp[t, "Liq", "B[OH]3"].fix(b_flow)
            unit.inlet.flow_mol_phase_comp[t, "Liq", "B[OH]4_-"].fix(1e-6)
            unit.inlet.flow_mol_phase_comp[t, "Liq", "Na_+"].fix(1e-6)
            unit.control_volume.properties_out[t].conc_mol_phase_comp[...]
            unit.control_volume.properties_out[t].flow_mass_phase_comp[...]

        unit.propogate_initial_state()

        c0 = value(
            unit.control_volume.properties_out[0].conc_mol_phase_comp["Liq", "B[OH]3"]
        )
        c1 = value(
            unit.control_volume.properties_out[1].conc_mol_phase_comp["Liq", "B[OH]3"]
        )
        assert c1 == pytest.approx(3.0 * c0, rel=1e-4)
        assert value(
            unit.control_volume.properties_out[1].flow_mass_phase_comp["Liq", "B[OH]3"]
        ) == pytest.approx(6e-4 * 61.83e-3, rel=1e-9)

    @pytest.mark.unit
    def test_propogate_initial_state_mass_basis(self):
        class _DummyVar:
            def __init__(self, val, fixed=False):
                self.value = val
                self._fixed = fixed

            def is_fixed(self):
                return self._fixed

            def set_value(self, val):
                self.value = val

            def is_indexed(self):
                return False

            def is_numeric_type(self):
                return True

            def __call__(self, exception=True):
                return self.value

        class _DummyIndexed(dict):
            def is_indexed(self):
                return True

            def __setitem__(self, k, v):
                if isinstance(v, _DummyVar):
                    super().__setitem__(k, v)
                else:
                    self[k].value = v

        class _DummyStateBlock:
            def __init__(self, mass_flows):
                self._comps = {
                    "pressure": _DummyVar(101325.0, fixed=True),
                    "temperature": _DummyVar(298.15, fixed=True),
                    "flow_mass_phase_comp": _DummyIndexed(
                        {
                            ("Liq", j): _DummyVar(v, fixed=True)
                            for j, v in mass_flows.items()
                        }
                    ),
                    "flow_mol_phase_comp": _DummyIndexed(
                        {("Liq", j): _DummyVar(0.0) for j in mass_flows}
                    ),
                    "flow_vol_phase": _DummyIndexed({"Liq": _DummyVar(0.0)}),
                    "mole_frac_phase_comp": _DummyIndexed(
                        {("Liq", j): _DummyVar(0.0) for j in mass_flows}
                    ),
                    "mass_frac_phase_comp": _DummyIndexed(
                        {("Liq", j): _DummyVar(0.0) for j in mass_flows}
                    ),
                    "conc_mol_phase_comp": _DummyIndexed(
                        {("Liq", j): _DummyVar(0.0) for j in mass_flows}
                    ),
                    "conc_mass_phase_comp": _DummyIndexed(
                        {("Liq", j): _DummyVar(0.0) for j in mass_flows}
                    ),
                }
                self.flow_mass_phase_comp = self._comps["flow_mass_phase_comp"]
                self.mw_comp = {"H2O": 0.018, "B[OH]3": 0.06183}

            def define_state_vars(self):
                return {
                    "pressure": self._comps["pressure"],
                    "temperature": self._comps["temperature"],
                    "flow_mass_phase_comp": self._comps["flow_mass_phase_comp"],
                }

            def is_property_constructed(self, name):
                return name in self._comps

            def component(self, name):
                return self._comps[name]

        class _DummyMeta:
            def get_derived_units(self, qty):
                return {
                    "amount": pyunits.mol,
                    "length": pyunits.m,
                    "mass": pyunits.kg,
                }[qty]

        class _DummyPropPkg:
            component_list = ["H2O", "B[OH]3"]

            def get_metadata(self):
                return _DummyMeta()

        class _DummyCV:
            def __init__(self, pin, pout):
                self.properties_in = {0: pin}
                self.properties_out = {0: pout}

        class _DummyConfig:
            property_package = _DummyPropPkg()

        class _DummyUnit:
            config = _DummyConfig()

        pin = _DummyStateBlock({"H2O": 1.8, "B[OH]3": 0.06183})
        del pin._comps["flow_mol_phase_comp"]
        pout = _DummyStateBlock({"H2O": 0.0, "B[OH]3": 0.0})
        for v in pout.component("flow_mass_phase_comp").values():
            v._fixed = False
        unit = _DummyUnit()
        unit.control_volume = _DummyCV(pin, pout)

        # Call unbound method directly — must never access flow_mol_phase_comp on pin
        BoronRemovalData.propogate_initial_state(unit)

        assert pout.component("flow_mol_phase_comp")[
            ("Liq", "H2O")
        ].value == pytest.approx(100.0)
        assert pout.component("flow_mol_phase_comp")[
            ("Liq", "B[OH]3")
        ].value == pytest.approx(1.0)
        assert pout.component("flow_vol_phase")["Liq"].value == pytest.approx(
            (1.8 + 0.06183) / 1000.0
        )
        assert pout.component("mole_frac_phase_comp")[
            ("Liq", "B[OH]3")
        ].value == pytest.approx(1.0 / 101.0)
        assert pout.component("mass_frac_phase_comp")[
            ("Liq", "B[OH]3")
        ].value == pytest.approx(0.06183 / (1.8 + 0.06183))
