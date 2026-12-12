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
Tests for general zero-order costing methods
"""

import os
import re
import yaml
import pytest

from pyomo.environ import (
    Block,
    check_optimal_termination,
    ConcreteModel,
    Constraint,
    Expression,
    Set,
    units as pyunits,
    value,
    Var,
)
from pyomo.util.check_units import assert_units_consistent
from pyomo.common.config import ConfigValue

from idaes.core import FlowsheetBlock, declare_process_block_class
from watertap.core.solvers import get_solver
from idaes.core import UnitModelCostingBlock
from idaes.core.util.model_statistics import (
    degrees_of_freedom,
    number_unfixed_variables,
)
from idaes.core.util.misc import add_object_reference
from idaes.core.util.exceptions import ConfigurationError

from watertap.costing.zero_order_costing import (
    ZeroOrderCosting,
    _load_case_study_definition,
)
from watertap.core.zero_order_base import ZeroOrderBaseData
from watertap.property_models import ZOParameterBlock
from watertap.core.wt_database import Database
from watertap.unit_models.zero_order import ChemicalAdditionZO, NanofiltrationZO


@declare_process_block_class("DerivedZOBase")
class DerivedZOBaseData(ZeroOrderBaseData):
    def build(self):
        super().build()


solver = get_solver()


# TODO: Test general costing methods


class TestGeneralMethods:
    @pytest.fixture(scope="class")
    @classmethod
    def model(cls):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)

        m.fs.params = ZOParameterBlock(solute_list=["A", "B", "C"])

        m.fs.frame = ZeroOrderCosting()

        # Dummy a unit model to use with _get_tech_parameters
        m.fs.dummy_unit = DerivedZOBase(property_package=m.fs.params)
        m.fs.dummy_unit._tech_type = "test_tech"
        m.fs.dummy_unit.config.declare("flowsheet_costing_block", ConfigValue())
        m.fs.dummy_unit.config.flowsheet_costing_block = m.fs.frame
        add_object_reference(m.fs.dummy_unit, "unit_model", m.fs.dummy_unit)

        return m

    @pytest.mark.unit
    def test_load_case_study_definition(self, model):
        assert model.fs.frame.config.case_study_definition is None

        def_dict = _load_case_study_definition(model.fs.frame)

        assert isinstance(def_dict, dict)

        model.fs.frame.config.case_study_definition = "foo"
        with pytest.raises(
            OSError,
            match="Could not find specified case study "
            "definition file. Please check the path provided.",
        ):
            _load_case_study_definition(model.fs.frame)

    @pytest.mark.unit
    def test_build_global_params(self, model):
        assert model.fs.frame.base_currency == pyunits.MUSD_2018
        assert model.fs.frame.base_period == pyunits.year

        assert len(model.fs.frame.defined_flows) == 23
        for f in model.fs.frame.defined_flows:
            assert f in [
                "heat",
                "electricity",
                "acetic_acid",
                "activated_carbon",
                "alum",
                "ammonia",
                "anhydrous_ammonia",
                "anthracite",
                "anti-scalant",
                "cationic_polymer",
                "caustic_soda",
                "chlorine",
                "ferric_chloride",
                "hydrochloric_acid",
                "hydrogen_peroxide",
                "ion_exchange_resin",
                "lime",
                "polymer",
                "phosphoric_acid",
                "sand",
                "sodium_bisulfite",
                "sodium_chloride",
                "sulfuric_acid",
            ]

        # factor capital annualization
        assert number_unfixed_variables(model.fs.frame) == 1

        assert isinstance(model.fs.frame.plant_lifetime, Var)
        assert value(model.fs.frame.plant_lifetime) == 30
        assert isinstance(model.fs.frame.utilization_factor, Var)
        assert value(model.fs.frame.utilization_factor) == 1

        assert isinstance(model.fs.frame.land_cost_percent_FCI, Var)
        assert value(model.fs.frame.land_cost_percent_FCI) == 0.0015
        assert isinstance(model.fs.frame.working_capital_percent_FCI, Var)
        assert value(model.fs.frame.working_capital_percent_FCI) == 0.05
        assert isinstance(model.fs.frame.salaries_percent_FCI, Var)
        assert value(model.fs.frame.salaries_percent_FCI) == 0.001
        assert isinstance(model.fs.frame.benefit_percent_of_salary, Var)
        assert value(model.fs.frame.benefit_percent_of_salary) == 0.9
        assert isinstance(model.fs.frame.maintenance_costs_percent_FCI, Var)
        assert value(model.fs.frame.maintenance_costs_percent_FCI) == 0.008
        assert isinstance(model.fs.frame.laboratory_fees_percent_FCI, Var)
        assert value(model.fs.frame.laboratory_fees_percent_FCI) == 0.003
        assert isinstance(model.fs.frame.insurance_and_taxes_percent_FCI, Var)
        assert value(model.fs.frame.insurance_and_taxes_percent_FCI) == 0.002

        assert isinstance(model.fs.frame.wacc, Var)
        assert value(model.fs.frame.wacc) == 0.05
        assert isinstance(model.fs.frame.capital_recovery_factor, Var)
        assert value(model.fs.frame.capital_recovery_factor) == pytest.approx(
            0.0650514, rel=1e-5
        )

        assert isinstance(model.fs.frame.TPEC, Var)
        assert value(model.fs.frame.TPEC) == 3.4
        assert isinstance(model.fs.frame.TIC, Var)
        assert value(model.fs.frame.TIC) == 1.65

    @pytest.mark.unit
    def test_get_tech_parameters_first_call(self, model):
        assert not hasattr(model.fs.frame, "test_tech")

        parameters = {
            "capital_cost": {
                "capital_a_parameter": {"value": 1, "units": "m"},
                "capital_b_parameter": {"value": 7, "units": "K"},
                "reference_state": {"value": 22, "units": "mol"},
            }
        }

        A, B, R = model.fs.dummy_unit._get_tech_parameters(
            model.fs.dummy_unit,
            parameters,
            None,
            ["capital_a_parameter", "capital_b_parameter", "reference_state"],
        )

        assert isinstance(model.fs.frame.test_tech, Block)
        assert isinstance(model.fs.frame.test_tech.subtype_set, Set)
        assert len(model.fs.frame.test_tech.subtype_set) == 1
        assert None in model.fs.frame.test_tech.subtype_set

        assert isinstance(model.fs.frame.test_tech.capital_a_parameter, Var)
        assert (
            model.fs.frame.test_tech.capital_a_parameter.index_set()
            is model.fs.frame.test_tech.subtype_set
        )
        assert value(model.fs.frame.test_tech.capital_a_parameter[None]) == 1
        assert model.fs.frame.test_tech.capital_a_parameter[None].fixed

        assert isinstance(model.fs.frame.test_tech.capital_b_parameter, Var)
        assert (
            model.fs.frame.test_tech.capital_b_parameter.index_set()
            is model.fs.frame.test_tech.subtype_set
        )
        assert value(model.fs.frame.test_tech.capital_b_parameter[None]) == 7
        assert model.fs.frame.test_tech.capital_b_parameter[None].fixed

        assert isinstance(model.fs.frame.test_tech.reference_state, Var)
        assert (
            model.fs.frame.test_tech.reference_state.index_set()
            is model.fs.frame.test_tech.subtype_set
        )
        assert value(model.fs.frame.test_tech.reference_state[None]) == 22
        assert model.fs.frame.test_tech.reference_state[None].fixed

        assert A is model.fs.frame.test_tech.capital_a_parameter[None]
        assert B is model.fs.frame.test_tech.capital_b_parameter[None]
        assert R is model.fs.frame.test_tech.reference_state[None]

    @pytest.mark.unit
    def test_get_tech_parameters_second_call(self, model):
        # Use different parameter values- these should be ignored
        parameters = {
            "capital_cost": {
                "capital_a_parameter": {"value": 100, "units": "m"},
                "capital_b_parameter": {"value": 700, "units": "K"},
                "reference_state": {"value": 2200, "units": "mol"},
            }
        }

        A, B, R = model.fs.dummy_unit._get_tech_parameters(
            model.fs.dummy_unit,
            parameters,
            None,
            ["capital_a_parameter", "capital_b_parameter", "reference_state"],
        )

        assert isinstance(model.fs.frame.test_tech, Block)
        assert isinstance(model.fs.frame.test_tech.subtype_set, Set)
        assert len(model.fs.frame.test_tech.subtype_set) == 1
        assert None in model.fs.frame.test_tech.subtype_set

        assert isinstance(model.fs.frame.test_tech.capital_a_parameter, Var)
        assert (
            model.fs.frame.test_tech.capital_a_parameter.index_set()
            is model.fs.frame.test_tech.subtype_set
        )
        assert value(model.fs.frame.test_tech.capital_a_parameter[None]) == 1
        assert model.fs.frame.test_tech.capital_a_parameter[None].fixed

        assert isinstance(model.fs.frame.test_tech.capital_b_parameter, Var)
        assert (
            model.fs.frame.test_tech.capital_b_parameter.index_set()
            is model.fs.frame.test_tech.subtype_set
        )
        assert value(model.fs.frame.test_tech.capital_b_parameter[None]) == 7
        assert model.fs.frame.test_tech.capital_b_parameter[None].fixed

        assert isinstance(model.fs.frame.test_tech.reference_state, Var)
        assert (
            model.fs.frame.test_tech.reference_state.index_set()
            is model.fs.frame.test_tech.subtype_set
        )
        assert value(model.fs.frame.test_tech.reference_state[None]) == 22
        assert model.fs.frame.test_tech.reference_state[None].fixed

        assert A is model.fs.frame.test_tech.capital_a_parameter[None]
        assert B is model.fs.frame.test_tech.capital_b_parameter[None]
        assert R is model.fs.frame.test_tech.reference_state[None]

    @pytest.mark.unit
    def test_get_tech_parameters_second_subtype(self, model):
        # Different parameters should be used this time
        parameters = {
            "capital_cost": {
                "capital_a_parameter": {"value": 100, "units": "m"},
                "capital_b_parameter": {"value": 700, "units": "K"},
                "reference_state": {"value": 2200, "units": "mol"},
            }
        }

        # Provide subtype foo
        A, B, R = model.fs.dummy_unit._get_tech_parameters(
            model.fs.dummy_unit,
            parameters,
            "foo",
            ["capital_a_parameter", "capital_b_parameter", "reference_state"],
        )

        assert isinstance(model.fs.frame.test_tech, Block)
        assert isinstance(model.fs.frame.test_tech.subtype_set, Set)
        assert len(model.fs.frame.test_tech.subtype_set) == 2
        assert "foo" in model.fs.frame.test_tech.subtype_set

        assert isinstance(model.fs.frame.test_tech.capital_a_parameter, Var)
        assert (
            model.fs.frame.test_tech.capital_a_parameter.index_set()
            is model.fs.frame.test_tech.subtype_set
        )
        assert value(model.fs.frame.test_tech.capital_a_parameter["foo"]) == 100
        assert model.fs.frame.test_tech.capital_a_parameter["foo"].fixed

        assert isinstance(model.fs.frame.test_tech.capital_b_parameter, Var)
        assert (
            model.fs.frame.test_tech.capital_b_parameter.index_set()
            is model.fs.frame.test_tech.subtype_set
        )
        assert value(model.fs.frame.test_tech.capital_b_parameter["foo"]) == 700
        assert model.fs.frame.test_tech.capital_b_parameter["foo"].fixed

        assert isinstance(model.fs.frame.test_tech.reference_state, Var)
        assert (
            model.fs.frame.test_tech.reference_state.index_set()
            is model.fs.frame.test_tech.subtype_set
        )
        assert value(model.fs.frame.test_tech.reference_state["foo"]) == 2200
        assert model.fs.frame.test_tech.reference_state["foo"].fixed

        assert A is model.fs.frame.test_tech.capital_a_parameter["foo"]
        assert B is model.fs.frame.test_tech.capital_b_parameter["foo"]
        assert R is model.fs.frame.test_tech.reference_state["foo"]


class TestWorkflow:
    @pytest.fixture(scope="class")
    @classmethod
    def model(cls):
        m = ConcreteModel()
        m.db = Database()

        m.fs = FlowsheetBlock(dynamic=False)

        m.fs.params = ZOParameterBlock(solute_list=["sulfur", "toc", "tss"])

        m.fs.costing = ZeroOrderCosting()

        return m

    @pytest.mark.component
    def test_nf_costing(self, model):
        model.fs.unit1 = NanofiltrationZO(
            property_package=model.fs.params, database=model.db
        )

        model.fs.unit1.inlet.flow_mass_comp[0, "H2O"].fix(10000)
        model.fs.unit1.inlet.flow_mass_comp[0, "sulfur"].fix(1)
        model.fs.unit1.inlet.flow_mass_comp[0, "toc"].fix(2)
        model.fs.unit1.inlet.flow_mass_comp[0, "tss"].fix(3)
        model.fs.unit1.load_parameters_from_database()
        assert degrees_of_freedom(model.fs.unit1) == 0

        model.fs.unit1.costing = UnitModelCostingBlock(
            flowsheet_costing_block=model.fs.costing
        )

        assert isinstance(model.fs.costing.nanofiltration, Block)
        assert isinstance(model.fs.costing.nanofiltration.capital_a_parameter, Var)
        assert isinstance(model.fs.costing.nanofiltration.capital_b_parameter, Var)
        assert isinstance(model.fs.costing.nanofiltration.reference_state, Var)

        assert isinstance(model.fs.unit1.costing.capital_cost, Var)
        assert isinstance(model.fs.unit1.costing.capital_cost_constraint, Constraint)

        assert_units_consistent(model.fs)
        assert degrees_of_freedom(model.fs.unit1) == 0

        assert (
            model.fs.unit1.electricity[0]
            in model.fs.costing._registered_flows["electricity"]
        )

    @pytest.mark.component
    def test_chem_addition_costing(self, model):
        model.fs.unit2 = ChemicalAdditionZO(
            property_package=model.fs.params, process_subtype="alum", database=model.db
        )

        model.fs.unit2.inlet.flow_mass_comp[0, "H2O"].fix(1000)
        model.fs.unit2.inlet.flow_mass_comp[0, "sulfur"].fix(1)
        model.fs.unit2.inlet.flow_mass_comp[0, "toc"].fix(2)
        model.fs.unit2.inlet.flow_mass_comp[0, "tss"].fix(3)
        model.fs.unit2.load_parameters_from_database()
        assert degrees_of_freedom(model.fs.unit2) == 0

        model.fs.unit2.costing = UnitModelCostingBlock(
            flowsheet_costing_block=model.fs.costing,
            costing_method_arguments={"number_of_parallel_units": 2},
        )

        assert isinstance(model.fs.costing.chemical_addition, Block)
        assert isinstance(model.fs.costing.chemical_addition.capital_a_parameter, Var)
        assert isinstance(model.fs.costing.chemical_addition.capital_b_parameter, Var)

        assert isinstance(model.fs.unit2.costing.capital_cost, Var)
        assert isinstance(model.fs.unit2.costing.capital_cost_constraint, Constraint)

        assert_units_consistent(model.fs)
        assert degrees_of_freedom(model.fs.unit2) == 0

        assert (
            model.fs.unit2.electricity[0]
            is model.fs.costing._registered_flows["electricity"][1]
        )
        assert (
            model.fs.unit2.chemical_flow_mass
            is model.fs.costing._registered_flows["alum"][0]
        )
        assert pytest.approx(value(model.fs.unit2.chemical_flow_mass)) == value(
            model.fs.costing._registered_flows["alum"][0]
        )

    @pytest.mark.component
    def test_process_costing(self, model):
        model.fs.costing.cost_process()

        assert isinstance(model.fs.costing.aggregate_capital_cost, Var)
        assert isinstance(model.fs.costing.aggregate_fixed_operating_cost, Var)
        assert isinstance(model.fs.costing.aggregate_variable_operating_cost, Var)
        assert isinstance(model.fs.costing.aggregate_flow_electricity, Var)
        assert isinstance(model.fs.costing.aggregate_flow_costs, Var)

        assert isinstance(model.fs.costing.land_cost, Expression)
        assert isinstance(model.fs.costing.working_capital, Expression)
        assert isinstance(model.fs.costing.total_capital_cost, Var)

        assert isinstance(model.fs.costing.total_capital_cost_constraint, Constraint)

        assert_units_consistent(model.fs)
        assert degrees_of_freedom(model.fs) == 0

    @pytest.mark.component
    def test_add_LCOW(self, model):
        model.fs.costing.add_LCOW(model.fs.unit1.properties_in[0].flow_vol)

        assert isinstance(model.fs.costing.LCOW, Expression)

        assert_units_consistent(model.fs)
        assert degrees_of_freedom(model.fs) == 0

    @pytest.mark.component
    def test_add_electricity_intensity(self, model):
        model.fs.costing.add_electricity_intensity(
            model.fs.unit1.properties_in[0].flow_vol
        )

        assert isinstance(model.fs.costing.electricity_intensity, Expression)

        assert_units_consistent(model.fs)
        assert degrees_of_freedom(model.fs) == 0

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_initialize(self, model):
        model.fs.unit1.initialize()
        model.fs.unit2.initialize()

        model.fs.costing.initialize()

        assert pytest.approx(0, abs=1e-5) == value(
            model.fs.costing.total_capital_cost_constraint
        )

        assert pytest.approx(0, abs=1e-5) == value(
            model.fs.costing.total_operating_cost_constraint
        )

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_solve(self, model):
        results = solver.solve(model, tee=True)

        # Check for optimal solution
        assert check_optimal_termination(results)

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_solution(self, model):

        assert (
            pyunits.get_units(model.fs.costing.total_capital_cost) == pyunits.MUSD_2018
        )
        assert pytest.approx(188.9, rel=1e-3) == value(
            model.fs.costing.total_capital_cost
        )

        assert pytest.approx(8333.42, rel=1e-5) == value(
            model.fs.costing.aggregate_flow_electricity
        )
        assert pytest.approx(0.0201199, rel=1e-5) == value(
            model.fs.costing.aggregate_flow_alum
        )

        assert pytest.approx(6.207e-08, rel=1e-3) == value(model.fs.costing.LCOW)

        assert pytest.approx(0.231345, rel=1e-5) == value(
            model.fs.costing.electricity_intensity
        )


@pytest.mark.component
def test_watertap_costing_config_zo():

    # Test default behavior for ZeroOrderCosting

    # Test where a case_study_definition is not provided and no config arguments are provided, use values from default_case_study yaml
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = ZeroOrderCosting()
    assert m.fs.costing.base_currency == pyunits.MUSD_2018

    cs = _load_case_study_definition(m.fs.costing)

    # Create a temporary case study yaml without base_currency
    here = os.path.dirname(os.path.abspath(__file__))
    cs.pop("base_currency", None)
    cs["base_period"] = "month"
    temp_path1 = f"{here}/no_base_currency_base_period.yaml"
    with open(temp_path1, "w", encoding="utf-8") as tf:
        yaml.safe_dump(cs, tf, sort_keys=False)

    # Test where a case_study_definition does not specify base_currency.
    # Use base_currency from watertap_costing package, and base_period specified in the case study yaml
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = ZeroOrderCosting(case_study_definition=temp_path1)
    assert m.fs.costing.base_currency == pyunits.USD_2018
    assert (
        m.fs.costing.base_period == pyunits.month
    )  # specified in the temporary case study yaml

    # Create a temporary case study yaml without base_period
    cs.pop("base_period", None)
    temp_path1 = f"{here}/no_base_currency_base_period.yaml"
    with open(temp_path1, "w", encoding="utf-8") as tf:
        yaml.safe_dump(cs, tf, sort_keys=False)

    # Test where a case_study_definition does not specify base_period, use base_period values from watertap_costing package
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = ZeroOrderCosting(case_study_definition=temp_path1)
    assert m.fs.costing.base_currency == pyunits.USD_2018
    assert (
        m.fs.costing.base_period == pyunits.year
    )  # default from watertap_costing package

    # Update base_currency in yaml to 2020
    cs["base_currency"] = "USD_2000"
    temp_path1 = f"{here}/base_currency_2020.yaml"
    with open(temp_path1, "w", encoding="utf-8") as tf:
        yaml.safe_dump(cs, tf, sort_keys=False)

    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = ZeroOrderCosting(case_study_definition=temp_path1)
    m.fs.costing.cost_process()

    # Check that the units of the total capital and operating costs are consistent with the base currency and period
    assert pyunits.get_units(m.fs.costing.total_capital_cost) == pyunits.get_units(
        pyunits.USD_2000
    )
    assert pyunits.get_units(m.fs.costing.total_operating_cost) == pyunits.get_units(
        pyunits.USD_2000 / pyunits.year
    )
    assert pyunits.get_units(m.fs.costing.electricity_cost) == pyunits.get_units(
        pyunits.USD_2000 / pyunits.kWh
    )
    assert pyunits.get_units(m.fs.costing.plant_lifetime) == pyunits.get_units(
        pyunits.year
    )
    assert pyunits.get_units(m.fs.costing.capital_recovery_factor) == pyunits.get_units(
        pyunits.year**-1
    )
    assert pyunits.get_units(m.fs.costing.salaries_percent_FCI) == pyunits.get_units(
        pyunits.year**-1
    )
    assert pyunits.get_units(
        m.fs.costing.maintenance_costs_percent_FCI
    ) == pyunits.get_units(pyunits.year**-1)

    assert pyunits.get_units(
        m.fs.costing.laboratory_fees_percent_FCI
    ) == pyunits.get_units(pyunits.year**-1)

    assert pyunits.get_units(
        m.fs.costing.insurance_and_taxes_percent_FCI
    ) == pyunits.get_units(pyunits.year**-1)

    # Clean up the temporary case study yaml file after the test
    os.remove(temp_path1)

    # Test that Configuration Error is raised when changing base currency after build
    with pytest.raises(
        ConfigurationError,
        match=re.escape(
            "Units of total_capital_cost (MUSD_2018) are not consistent with expected units (USD_2020)"
            "\nExpected units are based on the base currency and base period defined at the time of building the costing block."
            "\nEnsure that base currency or base period are not changed after the costing block has been built."
        ),
    ):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = ZeroOrderCosting()
        m.fs.costing.cost_process()

        m.fs.costing.base_currency = pyunits.USD_2020
        m.fs.costing.add_LCOW(10 * pyunits.m**3 / pyunits.s)


@pytest.mark.component
def test_watertap_costing_config_overrides_yamls():

    # Check that the base_currency_year from the config is used
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = ZeroOrderCosting(base_currency_year=2000)

    assert m.fs.costing.config.base_currency_year == 2000
    assert m.fs.costing.base_currency == pyunits.USD_2000

    cs = _load_case_study_definition(m.fs.costing)
    here = os.path.dirname(os.path.abspath(__file__))

    # Update base_period to month
    cs["base_period"] = "month"
    temp_path1 = f"{here}/updated_base_period.yaml"
    with open(temp_path1, "w", encoding="utf-8") as tf:
        yaml.safe_dump(cs, tf, sort_keys=False)

    # Check that base_currency matches config argument and base_period matches the YAML
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = ZeroOrderCosting(
        case_study_definition=temp_path1, base_currency_year=2000
    )

    m.fs.costing._validate_watertap_costing_config()
    assert m.fs.costing.base_currency == pyunits.USD_2000
    assert m.fs.costing.base_period == pyunits.month

    # Check that base_currency and base_period from the config arguments override the YAML
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = ZeroOrderCosting(
        case_study_definition=temp_path1, base_currency_year=2000, base_period="year"
    )

    m.fs.costing.cost_process()

    m.fs.costing._validate_watertap_costing_config()
    assert m.fs.costing.base_currency == pyunits.USD_2000
    assert m.fs.costing.base_period == pyunits.year

    os.remove(temp_path1)


@pytest.mark.component
def test_watertap_costing_invalid_base_currency_and_period_units():

    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = ZeroOrderCosting()

    cs = _load_case_study_definition(m.fs.costing)

    # Create a temporary case study yaml without base_currency
    here = os.path.dirname(os.path.abspath(__file__))
    cs.pop("base_currency", None)
    temp_path1 = f"{here}/no_base_currency_base_period.yaml"
    with open(temp_path1, "w", encoding="utf-8") as tf:
        yaml.safe_dump(cs, tf, sort_keys=False)

    # Check invalid base_currency_year and base_period configurations
    with pytest.raises(
        ConfigurationError,
        match="Base currency year 1492 is not supported by the CPI index",
    ):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = ZeroOrderCosting(
            case_study_definition=temp_path1, base_currency_year=1492
        )

    # base_period must be a valid pyunit
    with pytest.raises(
        ConfigurationError,
        match="cheese is not a valid unit.",
    ):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = ZeroOrderCosting(
            case_study_definition=temp_path1, base_period="cheese"
        )

    # if base_period is a valid pyunit, it must be a unit of time
    with pytest.raises(
        ConfigurationError,
        match=re.escape(
            "base_period configuration must be a unit of time but got kilogram [mass]."
        ),
    ):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = ZeroOrderCosting(
            case_study_definition=temp_path1, base_period="kilogram"
        )

    os.remove(temp_path1)

    cs.pop("base_currency", None)

    # Test invalid base currency year as string
    cs["base_currency"] = "FOO_42"
    temp_path2 = f"{here}/invalid_base_currency_year.yaml"

    with open(temp_path2, "w", encoding="utf-8") as tf:
        yaml.safe_dump(cs, tf, sort_keys=False)

    # Raises error due to invalid base currency year in the yaml first
    with pytest.raises(
        ConfigurationError,
        match=re.escape("Base currency year 42 is not supported by the CPI index"),
    ):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = ZeroOrderCosting(
            case_study_definition=temp_path2,
            base_currency_year=2000,
            base_period="year",
        )

    # Test invalid base currency year as int
    cs["base_currency"] = 4200
    with open(temp_path2, "w", encoding="utf-8") as tf:
        yaml.safe_dump(cs, tf, sort_keys=False)

    with pytest.raises(
        ConfigurationError,
        match=re.escape("Base currency year 4200 is not supported by the CPI index"),
    ):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = ZeroOrderCosting(
            case_study_definition=temp_path2,
            base_currency_year=2000,
            base_period="decade",
        )

    # Test *valid* base_currency entry as int
    cs["base_currency"] = 2022
    with open(temp_path2, "w", encoding="utf-8") as tf:
        yaml.safe_dump(cs, tf, sort_keys=False)

    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = ZeroOrderCosting(
        case_study_definition=temp_path2,
        base_currency_year=2000,
    )
    # Check that base_currency gets set via the int provided in the as config argument
    assert m.fs.costing.config.base_currency_year == 2000
    assert m.fs.costing.base_currency == pyunits.USD_2000

    os.remove(temp_path2)

    # Test valid base_currency but invalid base_period unit
    cs["base_currency"] = "USD_2020"
    cs["base_period"] = "sandwich"
    temp_path3 = f"{here}/invalid_base_period.yaml"

    with open(temp_path3, "w", encoding="utf-8") as tf:
        yaml.safe_dump(cs, tf, sort_keys=False)

    with pytest.raises(
        ConfigurationError,
        match=re.escape("sandwich is not a valid unit."),
    ):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = ZeroOrderCosting(case_study_definition=temp_path3)

    cs["base_period"] = "kilogram"

    with open(temp_path3, "w", encoding="utf-8") as tf:
        yaml.safe_dump(cs, tf, sort_keys=False)

    with pytest.raises(
        ConfigurationError,
        match=re.escape(
            "base_period configuration must be a unit of time but got kilogram [mass]."
        ),
    ):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = ZeroOrderCosting(case_study_definition=temp_path3)

    os.remove(temp_path3)

    # Test is valid base_period is overridden by an invalid config argument
    cs["base_period"] = "day"
    temp_path4 = f"{here}/valid_base_period.yaml"

    with open(temp_path4, "w", encoding="utf-8") as tf:
        yaml.safe_dump(cs, tf, sort_keys=False)

    with pytest.raises(
        ConfigurationError,
        match=re.escape(
            "base_period configuration must be a unit of time but got kilogram [mass]."
        ),
    ):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = ZeroOrderCosting(
            case_study_definition=temp_path4,
            base_period="kilogram",
        )

    # The base_period in the YAML is "day", and not overriden by default config argument base_period
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = ZeroOrderCosting(
        case_study_definition=temp_path4,
    )

    assert m.fs.costing.base_period == pyunits.day

    os.remove(temp_path4)
