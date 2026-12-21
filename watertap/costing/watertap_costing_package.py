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

from typing import ClassVar

import pyomo.environ as pyo
from pyomo.core.base.units_container import InconsistentUnitsError
from pyomo.common.config import ConfigValue

from pyomo.util.calc_var_value import calculate_variable_from_constraint
from pyomo.core.expr.visitor import identify_variables

from idaes.core.base.costing_base import register_idaes_currency_units
from pyomo.core.base.units_container import _PyomoUnit
from idaes.core import declare_process_block_class, UnitModelBlockData
from idaes.core.base.costing_base import FlowsheetCostingBlockData
from idaes.models.unit_models import Mixer, HeatExchanger, Heater, CSTR
from idaes.core.util.exceptions import ConfigurationError

import idaes.logger as idaeslog

from watertap.core.util.misc import is_constant_up_to_units
from watertap.costing.unit_models.mixer import cost_mixer
from watertap.costing.unit_models.heat_exchanger import cost_heat_exchanger
from watertap.costing.unit_models.cstr import cost_cstr
from watertap.costing.unit_models.heater_chiller import cost_heater_chiller
from .util import plot_LCOW_breakdown, plot_SEC_breakdown

_log = idaeslog.getLogger(__name__)


_FLOW_BASIS_LABELS = ("volumetric", "mass", "energy")
_FLOW_BASIS_OUTPUT_UNITS = (pyo.units.m**3, pyo.units.kg, pyo.units.kWh)
_FLOW_BASIS_UNITS_MAP = dict(zip(_FLOW_BASIS_LABELS, _FLOW_BASIS_OUTPUT_UNITS))


class WaterTAPCostingBlockData(FlowsheetCostingBlockData):
    """
    Base class for creating WaterTAP costing packages. Allows
    unit models to "self-register" their default costing methods,
    and for anonymous expressions in flow costs.
    """

    CONFIG = FlowsheetCostingBlockData.CONFIG()
    CONFIG.declare(
        "base_currency",
        ConfigValue(
            default=None,
            domain=str,
            doc="Base currency units. If not provided, default it is USD_2018.",
        ),
    )
    CONFIG.declare(
        "base_currency_year",
        ConfigValue(
            default=None,
            domain=int,
            doc="Base year for currency units. If not provided, default is 2018.",
        ),
    )
    CONFIG.declare(
        "base_period",
        ConfigValue(
            default=None,
            doc="Base period for operating costs. If not provided, default is year.",
        ),
    )

    # Define default mapping of costing methods to unit models
    unit_mapping: ClassVar = {
        Mixer: cost_mixer,
        HeatExchanger: cost_heat_exchanger,
        CSTR: cost_cstr,
        Heater: cost_heater_chiller,
    }

    def register_currency_definitions(self):
        # Register currency and conversion rates based on CE Index
        register_idaes_currency_units()

    @staticmethod
    def _get_currency_year(currency):
        # Works for both pyo.units objects and "USD_20XX"/"MUSD_20XX" strings
        return int(str(currency).split("_")[-1])

    def set_base_currency_and_period(self):
        self.base_currency = None
        self.base_currency_year = None
        self.base_period = None

        cs_def = self._cs_def if "case_study_definition" in self.config else {}

        # Config arguments take priority over the case study definition
        if (
            self.config.base_currency_year is not None
            and self.config.base_currency is not None
        ):
            # Check if base currency year is valid and matches the one specified in base_currency_year if available
            self._check_base_currency_year(self.config.base_currency_year)
            base_currency_year = self._get_currency_year(self.config.base_currency)

            if self.config.base_currency_year != base_currency_year:
                raise ValueError(
                    f"Mismatch between base_currency_year ({self.config.base_currency_year}) and base_currency ({self.config.base_currency})"
                )
            self.base_currency = getattr(
                pyo.units, f"USD_{self.config.base_currency_year}"
            )
            self.base_currency_year = self.config.base_currency_year
            _log.info(f"Setting base_currency from config: {self.base_currency}")

        elif self.config.base_currency_year is not None:
            self._check_base_currency_year(self.config.base_currency_year)
            self.base_currency_year = self.config.base_currency_year
            self.base_currency = getattr(pyo.units, f"USD_{self.base_currency_year}")
            self.config.base_currency = f"USD_{self.base_currency_year}"

            _log.info(
                f"Setting base_currency from config argument: {self.config.base_currency}"
            )

        elif self.config.base_currency is not None:
            # Get it as USD_20xx
            base_currency = self._check_base_currency(self.config.base_currency)
            self.base_currency_year = self._get_currency_year(base_currency)
            self.config.base_currency_year = self._get_currency_year(base_currency)
            self.base_currency = base_currency
            _log.info(
                f"Setting base_currency from config argument: {self.config.base_currency}"
            )

        elif "base_currency_year" in cs_def or "base_currency" in cs_def:
            # Check the case study definition for base_currency definition
            if "base_currency_year" in cs_def:
                base_currency_year = int(cs_def["base_currency_year"])
                self._check_base_currency_year(base_currency_year)
                self.base_currency_year = base_currency_year
                self.base_currency = getattr(
                    pyo.units, f"MUSD_{self.base_currency_year}"
                )

                if "base_currency" not in cs_def:
                    _log.info(
                        f"Setting base_currency from case study yaml: {self.base_currency}"
                    )

            if "base_currency" in cs_def:
                base_currency = self._check_base_currency(cs_def["base_currency"])
                base_currency_year = self._get_currency_year(base_currency)

                if (
                    self.base_currency_year is not None
                    and self.base_currency_year != base_currency_year
                ):
                    raise ValueError(
                        f"Mismatch between base_currency ({base_currency}) and base_currency_year ({self.base_currency_year})"
                    )

                self.base_currency_year = base_currency_year
                self.base_currency = base_currency
                _log.info(
                    f"Setting base_currency from case study yaml: {self.base_currency}"
                )

            self.config.base_currency = str(self.base_currency)
            self.config.base_currency_year = self.base_currency_year

        # If the base currency year and base currency is not set in the config or case study, use the default base_currency USD_2018
        else:
            _log.info(
                "Base currency year not specified in config or case_study_definition, using default value: 2018"
            )
            self.config.base_currency_year = 2018
            self.base_currency = pyo.units.USD_2018
            self.base_currency_year = 2018
            self.config.base_currency = f"USD_{self.base_currency_year}"

        # Config base period takes priority over the case study definition
        if self.config.base_period is not None:
            self.base_period = self._check_base_period(self.config.base_period)
            _log.info(
                f"Setting base_period from config: {str.lower(self.config.base_period)}"
            )

        elif "base_period" in cs_def:
            self.base_period = self._check_base_period(cs_def["base_period"])
            # str representation of year is "a"
            bs_str = "year" if self.base_period == pyo.units.year else self.base_period
            _log.info(f"Setting base_period from case study yaml: {bs_str}")

        else:
            _log.info(
                "Base period not specified in config or case_study_definition, using default value: year"
            )
            self.base_period = pyo.units.year

        if self.config.base_period is None:
            self.config.base_period = (
                "year" if self.base_period == pyo.units.year else str(self.base_period)
            )

    def _validate_watertap_costing_config(self):
        """
        Validate the configuration of a WaterTAP costing block
        and set the base_currency and base_period attributes.
        """
        self.base_currency = self._check_base_currency(self.base_currency)
        self.base_period = self._check_base_period(self.base_period)

        expected_units = {
            "total_capital_cost": self.base_currency,
            "total_operating_cost": self.base_currency / self.base_period,
            "electricity_cost": self.base_currency / pyo.units.kWh,
            "aggregate_capital_cost": self.base_currency,
        }
        checks = [
            (name, getattr(self, name, None), units)
            for name, units in expected_units.items()
        ]
        aggregate_flow_costs = getattr(self, "aggregate_flow_costs", None)
        if aggregate_flow_costs is not None:
            for flow, var in aggregate_flow_costs.items():
                checks.append(
                    (
                        f"aggregate_flow_costs[{flow}]",
                        var,
                        self.base_currency / self.base_period,
                    )
                )

        for name, var, units in checks:
            if var is None:
                continue
            if pyo.units.get_units(var) != pyo.units.get_units(units):
                raise ConfigurationError(
                    f"Units of {name} ({pyo.units.get_units(var)}) are not consistent with expected units ({pyo.units.get_units(units)})"
                    f"\nExpected units are based on the base currency and base period defined at the time of building the costing block."
                    f"\nEnsure that base currency or base period are not changed after the costing block has been built."
                )

    @staticmethod
    def _check_base_currency_year(base_currency_year):
        if getattr(pyo.units, f"USD_{base_currency_year}", None) is None:
            raise ConfigurationError(
                f"Base currency year {base_currency_year} is not supported by the CPI index"
            )

    @staticmethod
    def _check_base_currency(base_currency):
        # Check if the base currency is a valid Pyomo unit
        if not isinstance(base_currency, _PyomoUnit):
            # Check if the base currency is given in the format USD_20XX or MUSD_20XX
            if not isinstance(base_currency, str) or "USD" not in base_currency:
                raise ConfigurationError(
                    f'Base currency {base_currency} must be given in Pyomo units input format or in "MUSD_20XX" or "USD_20XX" format'
                )
        if getattr(pyo.units, str(base_currency), None) is None:
            raise ConfigurationError(
                f"Base currency {base_currency} is not supported by the CPI index"
            )
        return getattr(pyo.units, str(base_currency))

    @staticmethod
    def _check_base_period(base_period):
        # Check if the base period is a valid Pyomo unit of time
        if not isinstance(base_period, _PyomoUnit):
            try:
                bp = getattr(pyo.units, str.lower(base_period))
            except AttributeError:
                raise ConfigurationError(f"{base_period} is not a valid unit.")
        else:
            bp = base_period

        if not bp._pint_unit.dimensionality == "[time]":
            msg = f"base_period configuration must be a unit of time "
            msg += f"but got {base_period} {bp._pint_unit.dimensionality}."
            raise ConfigurationError(msg)
        else:
            return bp

    def add_levelized_cost(
        self, flow_rate, name="levelized_cost", flow_basis=None, flow_basis_units=None
    ):
        """
        Add a levelized cost to costing block.
        Args:
            flow_rate - flow rate to be used in calculating the levelized cost
            name (optional) - name for the levelized cost expression (default: "levelized_cost")
            flow_basis (optional) - basis for the flow rate, either "volumetric", "mass", or "energy"
            flow_basis_units (optional) - denominator units (e.g., m**3, kg, kWh);
                                      when omitted, inferred from flow_rate units unless flow_basis is provided
        """
        self._validate_watertap_costing_config()

        flow_basis, flow_basis_units = self._resolve_flow_basis_and_flow_basis_units(
            flow_rate=flow_rate,
            flow_basis=flow_basis,
            flow_basis_units=flow_basis_units,
            period=self.base_period,
        )

        denominator = (
            pyo.units.convert(flow_rate, to_units=flow_basis_units / self.base_period)
            * self.utilization_factor
        )

        metric_label = {
            "LCOW": "Levelized Cost of Water",
            "LCOP": "Levelized Cost of Product",
        }.get(name, f"{name}")
        doc_string = f"{metric_label} based on flow {flow_rate.name}"

        c_units = self.base_currency
        t_units = self.base_period

        self.add_component(
            name,
            pyo.Expression(
                expr=pyo.units.convert(
                    self.total_annualized_cost, to_units=c_units / t_units
                )
                / denominator,
                doc=doc_string,
            ),
        )

        levelized_units = c_units / flow_basis_units
        direct_capex_lcows = pyo.Expression(
            pyo.Any,
            doc=f"{doc_string} direct capital expenditure by component",
            initialize=0 * levelized_units,
        )
        indirect_capex_lcows = pyo.Expression(
            pyo.Any,
            doc=f"{doc_string} indirect capital expenditure by component",
            initialize=0 * levelized_units,
        )
        fixed_opex_lcows = pyo.Expression(
            pyo.Any,
            doc=f"{doc_string} fixed operating expenditure by component",
            initialize=0 * levelized_units,
        )
        variable_opex_lcows = pyo.Expression(
            pyo.Any,
            doc=f"{doc_string} variable operating expenditure by component",
            initialize=0 * levelized_units,
        )
        self.add_component(name + "_component_direct_capex", direct_capex_lcows)
        self.add_component(name + "_component_indirect_capex", indirect_capex_lcows)
        self.add_component(name + "_component_fixed_opex", fixed_opex_lcows)
        self.add_component(name + "_component_variable_opex", variable_opex_lcows)

        agg_direct_capex_lcows = pyo.Expression(
            pyo.Any,
            doc=f"{doc_string} direct capital expenditure by unit type",
            initialize=0 * levelized_units,
        )
        agg_indirect_capex_lcows = pyo.Expression(
            pyo.Any,
            doc=f"{doc_string} indirect capital expenditure by unit type",
            initialize=0 * levelized_units,
        )
        agg_fixed_opex_lcows = pyo.Expression(
            pyo.Any,
            doc=f"{doc_string} fixed operating expenditure by unit type",
            initialize=0 * levelized_units,
        )
        agg_variable_opex_lcows = pyo.Expression(
            pyo.Any,
            doc=f"{doc_string} variable operating expenditure by unit type",
            initialize=0 * levelized_units,
        )
        self.add_component(name + "_aggregate_direct_capex", agg_direct_capex_lcows)
        self.add_component(name + "_aggregate_indirect_capex", agg_indirect_capex_lcows)
        self.add_component(name + "_aggregate_fixed_opex", agg_fixed_opex_lcows)
        self.add_component(name + "_aggregate_variable_opex", agg_variable_opex_lcows)
        for u in self._registered_unit_costing:
            direct_capex_numerator = 0 * c_units / t_units
            indirect_capex_numerator = 0 * c_units / t_units
            fixed_opex_numerator = 0 * c_units / t_units
            variable_opex_numerator = 0 * c_units / t_units
            if hasattr(u, "capital_cost"):
                direct_capital_cost = pyo.units.convert(
                    u.direct_capital_cost, to_units=c_units
                )
                capital_cost = pyo.units.convert(u.capital_cost, to_units=c_units)
                # capital costs w/ recovery factor
                direct_capex_numerator += pyo.units.convert(
                    self.capital_recovery_factor * direct_capital_cost,
                    to_units=c_units / t_units,
                )
                capex_numerator = pyo.units.convert(
                    self.capital_recovery_factor
                    * (self.total_investment_factor * capital_cost),
                    to_units=c_units / t_units,
                )
                indirect_capex_numerator += capex_numerator - direct_capex_numerator

                # maintenance_labor_chemical_operating_cost,
                # part of total_fixed_operating_cost
                fixed_opex_numerator += pyo.units.convert(
                    self.maintenance_labor_chemical_factor * capital_cost,
                    to_units=c_units / t_units,
                )
            if hasattr(u, "fixed_operating_cost"):
                fixed_opex_numerator += pyo.units.convert(
                    u.fixed_operating_cost, to_units=c_units / t_units
                )
            if hasattr(u, "variable_operating_cost"):
                variable_opex_numerator += pyo.units.convert(
                    u.variable_operating_cost, to_units=c_units / t_units
                )
            direct_capex_lcows[u.unit_model.name] = direct_capex_numerator / denominator
            indirect_capex_lcows[u.unit_model.name] = (
                indirect_capex_numerator / denominator
            )
            fixed_opex_lcows[u.unit_model.name] = fixed_opex_numerator / denominator
            variable_opex_lcows[u.unit_model.name] = (
                variable_opex_numerator / denominator
            )

            unit_model_class = (
                u.unit_model.parent_component().process_block_class().__name__
            )
            agg_direct_capex_lcows[unit_model_class] += direct_capex_lcows[
                u.unit_model.name
            ]
            agg_indirect_capex_lcows[unit_model_class] += indirect_capex_lcows[
                u.unit_model.name
            ]
            agg_fixed_opex_lcows[unit_model_class] += fixed_opex_lcows[
                u.unit_model.name
            ]
            agg_variable_opex_lcows[unit_model_class] += variable_opex_lcows[
                u.unit_model.name
            ]

        for ftype, flows in self._registered_flows.items():
            # part of total_variable_operating_cost
            if ftype in agg_variable_opex_lcows:
                raise RuntimeError(
                    f"Found unit model named {ftype} but want to name flow {ftype} for {name+'_component_variable_opex'}"
                )
            if ftype not in self.used_flows:
                assert len(flows) == 0
                continue
            agg_variable_opex_lcows[ftype] = (
                self.aggregate_flow_costs[ftype] * self.utilization_factor / denominator
            )
            cost_var = getattr(self, f"{ftype}_cost")
            for flow_expr in flows:
                # part of total_variable_operating_cost
                flow_cost = pyo.units.convert(
                    flow_expr * cost_var, to_units=c_units / t_units
                )
                unit = self._find_flow_unit(flow_expr)
                if unit is not None:
                    if unit.name not in variable_opex_lcows:
                        unit_model_class = (
                            unit.parent_component().process_block_class().__name__
                        )
                        agg_variable_opex_lcows[
                            unit_model_class
                        ] += variable_opex_lcows[unit.name]
                    variable_opex_lcows[unit.name] += (
                        flow_cost * self.utilization_factor
                    ) / denominator
                    continue
                _log.warning(f"Could not find unique unit for flow {flow_expr}")
                flow_name = self._get_flow_name(flow_expr)
                if flow_name in variable_opex_lcows:
                    raise RuntimeError(
                        f"Found unit model named {flow_name} but need to name flow {flow_expr} for {name+'_aggregate_variable_opex'}"
                    )
                variable_opex_lcows[flow_name] = (
                    flow_cost * self.utilization_factor
                ) / denominator

    @classmethod
    def _infer_flow_basis_from_units(cls, units):
        """Checks the provided units against the known flow basis units and returns the corresponding flow basis label if a match is found."""
        if units is None:
            raise ValueError(
                "Could not infer flow basis because no units were provided."
            )

        for basis, basis_units in _FLOW_BASIS_UNITS_MAP.items():
            try:
                pyo.units.convert(1 * units, to_units=basis_units)
                return basis
            except (InconsistentUnitsError, TypeError, ValueError) as err:
                _log.debug(
                    f"Unable to match output units {units} to basis '{basis}': {err}"
                )
                continue

        valid_units = ", ".join(str(u) for u in _FLOW_BASIS_OUTPUT_UNITS)
        raise ValueError(
            f"Could not infer flow basis from units '{units}'. Supported unit bases are: {valid_units}."
        )

    @classmethod
    def _infer_flow_basis_from_flow_rate_units(cls, flow_rate, period):
        """Checks the provided flow_rate units against the known flow basis units and returns the corresponding flow basis label if a match is found."""
        flow_rate_units = pyo.units.get_units(flow_rate)
        if flow_rate_units is None:
            raise ValueError(
                "Could not infer flow basis from flow_rate because it has no units. "
                "Provide flow_basis or flow_basis_units explicitly."
            )

        for basis, basis_units in _FLOW_BASIS_UNITS_MAP.items():
            try:
                pyo.units.convert(flow_rate, to_units=basis_units / period)
                return basis
            except (InconsistentUnitsError, TypeError, ValueError) as err:
                _log.debug(
                    f"Unable to match flow_rate {flow_rate} units to basis '{basis}' "
                    f"with period '{period}': {err}"
                )
                continue

        raise ValueError(
            f"Could not infer flow basis from flow_rate units '{flow_rate_units}' with period '{period}'. "
            "Provide flow_basis or flow_basis_units explicitly."
        )

    def _resolve_flow_basis_and_flow_basis_units(
        self, flow_rate, flow_basis=None, flow_basis_units=None, period=None
    ):
        """Resolves the flow basis and output units for a given flow rate.
        If flow_basis is provided, it will be used to determine the flow_basis_units.
        If flow_basis_units is provided, it will be used to determine the flow_basis.
        If neither is provided, the flow_basis will be inferred from the flow_rate units and the flow_basis_units will be set accordingly.
        """
        if period is None:
            period = self.base_period

        basis_units_map = _FLOW_BASIS_UNITS_MAP

        if flow_basis_units is None:
            if flow_basis is None:
                flow_basis = self._infer_flow_basis_from_flow_rate_units(
                    flow_rate, period
                )
            elif flow_basis not in basis_units_map:
                raise ValueError(
                    f"Unrecognized flow_basis {flow_basis}. Valid options are "
                    "'volumetric', 'mass', and 'energy'."
                )
            # The output units match the defined flow basis units
            flow_basis_units = basis_units_map[flow_basis]
        else:
            inferred_basis = self._infer_flow_basis_from_units(flow_basis_units)
            if flow_basis is None:
                flow_basis = inferred_basis
            elif flow_basis != inferred_basis:
                raise ValueError(
                    f"flow_basis '{flow_basis}' is inconsistent with flow_basis_units '{flow_basis_units}'. "
                    f"Inferred basis from flow_basis_units is '{inferred_basis}'."
                )

        return flow_basis, flow_basis_units

    def add_LCOW(self, flow_rate, name="LCOW"):
        """
        Add Levelized Cost of Water (LCOW) to costing block.

        Args:
            flow_rate: flow rate of water (volumetric) to be used in calculating LCOW
            name: name for the levelized cost of water expression (default: LCOW)
        """
        return self.add_levelized_cost(flow_rate, flow_basis="volumetric", name=name)

    @staticmethod
    def _find_flow_unit(flow_expr):
        """
        Attempts to identify a unit model associated with the flow expression
        `flow_expr`. Returns the unit model if found, otherwise returns `None`.
        """
        variables = identify_variables(flow_expr, include_fixed=True)
        unit = WaterTAPCostingBlockData._find_flow_unit_variables(variables)
        return unit

    @staticmethod
    def _find_flow_unit_variables(variables):
        """
        Try to find a unit model uniquely associated with the iterable
        of variables `variables`.
        """
        unit = None
        for v in variables:
            blk = v.parent_block()
            while blk is not None:
                if UnitModelBlockData in blk.__class__.__mro__:
                    if unit is None:
                        unit = blk
                        break
                    elif blk is unit:
                        break
                    else:
                        # blk is unit model but not *this* unit,
                        # so we have an inconsistency
                        return None
                blk = blk.parent_block()
        return unit

    @staticmethod
    def _get_flow_name(flow_expr):
        """
        Get a standardized name for a specific flow expression.

        This will attempt to get the specific variable determining the flow,
        but failing that will return a string representation of the entire
        expression.
        """
        variables = list(identify_variables(flow_expr, include_fixed=False))
        if not variables:
            # No unfixed variables
            variables = list(identify_variables(flow_expr, include_fixed=True))
        # If we found a single variable for the flow_expr, just return the
        # variable name. Otherwise return a string representing the whole
        # expression.
        if len(variables) == 1:
            return str(variables[0])
        return str(flow_expr)

    def add_specific_energy_consumption(
        self,
        flow_rate,
        name="specific_energy_consumption",
        flow_basis=None,
        flow_basis_units=None,
    ):
        """
        Add specific energy consumption (kWh/m**3, kWh/kg, or kWh/kWh) to costing block.

        Args:
            flow_rate: flow rate to be used in calculating specific energy consumption
            name (optional): name for the specific energy consumption expression (default: specific_energy_consumption)
            flow_basis (optional): basis for the flow rate, either "volumetric", "mass", or "energy"
            flow_basis_units (optional): denominator units (e.g., m**3, kg, kWh);
                                     when omitted, inferred from flow_rate units unless flow_basis is provided
        """

        flow_basis, flow_basis_units = self._resolve_flow_basis_and_flow_basis_units(
            flow_rate=flow_rate,
            flow_basis=flow_basis,
            flow_basis_units=flow_basis_units,
            period=pyo.units.hr,
        )

        flow_units = flow_basis_units / pyo.units.hr

        self.add_component(
            name,
            pyo.Expression(
                expr=self.aggregate_flow_electricity
                / pyo.units.convert(flow_rate, to_units=flow_units),
                doc=f"Specific energy consumption based on flow {flow_rate.name}",
            ),
        )

        self.add_flow_component_breakdown(
            "electricity",
            name,
            flow_rate,
            flow_basis=flow_basis,
            flow_basis_units=flow_basis_units,
            utilization_factor=1.0,
            period=pyo.units.hr,
        )

    def add_annual_water_production(self, flow_rate, name="annual_water_production"):
        """
        Add annual water production to costing block.
        Args:
            flow_rate - flow rate of water (volumetric) to be used in
                        calculating annual water production
            name (optional) - name for the annual water production
                              Expression (default: annual_water_production)
        """
        return self.add_process_throughput(
            flow_rate, name=name, flow_basis="volumetric", period=pyo.units.year
        )

    def add_process_throughput(
        self,
        flow_rate,
        name="annual_process_throughput",
        flow_basis=None,
        flow_basis_units=None,
        period=pyo.units.year,
    ):
        """
        Add process throughput expressed over a specified period.

        The throughput may represent any process stream quantity,
        including feed streams, treated streams, products, recovered
        materials, or energy flows, adjusted by the utilization factor.

        Args:
            flow_rate: flow rate to be used in calculating throughput.
            name (optional): name for the throughput expression (default: annual_process_throughput).
            flow_basis (optional): basis for the flow rate, either
                "volumetric", "mass", or "energy".
            flow_basis_units (optional): numerator units (e.g., m**3,
                kg, kWh); when omitted, inferred from flow_rate units
                unless flow_basis is provided.
            period (optional): reporting period for throughput
                (e.g., year, month, day). Defaults to year.
        """

        flow_basis, flow_basis_units = self._resolve_flow_basis_and_flow_basis_units(
            flow_rate=flow_rate,
            flow_basis=flow_basis,
            flow_basis_units=flow_basis_units,
            period=period,
        )

        self.add_component(
            name,
            pyo.Expression(
                expr=pyo.units.convert(
                    flow_rate,
                    to_units=flow_basis_units / period,
                )
                * self.utilization_factor,
                doc=f"Process throughput based on flow {flow_rate.name} over period {period}",
            ),
        )

    def add_SEC(self, flow_rate):
        self.add_specific_energy_consumption(flow_rate, name="SEC")

    def add_electricity_intensity(self, flow_rate, name="electricity_intensity"):
        """
        Add calculation of overall electricity intensity to costing block.
        Args:
            flow_rate - flow rate of water (volumetric) to be used in
                        calculating electricity intensity
            name (optional) - the name of the Expression for the specific
                              electrical intensity (default: electrical_intensity)
        """
        self.add_specific_energy_consumption(flow_rate, name=name)

    def add_specific_electrical_carbon_intensity(
        self,
        flow_rate,
        name="specific_electrical_carbon_intensity",
        flow_basis=None,
        flow_basis_units=None,
    ):
        """
        Add specific electrical carbon intensity (kg_CO2eq/m**3, kg_CO2eq/kg, kg_CO2eq/kWh) to costing block.
        Args:
            flow_rate - flow rate to be used in calculating specific electrical carbon intensity
            name (optional) - the name of the Expression for the specific
                                          carbon intensity (default: specific_electrical_carbon_intensity)
            flow_basis (optional) - basis for the flow rate, either "volumetric", "mass", or "energy", default is "volumetric"
            flow_basis_units (optional) - denominator production units (e.g., m**3, kg, kWh);
                                      when omitted, inferred from flow_rate units unless flow_basis is provided
        """

        flow_basis, flow_basis_units = self._resolve_flow_basis_and_flow_basis_units(
            flow_rate=flow_rate,
            flow_basis=flow_basis,
            flow_basis_units=flow_basis_units,
            period=pyo.units.hr,
        )

        self.add_component(
            name,
            pyo.Expression(
                expr=self.aggregate_flow_electricity
                * self.electrical_carbon_intensity
                / pyo.units.convert(
                    flow_rate, to_units=flow_basis_units / pyo.units.hr
                ),
                doc=f"Specific electrical carbon intensity based on flow {flow_rate.name}",
            ),
        )
        self.add_flow_component_breakdown(
            "electricity",
            name,
            flow_rate,
            flow_basis=flow_basis,
            flow_basis_units=flow_basis_units,
            period=pyo.units.hr,
            utilization_factor=1.0,
            multiplier=self.electrical_carbon_intensity,
        )

    def add_flow_component_breakdown(
        self,
        flow_name,
        name,
        flow_rate,
        flow_basis=None,
        flow_basis_units=None,
        period=None,
        utilization_factor=None,
        multiplier=1.0,
    ):
        """
        Add per-component breakdowns for specific `flow_name` consumption with base-name `name`
        at `flow_rate`.

        Args:
            flow_name (required): string for a registered flow type
            name (required): base name appended with ``_component`` for expression name
            flow_rate (required): flow rate to be used for normalization
            flow_basis (optional): flow basis, either ``"volumetric"``, ``"mass"``, or ``"energy"``
            flow_basis_units (optional): explicit units for the flow rate
            period (optional): time period for normalization (default is ``base_period``)
            utilization_factor (optional): utilization factor for the flow (default is the costing block's ``utilization_factor``)
            multiplier (optional): multiplier for the flow (default is 1.0)
        """
        if utilization_factor is None:
            utilization_factor = self.utilization_factor
        if period is None:
            period = self.base_period

        flow_basis, flow_basis_units = self._resolve_flow_basis_and_flow_basis_units(
            flow_rate=flow_rate,
            flow_basis=flow_basis,
            flow_basis_units=flow_basis_units,
            period=period,
        )

        denominator = (
            pyo.units.convert(flow_rate, to_units=flow_basis_units / period)
            * utilization_factor
        )
        f_units = pyo.units.get_units(getattr(self, f"aggregate_flow_{flow_name}"))
        c_units = f_units * pyo.units.get_units(multiplier)

        try:
            flows = self._registered_flows[flow_name]
        except KeyError:
            raise RuntimeError(f"Unrecognized flow_name {flow_name}.")

        specific_flow_consumption = pyo.Expression(
            pyo.Any,
            doc=f"Specific {flow_name} consumption by component",
            initialize=0.0 * period * c_units / flow_basis_units,
        )
        self.add_component(name + "_component", specific_flow_consumption)

        for flow_expr in flows:
            flow_std = pyo.units.convert(flow_expr, to_units=f_units)
            unit = self._find_flow_unit(flow_expr)
            if unit is not None:
                specific_flow_consumption[unit.name] += (
                    flow_std * utilization_factor * multiplier
                ) / denominator
                continue
            _log.warning(f"Could not find unique unit for flow {flow_expr}")
            flow_name_str = self._get_flow_name(flow_expr)
            specific_flow_consumption[flow_name_str] += (
                flow_std * utilization_factor * multiplier
            ) / denominator

    def build_process_costs(self):
        """
        Build the common process costs to WaterTAP Costing Packages.
        The currency units should already be registered.

        The derived class should add constraints for total_capital_cost
        and total_operating_cost
        """
        self._validate_watertap_costing_config()

        self.total_capital_cost = pyo.Var(
            initialize=0,
            doc="Total capital cost of the process",
            units=self.base_currency,
        )
        self.total_operating_cost = pyo.Var(
            initialize=0,
            doc="Total operating cost of process per operating period",
            units=self.base_currency / self.base_period,
        )

        self.total_capital_cost_constraint = pyo.Constraint(
            expr=self.total_capital_cost
            == self.total_investment_factor * self.aggregate_capital_cost
        )

        self.maintenance_labor_chemical_operating_cost = pyo.Expression(
            expr=pyo.units.convert(
                self.maintenance_labor_chemical_factor * self.aggregate_capital_cost,
                to_units=self.base_currency / self.base_period,
            ),
            doc="Maintenance-labor-chemical operating cost",
        )

        self.total_fixed_operating_cost = pyo.Expression(
            expr=self.aggregate_fixed_operating_cost
            + self.maintenance_labor_chemical_operating_cost,
            doc="Total fixed operating costs",
        )

        self.total_variable_operating_cost = pyo.Expression(
            expr=(
                (
                    self.aggregate_variable_operating_cost
                    + sum(self.aggregate_flow_costs[f] for f in self.used_flows)
                    * self.utilization_factor
                )
                if self.used_flows
                else self.aggregate_variable_operating_cost
            ),
            doc="Total variable operating cost of process per operating period",
        )

        self.total_operating_cost_constraint = pyo.Constraint(
            expr=self.total_operating_cost
            == pyo.units.convert(
                self.total_fixed_operating_cost + self.total_variable_operating_cost,
                to_units=self.base_currency / self.base_period,
            ),
            doc="Total operating cost of process per operating period",
        )

        self.total_annualized_cost = pyo.Expression(
            expr=(
                self.total_capital_cost * self.capital_recovery_factor
                + pyo.units.convert(
                    self.total_operating_cost,
                    to_units=self.base_currency / pyo.units.year,
                )
            ),
            doc="Total annualized cost of operation [cost/year]",
        )

    def build_global_params(self):
        """
        Build the global parameters common to WaterTAP Costing Packages.
        The currency units should already be registered.
        """

        self.register_currency_definitions()
        self.set_base_currency_and_period()

        self.utilization_factor = pyo.Var(
            initialize=0.9,
            doc="Plant capacity utilization [fraction of uptime]",
            units=pyo.units.dimensionless,
        )

        self.electricity_cost = pyo.Var(
            initialize=0.07,
            doc="Electricity cost",
            units=self.base_currency / pyo.units.kWh,
        )
        self.defined_flows["electricity"] = self.electricity_cost

        self.electrical_carbon_intensity = pyo.Var(
            initialize=0.475,
            doc="Grid carbon intensity [kgCO2_eq/kWh]",
            units=pyo.units.kg / pyo.units.kWh,
        )

        self.plant_lifetime = pyo.Var(
            initialize=30, units=pyo.units.year, doc="Plant lifetime"
        )

        self.wacc = pyo.Var(
            # consistent with a 30 year plant_lifetime
            # and a capital_recovery_factor of 0.1
            initialize=0.09307339771758532,
            units=pyo.units.dimensionless,
            doc="Weighted Average Cost of Capital (WACC)",
        )

        self.capital_recovery_factor = pyo.Var(
            initialize=0.1,
            units=pyo.units.year**-1,
            doc="Capital annualization factor [fraction of investment cost/year]",
        )

        # used in initialize_build to check for fixed variable consistency
        self._annualization_vars = (
            self.plant_lifetime,
            self.wacc,
            self.capital_recovery_factor,
        )

        self.capital_recovery_factor_constraint = pyo.Constraint(
            expr=self.capital_recovery_factor
            == (
                (self.wacc / pyo.units.year)
                / (1 - 1 / ((1 + self.wacc) ** (self.plant_lifetime / pyo.units.year)))
            )
        )

        self.TPEC = pyo.Var(
            initialize=3.4 * (2.0 / 1.65),
            doc="Total Purchased Equipment Cost (TPEC)",
            units=pyo.units.dimensionless,
        )

        self.TIC = pyo.Var(
            initialize=2.0,
            doc="Total Installed Cost (TIC)",
            units=pyo.units.dimensionless,
        )

        self.fix_all_vars()
        self.capital_recovery_factor.unfix()

    def initialize_build(self):
        """
        Basic initialization for flowsheet level quantities
        """
        calculate_variable_from_constraint(
            self.total_capital_cost, self.total_capital_cost_constraint
        )
        calculate_variable_from_constraint(
            self.total_operating_cost, self.total_operating_cost_constraint
        )
        # handle wacc / plant_lifetime / capital_recovery_factor
        unfixed_vars = []
        for v in self._annualization_vars:
            if not v.fixed:
                unfixed_vars.append(v)
        if len(unfixed_vars) != 1:
            msg = "Exactly two of the variables "
            msg += ", ".join(v.name for v in self._annualization_vars)
            msg += " should be fixed and the other unfixed."
            raise RuntimeError(msg)
        calculate_variable_from_constraint(
            unfixed_vars[0], self.capital_recovery_factor_constraint
        )

    @staticmethod
    def add_cost_factor(blk, factor):
        """
        For a unit model costing block `blk`, adds `blk.cost_factor`,
        an expression pointing to the appropriate indirect capital
        cost multiplier, and `blk.direct_capital_cost`, which is a expression
        defined to be `blk.capital_cost / blk.cost_factor`. Valid strings for
        `factor` are "TIC" and "TPEC"; all others will result in an indirect
        capital cost factor of 1.

        Args:
            blk: an ideas.core.UnitModelCosting block
            factor: a string representing the cost factor to use
        """
        if factor == "TPEC":
            blk.cost_factor = pyo.Expression(expr=blk.costing_package.TPEC)
        elif factor == "TIC":
            blk.cost_factor = pyo.Expression(expr=blk.costing_package.TIC)
        else:
            blk.cost_factor = pyo.Expression(expr=1.0)
        blk.direct_capital_cost = pyo.Expression(
            expr=blk.capital_cost / blk.cost_factor
        )

    def _get_costing_method_for(self, unit_model):
        """
        Allow the unit model to register its default costing method,
        either through an attribute named "default_costing_method"
        or by naming the default costing method "default_costing_method"
        """
        if hasattr(unit_model, "default_costing_method"):
            return unit_model.default_costing_method
        return super()._get_costing_method_for(unit_model)

    def aggregate_costs(self):
        """
        This method aggregates costs from all the unit models and flows
        registered with this FlowsheetCostingBlock and creates aggregate
        variables for these on the FlowsheetCostingBlock that can be used for
        further process-wide costing calculations.

        The following costing variables are aggregated from all the registered
        UnitModelCostingBlocks (if they exist):

        * capital_cost,
        * direct_capital_cost,
        * fixed_operating_cost, and
        * variable_operating_cost

        Additionally, aggregate flow variables are created for all registered
        flow types along with aggregate costs associated with each of these.

        Args:
            None
        """
        self._validate_watertap_costing_config()
        super().aggregate_costs()
        c_units = self.base_currency

        @self.Expression(doc="Aggregation Expression for direct capital cost")
        def aggregate_direct_capital_cost(blk):
            e = 0
            for u in self._registered_unit_costing:
                # Allow for units that might only have a subset of cost Vars
                if hasattr(u, "direct_capital_cost"):
                    e += pyo.units.convert(u.direct_capital_cost, to_units=c_units)
                elif hasattr(u, "capital_cost"):
                    raise RuntimeError(
                        f"WaterTAP models with a capital_cost must also supply a direct_capital_cost. Found unit {u.unit_model} with `capital_cost` but no `direct_capital_cost`."
                    )

            return e

    def register_flow_type(self, flow_type, cost):
        """
        This method allows users to register new material and utility flows
        with the FlowsheetCostingBlock for use when costing flows.
        If `cost` is a constant (up to units), then this method creates a new
        `Var` on the FlowsheetCostingBlock named f`{flow_type}_cost`.
        Otherwise `cost` is a non-constant expression and this method will
        create a new `Expression` on the FlowsheetCostingBlock named
        f`{flow_type}_cost` whose value is fixed to `cost`.

        If a component named f`{flow_type}_cost` already exists on the
        FlowsheetCostingBlock, then an error is raised unless f`{flow_type}_cost`
        is `cost`. If f`{flow_type}_cost` is `cost`, no error is raised and
        the existing component f`{flow_type}_cost` is used to cost the flow.

        Args:
            flow_type: string name to represent flow type
            cost: a Pyomo expression with units representing the flow cost
        """

        flow_cost_name = flow_type + "_cost"
        current_flow_cost = self.component(flow_cost_name)
        if (current_flow_cost is None) and (not is_constant_up_to_units(cost)):
            cost_expr = pyo.Expression(expr=cost)
            self.add_component(flow_cost_name, cost_expr)
            super().register_flow_type(flow_type, cost_expr)
        else:
            # all other cases are handled in the base class
            super().register_flow_type(flow_type, cost)

    def plot_LCOW_breakdown(self, **kwargs):
        return plot_LCOW_breakdown(self, _log, **kwargs)

    def plot_SEC_breakdown(self, **kwargs):
        return plot_SEC_breakdown(self, _log, **kwargs)


@declare_process_block_class("WaterTAPCosting")
class WaterTAPCostingData(WaterTAPCostingBlockData):
    def build_global_params(self):

        super().build_global_params()

        # Build flowsheet level costing components
        # These are the global parameters
        self.total_investment_factor = pyo.Var(
            initialize=1.0,
            doc="Total investment factor [investment cost/equipment cost]",
            units=pyo.units.dimensionless,
        )
        # 0.03 is an annual fraction; convert it to the selected base period
        self.maintenance_labor_chemical_factor = pyo.Var(
            initialize=0.03
            * pyo.value(
                pyo.units.convert(pyo.units.year**-1, to_units=self.base_period**-1)
            ),
            doc="Maintenance-labor-chemical factor [fraction of equipment cost/base period]",
            units=self.base_period**-1,
        )

        self.fix_all_vars()
        self.capital_recovery_factor.unfix()


@declare_process_block_class("WaterTAPCostingDetailed")
class WaterTAPCostingDetailedData(WaterTAPCostingBlockData):
    def build_global_params(self):
        """
        To minimize overhead, only create global parameters for now.
        Unit-specific parameters will be added as sub-Blocks on a case-by-case
        basis as a unit of that type is costed.
        """
        super().build_global_params()

        annual_to_base_period = pyo.value(
            pyo.units.convert(pyo.units.year**-1, to_units=self.base_period**-1)
        )

        # Costing factors
        self.land_cost_percent_FCI = pyo.Var(
            units=pyo.units.dimensionless,
            doc="Land cost as % FCI",
            initialize=0.0,
        )
        self.working_capital_percent_FCI = pyo.Var(
            units=pyo.units.dimensionless,
            doc="Working capital as % FCI",
            initialize=0.0,
        )
        self.salaries_percent_FCI = pyo.Var(
            units=1 / self.base_period,
            doc="Salaries as % FCI",
            initialize=0.001 * (0.03 / 0.0149) * annual_to_base_period,
        )
        self.benefit_percent_of_salary = pyo.Var(
            units=pyo.units.dimensionless,
            doc="Benefits as % salaries",
            initialize=0.9,
        )
        self.maintenance_costs_percent_FCI = pyo.Var(
            units=1 / self.base_period,
            doc="Maintenance and contingency costs as % FCI",
            initialize=0.008 * (0.03 / 0.0149) * annual_to_base_period,
        )
        self.laboratory_fees_percent_FCI = pyo.Var(
            units=1 / self.base_period,
            doc="Laboratory fees as % FCI",
            initialize=0.003 * (0.03 / 0.0149) * annual_to_base_period,
        )
        self.insurance_and_taxes_percent_FCI = pyo.Var(
            units=1 / self.base_period,
            doc="Insurance and taxes as % FCI",
            initialize=0.002 * (0.03 / 0.0149) * annual_to_base_period,
        )

        self.total_investment_factor = pyo.Expression(
            expr=1.0 + self.working_capital_percent_FCI + self.land_cost_percent_FCI,
            doc="Total investment factor [investment cost/equipment cost]",
        )

        self.maintenance_labor_chemical_factor = pyo.Expression(
            expr=pyo.units.convert(
                self.salaries_percent_FCI
                + self.benefit_percent_of_salary * self.salaries_percent_FCI
                + self.maintenance_costs_percent_FCI
                + self.laboratory_fees_percent_FCI
                + self.insurance_and_taxes_percent_FCI,
                to_units=1 / self.base_period,
            ),
            doc="Maintenance-labor-chemical factor [fraction of equipment cost/base period]",
        )

        self.fix_all_vars()
        self.capital_recovery_factor.unfix()

    def build_process_costs(self):
        """
        Calculating process wide costs.
        """
        # add the "basic" process costs
        super().build_process_costs()

        # now the detailed breakdowns
        # Other capital costs
        self.land_cost = pyo.Expression(
            expr=self.land_cost_percent_FCI * self.aggregate_capital_cost,
            doc="Land costs - based on aggregate capital costs",
        )
        self.working_capital = pyo.Expression(
            expr=self.working_capital_percent_FCI * self.aggregate_capital_cost,
            doc="Working capital - based on aggregate capital costs",
        )

        # Other fixed costs
        self.salary_cost = pyo.Expression(
            expr=self.salaries_percent_FCI * self.aggregate_capital_cost,
            doc="Salary costs - based on aggregate capital costs",
        )
        self.benefits_cost = pyo.Expression(
            expr=self.benefit_percent_of_salary
            * self.salaries_percent_FCI
            * self.aggregate_capital_cost,
            doc="Benefits costs - based on percentage of salary costs",
        )
        self.maintenance_cost = pyo.Expression(
            expr=self.maintenance_costs_percent_FCI * self.aggregate_capital_cost,
            doc="Maintenance costs - based on aggregate capital costs",
        )
        self.laboratory_cost = pyo.Expression(
            expr=self.laboratory_fees_percent_FCI * self.aggregate_capital_cost,
            doc="Laboratory costs - based on aggregate capital costs",
        )
        self.insurance_and_taxes_cost = pyo.Expression(
            expr=self.insurance_and_taxes_percent_FCI * self.aggregate_capital_cost,
            doc="Insurance and taxes costs - based on aggregate capital costs",
        )

    def cost_process(self):
        """
        This method constructs the process-level costing components based on
        the registered unit operations and flows.

        This first aggregates the costs from all the registered units and
        flows, and then calls the build_process_costs method from the
        associated costing package.
        """

        self.aggregate_costs()
        self.build_process_costs()
