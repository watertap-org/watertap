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
Modified CSTR model which includes vapor and liquid phase outlets.

This is copied from the standard IDAES CSTR with the addition of mass transfer
terms and extra port for second phase.

Assumptions:
     * Steady-state only
     * Liquid phase property package has a single phase named Liq
     * Vapor phase property package has a single phase named Vap
     * Liquid and vapor phase properties need not have the same component lists

Model formulated from:

Rosen, C. and Jeppsson, U., 2006.
Aspects on ADM1 Implementation within the BSM2 Framework.
Department of Industrial Electrical Engineering and Automation, Lund University, Lund, Sweden, pp.1-35.
"""

from contextlib import contextmanager
from enum import Enum

# Import Pyomo libraries
from pyomo.common.config import ConfigBlock, ConfigValue, In, Bool
from pyomo.environ import (
    Reference,
    Var,
    Constraint,
    Param,
    units as pyunits,
    check_optimal_termination,
    value,
    log,
    Suffix,
    NonNegativeReals,
)

# Import IDAES cores
from idaes.core import (
    ControlVolume0DBlock,
    declare_process_block_class,
    MaterialBalanceType,
    EnergyBalanceType,
    MaterialFlowBasis,
    MomentumBalanceType,
    UnitModelBlockData,
    useDefault,
)
from idaes.core.util.config import (
    is_physical_parameter_block,
    is_reaction_parameter_block,
)

import idaes.logger as idaeslog
from idaes.core.util import scaling as iscale
from watertap.core.solvers import get_solver

from idaes.core.util.model_statistics import degrees_of_freedom
from idaes.core.util.constants import Constants
from idaes.core.util.exceptions import ConfigurationError, InitializationError
from idaes.core.util.tables import create_stream_table_dataframe
from idaes.core.scaling import CustomScalerBase, ConstraintScalingScheme

from watertap.costing.unit_models.anaerobic_digester import cost_anaerobic_digester

__author__ = "Alejandro Garciadiego, Andrew Lee, Xinhong Liu, Marcus Holly"


class ADScaler(CustomScalerBase):
    """
    Default modular scaler for anaerobic digester.

    This Scaler relies on the associated property and reaction packages,
    either through user provided options (submodel_scalers argument) or by default
    Scalers assigned to the packages.
    """

    DEFAULT_SCALING_FACTORS = {
        "volume": 1e-2,
        "KH_h2": 1e4,
        "KH_co2": 1e2,
        "KH_ch4": 1e2,
        # TODO: Revisit the heat scaling factor
        "heat": 1e1,
        "hydraulic_retention_time": 1e-6,
        "electricity_consumption": 1e-1,
        "rate_reaction_generation": 1e3,
        "rate_reaction_extent": 1e3,
        "mass_transfer_term": 1e4,
        "enthalpy_transfer": 1e-1,
    }

    def variable_scaling_routine(
        self, model, overwrite: bool = False, submodel_scalers: dict = None
    ):
        """
        Routine to apply scaling factors to variables in model.

        Args:
            model: model to be scaled
            overwrite: whether to overwrite existing scaling factors
            submodel_scalers: dict of Scalers to use for sub-models, keyed by submodel local name

        Returns:
            None
        """
        # Call scaling methods for sub-models
        self.call_submodel_scaler_method(
            submodel=model.liquid_phase.properties_in,
            method="variable_scaling_routine",
            submodel_scalers=submodel_scalers,
            overwrite=overwrite,
        )
        self.propagate_state_scaling(
            target_state=model.liquid_phase.properties_out,
            source_state=model.liquid_phase.properties_in,
            overwrite=overwrite,
        )

        self.call_submodel_scaler_method(
            submodel=model.liquid_phase.properties_out,
            method="variable_scaling_routine",
            submodel_scalers=submodel_scalers,
            overwrite=overwrite,
        )
        self.call_submodel_scaler_method(
            submodel=model.liquid_phase.reactions,
            method="variable_scaling_routine",
            submodel_scalers=submodel_scalers,
            overwrite=overwrite,
        )

        self.call_submodel_scaler_method(
            submodel=model.vapor_phase,
            method="variable_scaling_routine",
            submodel_scalers=submodel_scalers,
            overwrite=overwrite,
        )

        # Scaling variables
        self.scale_variable_by_default(
            model.liquid_phase.volume[0], overwrite=overwrite
        )
        self.scale_variable_by_default(model.liquid_phase.heat[0], overwrite=overwrite)
        self.scale_variable_by_default(model.KH_h2[0], overwrite=overwrite)
        self.scale_variable_by_default(model.KH_co2[0], overwrite=overwrite)
        self.scale_variable_by_default(model.KH_ch4[0], overwrite=overwrite)
        self.scale_variable_by_default(
            model.hydraulic_retention_time[0], overwrite=overwrite
        )
        self.scale_variable_by_default(
            model.electricity_consumption[0], overwrite=overwrite
        )
        self.scale_variable_by_default(
            model.liquid_phase.enthalpy_transfer[0],
            overwrite=overwrite,
        )
        for c in model.config.liquid_property_package.component_list:
            self.scale_variable_by_default(
                model.liquid_phase.rate_reaction_generation[0, "Liq", c],
                overwrite=overwrite,
            )
            self.scale_variable_by_default(
                model.liquid_phase.mass_transfer_term[0, "Liq", c],
                overwrite=overwrite,
            )
        for rxn in model.config.reaction_package.rate_reaction_idx:
            self.scale_variable_by_default(
                model.liquid_phase.rate_reaction_extent[0, rxn], overwrite=overwrite
            )

    def constraint_scaling_routine(
        self, model, overwrite: bool = False, submodel_scalers: dict = None
    ):
        """
        Routine to apply scaling factors to constraints in model.

        Submodel Scalers are called for the property and reaction blocks. All other constraints
        are scaled using the inverse maximum scheme.

        Args:
            model: model to be scaled
            overwrite: whether to overwrite existing scaling factors
            submodel_scalers: dict of Scalers to use for sub-models, keyed by submodel local name

        Returns:
            None
        """
        # Call scaling methods for sub-models
        self.call_submodel_scaler_method(
            submodel=model.liquid_phase.properties_in,
            method="constraint_scaling_routine",
            submodel_scalers=submodel_scalers,
            overwrite=overwrite,
        )
        self.call_submodel_scaler_method(
            submodel=model.liquid_phase.properties_out,
            method="constraint_scaling_routine",
            submodel_scalers=submodel_scalers,
            overwrite=overwrite,
        )
        self.call_submodel_scaler_method(
            submodel=model.liquid_phase.reactions,
            method="constraint_scaling_routine",
            submodel_scalers=submodel_scalers,
            overwrite=overwrite,
        )

        # Scale unit level constraints
        self.scale_constraint_by_nominal_value(
            model.CO2_Henrys_law[0],
            scheme=ConstraintScalingScheme.inverseMinimum,
            overwrite=overwrite,
        )
        self.scale_constraint_by_nominal_value(
            model.Ch4_Henrys_law[0],
            scheme=ConstraintScalingScheme.inverseMinimum,
            overwrite=overwrite,
        )
        self.scale_constraint_by_nominal_value(
            model.H2_Henrys_law[0],
            scheme=ConstraintScalingScheme.inverseMaximum,
            overwrite=overwrite,
        )
        self.scale_constraint_by_nominal_value(
            model.outlet_P[0],
            scheme=ConstraintScalingScheme.inverseMaximum,
            overwrite=overwrite,
        )
        for i in model.config.liquid_property_package.component_list:
            self.scale_constraint_by_nominal_value(
                model.unit_material_balance[0, i],
                scheme=ConstraintScalingScheme.inverseMaximum,
                overwrite=overwrite,
            )
        self.scale_constraint_by_nominal_value(
            model.Sh2_conc[0],
            scheme=ConstraintScalingScheme.inverseMinimum,
            overwrite=overwrite,
        )
        self.scale_constraint_by_nominal_value(
            model.Sch4_conc[0],
            scheme=ConstraintScalingScheme.inverseMaximum,
            overwrite=overwrite,
        )
        self.scale_constraint_by_nominal_value(
            model.Sco2_conc[0],
            scheme=ConstraintScalingScheme.inverseMaximum,
            overwrite=overwrite,
        )
        self.scale_constraint_by_nominal_value(
            model.flow_vol_vap[0],
            scheme=ConstraintScalingScheme.inverseMaximum,
            overwrite=overwrite,
        )
        self.scale_constraint_by_nominal_value(
            model.ad_total_volume[0],
            scheme=ConstraintScalingScheme.inverseMinimum,
            overwrite=overwrite,
        )
        self.scale_constraint_by_nominal_value(
            model.AD_retention_time[0],
            scheme=ConstraintScalingScheme.inverseMaximum,
            overwrite=overwrite,
        )
        for rxn in model.config.reaction_package.rate_reaction_idx:
            self.scale_constraint_by_nominal_value(
                model.ad_performance_eqn[0, rxn],
                scheme=ConstraintScalingScheme.inverseMaximum,
                overwrite=overwrite,
            )
        self.scale_constraint_by_nominal_value(
            model.unit_temperature_equality[0],
            scheme=ConstraintScalingScheme.inverseMinimum,
            overwrite=overwrite,
        )
        self.scale_constraint_by_nominal_value(
            model.unit_electricity_consumption[0],
            scheme=ConstraintScalingScheme.inverseMaximum,
            overwrite=overwrite,
        )


class ADInitializationMethod(Enum):
    # Original routine: simplified-chemistry solve from the default guess.
    standard = 0
    # Healthy-root routine. Selects the ADM1 (BSM2) or modified ADM1 (BSM2-P)
    # variant automatically from the liquid property package.
    healthy_root_auto = 1


def _methanogen_reaction_keys(reaction_package):
    """Return the acetoclastic and hydrogenotrophic methanogenesis reaction keys
    for an ADM1-family reaction package, detected from the rate-reaction
    stoichiometry (S_ac -> CH4 and S_h2 -> CH4). Package-agnostic: works for both
    standard ADM1 (R11/R12) and modified ADM1 (R10/R11) without hard-coded keys.
    """
    st = reaction_package.rate_reaction_stoichiometry
    keys = []
    for target, coeff_ok in (("S_ac", lambda v: v == -1), ("S_h2", lambda v: v < 0)):
        keys.extend(
            sorted(
                {
                    rxn
                    for (rxn, phase, comp) in st
                    if phase == "Liq"
                    and comp == target
                    and coeff_ok(value(st[(rxn, phase, comp)]))
                    and (rxn, "Liq", "S_ch4") in st
                    and value(st[(rxn, "Liq", "S_ch4")]) > 0
                }
            )
        )
    return keys


@declare_process_block_class("AD")
class ADData(UnitModelBlockData):
    """
    AD Unit Model Class
    """

    default_scaler = ADScaler

    CONFIG = UnitModelBlockData.CONFIG()

    CONFIG.declare(
        "material_balance_type",
        ConfigValue(
            default=MaterialBalanceType.useDefault,
            domain=In(MaterialBalanceType),
            description="Material balance construction flag",
            doc="""Indicates what type of mass balance should be constructed,
**default** - MaterialBalanceType.useDefault.
**Valid values:** {
**MaterialBalanceType.useDefault - refer to property package for default
balance type
**MaterialBalanceType.none** - exclude material balances,
**MaterialBalanceType.componentPhase** - use phase component balances,
**MaterialBalanceType.componentTotal** - use total component balances,
**MaterialBalanceType.elementTotal** - use total element balances,
**MaterialBalanceType.total** - use total material balance.}""",
        ),
    )
    CONFIG.declare(
        "energy_balance_type",
        ConfigValue(
            default=EnergyBalanceType.useDefault,
            domain=In(EnergyBalanceType),
            description="Energy balance construction flag",
            doc="""Indicates what type of energy balance should be constructed,
**default** - EnergyBalanceType.useDefault.
**Valid values:** {
**EnergyBalanceType.useDefault - refer to property package for default
balance type
**EnergyBalanceType.none** - exclude energy balances,
**EnergyBalanceType.enthalpyTotal** - single enthalpy balance for material,
**EnergyBalanceType.enthalpyPhase** - enthalpy balances for each phase,
**EnergyBalanceType.energyTotal** - single energy balance for material,
**EnergyBalanceType.energyPhase** - energy balances for each phase.}""",
        ),
    )
    CONFIG.declare(
        "momentum_balance_type",
        ConfigValue(
            default=MomentumBalanceType.pressureTotal,
            domain=In(MomentumBalanceType),
            description="Momentum balance construction flag",
            doc="""Indicates what type of momentum balance should be constructed,
**default** - MomentumBalanceType.pressureTotal.
**Valid values:** {
**MomentumBalanceType.none** - exclude momentum balances,
**MomentumBalanceType.pressureTotal** - single pressure balance for material,
**MomentumBalanceType.pressurePhase** - pressure balances for each phase,
**MomentumBalanceType.momentumTotal** - single momentum balance for material,
**MomentumBalanceType.momentumPhase** - momentum balances for each phase.}""",
        ),
    )
    CONFIG.declare(
        "has_heat_transfer",
        ConfigValue(
            default=False,
            domain=Bool,
            description="Heat transfer term construction flag",
            doc="""Indicates whether terms for heat transfer should be constructed,
**default** - False.
**Valid values:** {
**True** - include heat transfer terms,
**False** - exclude heat transfer terms.}""",
        ),
    )
    CONFIG.declare(
        "has_pressure_change",
        ConfigValue(
            default=False,
            domain=Bool,
            description="Pressure change term construction flag",
            doc="""Indicates whether terms for pressure change should be
constructed,
**default** - False.
**Valid values:** {
**True** - include pressure change terms,
**False** - exclude pressure change terms.}""",
        ),
    )
    CONFIG.declare(
        "has_equilibrium_reactions",
        ConfigValue(
            default=False,
            domain=Bool,
            description="Equilibrium reaction construction flag",
            doc="""Indicates whether terms for equilibrium controlled reactions
should be constructed,
**default** - True.
**Valid values:** {
**True** - include equilibrium reaction terms,
**False** - exclude equilibrium reaction terms.}""",
        ),
    )
    CONFIG.declare(
        "has_phase_equilibrium",
        ConfigValue(
            default=False,
            domain=Bool,
            description="Phase equilibrium construction flag",
            doc="""Indicates whether terms for phase equilibrium should be
constructed,
**default** = False.
**Valid values:** {
**True** - include phase equilibrium terms
**False** - exclude phase equilibrium terms.}""",
        ),
    )
    CONFIG.declare(
        "has_heat_of_reaction",
        ConfigValue(
            default=False,
            domain=Bool,
            description="Heat of reaction term construction flag",
            doc="""Indicates whether terms for heat of reaction terms should be
constructed,
**default** - False.
**Valid values:** {
**True** - include heat of reaction terms,
**False** - exclude heat of reaction terms.}""",
        ),
    )
    CONFIG.declare(
        "liquid_property_package",
        ConfigValue(
            default=useDefault,
            domain=is_physical_parameter_block,
            description="Property package to use for liquid phase",
            doc="""Property parameter object used to define property calculations
for the liquid phase,
**default** - useDefault.
**Valid values:** {
**useDefault** - use default package from parent model or flowsheet,
**PropertyParameterObject** - a PropertyParameterBlock object.}""",
        ),
    )
    CONFIG.declare(
        "liquid_property_package_args",
        ConfigBlock(
            implicit=True,
            description="Arguments to use for constructing liquid phase properties",
            doc="""A ConfigBlock with arguments to be passed to liquid phase
property block(s) and used when constructing these,
**default** - None.
**Valid values:** {
see property package for documentation.}""",
        ),
    )
    CONFIG.declare(
        "vapor_property_package",
        ConfigValue(
            default=useDefault,
            domain=is_physical_parameter_block,
            description="Property package to use for vapor phase",
            doc="""Property parameter object used to define property calculations
for the vapor phase,
**default** - useDefault.
**Valid values:** {
**useDefault** - use default package from parent model or flowsheet,
**PropertyParameterObject** - a PropertyParameterBlock object.}""",
        ),
    )
    CONFIG.declare(
        "vapor_property_package_args",
        ConfigBlock(
            implicit=True,
            description="Arguments to use for constructing vapor phase properties",
            doc="""A ConfigBlock with arguments to be passed to vapor phase
property block(s) and used when constructing these,
**default** - None.
**Valid values:** {
see property package for documentation.}""",
        ),
    )
    CONFIG.declare(
        "reaction_package",
        ConfigValue(
            default=None,
            domain=is_reaction_parameter_block,
            description="Reaction package to use for control volume",
            doc="""Reaction parameter object used to define reaction calculations,
**default** - None.
**Valid values:** {
**None** - no reaction package,
**ReactionParameterBlock** - a ReactionParameterBlock object.}""",
        ),
    )
    CONFIG.declare(
        "reaction_package_args",
        ConfigBlock(
            implicit=True,
            description="Arguments to use for constructing reaction packages",
            doc="""A ConfigBlock with arguments to be passed to a reaction block(s)
and used when constructing these,
**default** - None.
**Valid values:** {
see reaction package for documentation.}""",
        ),
    )
    CONFIG.declare(
        "initialization_method",
        ConfigValue(
            default=ADInitializationMethod.standard,
            domain=In(ADInitializationMethod),
            description="Initialization strategy for the digester",
            doc="""The ADM1 digester has a washout root (no methanogen biomass,
no CH4) and a methane-producing ("healthy") root, and a cold solve can land on
the washout root. The healthy-root method seeds the methanogen biomass so the
solve lands on the healthy root.
**default** - ADInitializationMethod.standard.
**Valid values:** {
**ADInitializationMethod.standard** - original routine, no seeding,
**ADInitializationMethod.healthy_root_auto** - healthy-root routine, with the
variant chosen from the liquid property package. If S_IP is a component, the
modified ADM1 variant is used (reduced seed, simplified-chemistry solve followed
by a full-equation solve); otherwise the standard ADM1 variant is used (full
seed, two-stage solve with methanogen pH inhibition relaxed first).}""",
        ),
    )

    # Healthy-root seeds for the digester liquid outlet (kg/m3). Only components
    # present in the liquid property package are applied.
    _HEALTHY_SEED_ADM1 = {
        "S_su": 0.012,
        "S_aa": 0.005,
        "S_fa": 0.10,
        "S_va": 0.012,
        "S_bu": 0.013,
        "S_pro": 0.017,
        "S_ac": 0.20,
        "S_h2": 2e-7,
        "S_ch4": 0.055,
        "X_ch": 0.03,
        "X_pr": 0.10,
        "X_li": 0.03,
        "X_su": 0.5,
        "X_aa": 1.0,
        "X_fa": 0.3,
        "X_c4": 0.4,
        "X_pro": 0.15,
        "X_ac": 0.8,
        "X_h2": 0.35,
        "X_c": 3.0,
    }
    _HEALTHY_SEED_MODIFIED_ADM1 = {
        "S_ac": 0.20,
        "S_h2": 2e-7,
        "S_ch4": 0.055,
        "X_ac": 0.8,
        "X_h2": 0.35,
    }

    def build(self):
        """
        Begin building model (pre-DAE transformation).
        Args:
            None
        Returns:
            None
        """
        # Call UnitModel.build to setup dynamics
        super(ADData, self).build()

        self.scaling_factor = Suffix(direction=Suffix.EXPORT)

        # Check phase lists match assumptions
        if self.config.vapor_property_package.phase_list != ["Vap"]:
            raise ConfigurationError(
                f"{self.name} Anaerobic digester model requires that the vapor "
                f"phase property package have a single phase named 'Vap'"
            )
        if self.config.liquid_property_package.phase_list != ["Liq"]:
            raise ConfigurationError(
                f"{self.name} Anaerobic digester model requires that the liquid "
                f"phase property package have a single phase named 'Liq'"
            )

        # Check for at least one common component in component lists
        if not any(
            j in self.config.vapor_property_package.component_list
            for j in self.config.liquid_property_package.component_list
        ):
            raise ConfigurationError(
                f"{self.name} Anaerobic digester model requires that the liquid "
                f"and vapor phase property packages have at least one "
                f"common component."
            )

        self.liquid_phase = ControlVolume0DBlock(
            dynamic=self.config.dynamic,
            has_holdup=self.config.has_holdup,
            property_package=self.config.liquid_property_package,
            property_package_args=self.config.liquid_property_package_args,
            reaction_package=self.config.reaction_package,
            reaction_package_args=self.config.reaction_package_args,
        )

        self.liquid_phase.add_state_blocks(
            has_phase_equilibrium=self.config.has_phase_equilibrium
        )

        self.liquid_phase.add_reaction_blocks(
            has_equilibrium=self.config.has_equilibrium_reactions
        )

        # Separate liquid and vapor phases means that phase equilibrium will
        # be handled at the unit model level, thus has_phase_equilibrium is
        # False, but has_mass_transfer is True.
        self.liquid_phase.add_material_balances(
            balance_type=self.config.material_balance_type,
            has_rate_reactions=True,
            has_equilibrium_reactions=self.config.has_equilibrium_reactions,
            has_phase_equilibrium=self.config.has_phase_equilibrium,
            has_mass_transfer=True,
        )

        # Need to include enthalpy transfer term for the mass transfer
        self.liquid_phase.add_energy_balances(
            balance_type=self.config.energy_balance_type,
            has_heat_transfer=True,
            has_enthalpy_transfer=True,
        )

        self.liquid_phase.add_momentum_balances(
            balance_type=self.config.momentum_balance_type,
            has_pressure_change=self.config.has_pressure_change,
        )

        # ---------------------------------------------------------------------
        # Add single state block for vapor phase
        tmp_dict = dict(**self.config.vapor_property_package_args)
        tmp_dict["has_phase_equilibrium"] = False
        tmp_dict["defined_state"] = False
        self.vapor_phase = self.config.vapor_property_package.build_state_block(
            self.flowsheet().time, doc="Vapor phase properties", **tmp_dict
        )

        # ---------------------------------------------------------------------
        # Check flow basis is compatible
        # TODO : Could add code to convert flow bases, but not now
        t_init = self.flowsheet().time.first()
        if (
            self.vapor_phase[t_init].get_material_flow_basis()
            != self.liquid_phase.properties_out[t_init].get_material_flow_basis()
        ):
            raise ConfigurationError(
                f"{self.name} vapor and liquid property packages must use the "
                f"same material flow basis."
            )

        self.liquid_phase.add_geometry()

        # Add Ports
        self.add_inlet_port(name="inlet", block=self.liquid_phase, doc="Liquid feed")
        self.add_outlet_port(
            name="liquid_outlet", block=self.liquid_phase, doc="Bottoms stream"
        )
        self.add_outlet_port(
            name="vapor_outlet",
            block=self.vapor_phase,
            doc="Vapor stream from reactor",
        )

        # ---------------------------------------------------------------------
        # Add unit level constraints
        # First, need the union and intersection of component lists
        all_comps = (
            self.vapor_phase.component_list
            | self.liquid_phase.properties_out.component_list
        )
        common_comps = (
            self.vapor_phase.component_list
            & self.liquid_phase.properties_out.component_list
        )

        # Get units for unit conversion
        vunits = self.config.vapor_property_package.get_metadata().get_derived_units
        lunits = self.config.liquid_property_package.get_metadata().get_derived_units
        flow_basis = self.vapor_phase[t_init].get_material_flow_basis()
        if flow_basis == MaterialFlowBasis.molar:
            fb = "flow_mole"
        elif flow_basis == MaterialFlowBasis.mass:
            fb = "flow_mass"
        else:
            raise ConfigurationError(
                f"{self.name} Anaerobicdigester only supports mass or molar "
                f"basis for MaterialFlowBasis."
            )

        # Add object references
        self.volume_liquid = Reference(self.liquid_phase.volume[:])

        self.hydraulic_retention_time = Var(
            self.flowsheet().time,
            initialize=1641600,
            domain=NonNegativeReals,
            units=pyunits.s,
            doc="Hydraulic retention time",
        )

        self.volume_AD = Var(
            self.flowsheet().time,
            initialize=3700,
            domain=NonNegativeReals,
            units=lunits("volume"),
            doc="Total volume of anaerobic digester",
        )

        self.volume_vapor = Var(
            self.flowsheet().time,
            initialize=300,
            domain=NonNegativeReals,
            units=lunits("volume"),
            doc="Volume of the gas",
        )

        self.k_p = Param(
            initialize=5e4,
            mutable=True,
            units=pyunits.m**3 / pyunits.day / pyunits.bar,
            doc="friction parameter",
        )
        # TODO: use Henry's law constant for co2 already created in ADM1 rxn model
        self.KH_co2 = Var(
            self.flowsheet().time,
            initialize=0.02715,
            domain=NonNegativeReals,
            units=pyunits.kmol / pyunits.m**3 * pyunits.bar**-1,
            doc="CO2 Henry's law coefficient",
        )
        # TODO: move henry's law constants to ADM1 rxn model and/or ADM1 vapor prop model
        self.KH_ch4 = Var(
            self.flowsheet().time,
            initialize=0.00116,
            domain=NonNegativeReals,
            units=pyunits.kmol / pyunits.m**3 * pyunits.bar**-1,
            doc="CH4 Henry's law coefficient",
        )
        self.KH_h2 = Var(
            self.flowsheet().time,
            initialize=7.38e-4,
            domain=NonNegativeReals,
            units=pyunits.kmol / pyunits.m**3 * pyunits.bar**-1,
            doc="H2 Henry's law coefficient",
        )
        # TODO: consider moving KLA to prop model and make name consistent with name used on cstr_injection/asm1
        self.K_La = Param(
            initialize=200,
            units=pyunits.day**-1,
            mutable=True,
            doc="Gas-liquid transfer coefficient",
        )
        self.electricity_consumption = Var(
            self.flowsheet().time,
            units=pyunits.kW,
            bounds=(0, None),
            doc="Electricity consumption of unit",
        )
        # The value is taken from Maravelias' data
        self.energy_electric_flow_vol_inlet = Param(
            initialize=3.35,
            units=pyunits.kWh / pyunits.m**3,
            mutable=True,
            doc="Electricity intensity with respect to inlet flow",
        )

        def CO2_Henrys_law_rule(self, t):
            return log(
                self.KH_co2[t] / (pyunits.kmol / pyunits.m**3 * pyunits.bar**-1)
            ) == (
                log(0.035)
                + -19410
                / pyunits.mole
                * pyunits.joule
                / (Constants.gas_constant)
                * (
                    (1 / self.config.vapor_property_package.temperature_ref)
                    - (1 / self.vapor_phase[t].temperature)
                )
            )

        self.CO2_Henrys_law = Constraint(
            self.flowsheet().time,
            rule=CO2_Henrys_law_rule,
            doc="CO2 Henry's law coefficient constraint",
        )

        def Ch4_Henrys_law_rule(self, t):
            return log(
                self.KH_ch4[t] / (pyunits.kmol / pyunits.m**3 * pyunits.bar**-1)
            ) == (
                log(0.0014)
                + -14240
                / pyunits.mole
                * pyunits.joule
                / (Constants.gas_constant)
                * (
                    (1 / self.config.vapor_property_package.temperature_ref)
                    - (1 / self.vapor_phase[t].temperature)
                )
            )

        self.Ch4_Henrys_law = Constraint(
            self.flowsheet().time,
            rule=Ch4_Henrys_law_rule,
            doc="Ch4 Henry's law coefficient constraint",
        )

        def H2_Henrys_law_rule(self, t):
            return log(
                self.KH_h2[t] / (pyunits.kmol / pyunits.m**3 * pyunits.bar**-1)
            ) == (
                log(7.8e-4)
                + -4180
                / pyunits.mole
                * pyunits.joule
                / (Constants.gas_constant)
                * (
                    (1 / self.config.vapor_property_package.temperature_ref)
                    - (1 / self.vapor_phase[t].temperature)
                )
            )

        self.H2_Henrys_law = Constraint(
            self.flowsheet().time,
            rule=H2_Henrys_law_rule,
            doc="H2 Henry's law coefficient constraint",
        )

        def outlet_P_rule(self, t):
            return self.vapor_phase[t].pressure == (
                sum(
                    self.vapor_phase[t].pressure_sat[j]
                    for j in self.config.vapor_property_package.component_list
                )
            )

        self.outlet_P = Constraint(
            self.flowsheet().time,
            rule=outlet_P_rule,
            doc="Outlet vapor phase pressure",
        )

        # Material balances
        def rule_material_balance(self, t, j):
            if j in common_comps:
                # Component is in equilibrium
                # Mass transfer equals vapor flowrate
                return self.liquid_phase.mass_transfer_term[
                    t, "Liq", j
                ] == -self.vapor_phase[t].get_material_flow_terms("Vap", j)

            elif j == "S_IC":
                # Mass transfer term is zero, no vapor flowrate
                return self.liquid_phase.mass_transfer_term[
                    t, "Liq", j
                ] == -self.vapor_phase[t].get_material_flow_terms("Vap", "S_co2")

            elif j in self.liquid_phase.properties_out.component_list:
                # No mass transfer term
                # Set vapor flowrate to an arbitary small value
                return self.liquid_phase.mass_transfer_term[t, "Liq", j] == 0 * lunits(
                    fb
                )

        self.unit_material_balance = Constraint(
            self.flowsheet().time,
            self.liquid_phase.properties_out.component_list,
            rule=rule_material_balance,
            doc="Unit level material balances",
        )

        def Sh2_conc_rule(self, t):
            return self.liquid_phase.mass_transfer_term[t, "Liq", "S_h2"] == -1 * (
                pyunits.convert(self.K_La, to_units=1 / pyunits.s)
                * (
                    self.liquid_phase.properties_out[t].conc_mass_comp["S_h2"]
                    - 16
                    * pyunits.kg
                    / pyunits.kmol
                    * pyunits.convert(
                        self.KH_h2[t],
                        to_units=pyunits.kmol / pyunits.m**3 * pyunits.Pa**-1,
                    )
                    * self.vapor_phase[t].pressure_sat["S_h2"]
                )
                * self.volume_liquid[t]
            )

        self.Sh2_conc = Constraint(
            self.flowsheet().time,
            rule=Sh2_conc_rule,
            doc="Mass transfer rate of H2 gas vap",
        )

        def Sch4_conc_rule(self, t):
            return self.liquid_phase.mass_transfer_term[t, "Liq", "S_ch4"] == -1 * (
                pyunits.convert(self.K_La, to_units=1 / pyunits.s)
                * (
                    self.liquid_phase.properties_out[t].conc_mass_comp["S_ch4"]
                    - 64
                    * pyunits.kg
                    / pyunits.kmol
                    * pyunits.convert(
                        self.KH_ch4[t],
                        to_units=pyunits.kmol / pyunits.m**3 * pyunits.Pa**-1,
                    )
                    * self.vapor_phase[t].pressure_sat["S_ch4"]
                )
                * self.volume_liquid[t]
            )

        self.Sch4_conc = Constraint(
            self.flowsheet().time,
            rule=Sch4_conc_rule,
            doc="Mass transfer rate of CH4 gas vap",
        )

        def Sco2_conc_rule(self, t):
            return self.liquid_phase.mass_transfer_term[t, "Liq", "S_IC"] == -1 * (
                pyunits.convert(self.K_La, to_units=1 / pyunits.s)
                * 12
                * pyunits.kg
                / pyunits.kmol
                * (
                    self.liquid_phase.reactions[t].conc_mol_co2
                    - pyunits.convert(
                        self.KH_co2[t],
                        to_units=pyunits.kmol / pyunits.m**3 * pyunits.Pa**-1,
                    )
                    * self.vapor_phase[t].pressure_sat["S_co2"]
                )
                * self.volume_liquid[t]
            )

        self.Sco2_conc = Constraint(
            self.flowsheet().time,
            rule=Sco2_conc_rule,
            doc="Mass transfer rate of CO2 gas vap",
        )

        def flow_vol_vap_rule(self, t):
            return self.vapor_phase[t].flow_vol == (
                pyunits.convert(
                    self.k_p, to_units=pyunits.m**3 / pyunits.s / pyunits.Pa
                )
                * (self.vapor_phase[t].pressure - 101325 * pyunits.Pa)
            ) * (self.vapor_phase[t].pressure) / (101325 * pyunits.Pa)

        self.flow_vol_vap = Constraint(
            self.flowsheet().time,
            rule=flow_vol_vap_rule,
            doc="Vol flow",
        )

        def ad_total_volume_rule(self, t):
            return self.volume_AD[t] == (self.volume_liquid[t] + self.volume_vapor[t])

        self.ad_total_volume = Constraint(
            self.flowsheet().time,
            rule=ad_total_volume_rule,
            doc="Total anaerobic digester volume",
        )

        def AD_retention_time_rule(self, t):
            return (
                self.volume_AD[t]
                == self.hydraulic_retention_time[t]
                * self.liquid_phase.properties_in[t].flow_vol
            )

        self.AD_retention_time = Constraint(
            self.flowsheet().time,
            rule=AD_retention_time_rule,
            doc="Total anaerobic digester volume",
        )

        # Add AD performance equation
        def ad_performance_eqn_rule(self, t, r):
            return self.liquid_phase.rate_reaction_extent[t, r] == (
                self.volume_liquid[t] * self.liquid_phase.reactions[t].reaction_rate[r]
            )

        self.ad_performance_eqn = Constraint(
            self.flowsheet().time,
            self.config.reaction_package.rate_reaction_idx,
            rule=ad_performance_eqn_rule,
            doc="AD performance equation",
        )

        # Temperature equality constraint
        def rule_temperature_balance(self, t):
            return self.liquid_phase.properties_out[t].temperature == pyunits.convert(
                self.vapor_phase[t].temperature, to_units=lunits("temperature")
            )

        self.unit_temperature_equality = Constraint(
            self.flowsheet().time,
            rule=rule_temperature_balance,
            doc="Unit level temperature equality",
        )

        if (
            self.config.has_pressure_change is True
            and self.config.momentum_balance_type != MomentumBalanceType.none
        ):
            self.deltaP = Reference(self.liquid_phase.deltaP[:])

            # Pressure balance constraint
            def rule_pressure_balance(self, t):
                return (
                    self.deltaP[t]
                    == self.vapor_outlet.pressure[t]
                    - self.liquid_phase.properties_in[t].pressure
                )

            self.unit_pressure_balance = Constraint(
                self.flowsheet().time,
                rule=rule_pressure_balance,
                doc="Unit level pressure balance",
            )

        # Unit level energy balance
        # Energy leaving in vapor phase must be equal and opposite to enthalpy
        # transfer from liquid phase
        def rule_energy_balance(self, t):
            return self.liquid_phase.enthalpy_transfer[
                t
            ] + self.liquid_phase.properties_in[t].get_enthalpy_flow_terms(
                "Liq"
            ) == self.liquid_phase.properties_out[
                t
            ].get_enthalpy_flow_terms(
                "Liq"
            ) + self.vapor_phase[
                t
            ].get_enthalpy_flow_terms(
                "Vap"
            )

        self.unit_enthalpy_balance = Constraint(
            self.flowsheet().time,
            rule=rule_energy_balance,
            doc="Unit level enthalpy_balance",
        )

        # Electricity constraint
        def rule_electricity_consumption(self, t):
            return self.electricity_consumption[t] == (
                self.energy_electric_flow_vol_inlet
                * pyunits.convert(
                    self.liquid_phase.properties_in[t].flow_vol,
                    to_units=pyunits.m**3 / pyunits.hr,
                )
            )

        self.unit_electricity_consumption = Constraint(
            self.flowsheet().time,
            rule=rule_electricity_consumption,
            doc="Unit level electricity consumption",
        )

        # Set references to balance terms at unit level
        self.heat_duty = Reference(self.liquid_phase.heat[:])

    def _get_stream_table_contents(self, time_point=0):
        return create_stream_table_dataframe(
            {
                "Liquid Inlet": self.inlet,
                "Liquid Outlet": self.liquid_outlet,
                "Vapor Outlet": self.vapor_outlet,
            },
            time_point=time_point,
        )

    def _get_performance_contents(self, time_point=0):
        # TODO: add aggregated quantities/key metrics
        var_dict = {"Volume": self.volume_AD[time_point]}
        if hasattr(self, "heat_duty"):
            var_dict["Heat Duty"] = self.heat_duty[time_point]
        if hasattr(self, "deltaP"):
            var_dict["Pressure Change"] = self.deltaP[time_point]

        return {"vars": var_dict}

    def calculate_scaling_factors(self):
        super().calculate_scaling_factors()

        common_comps = (
            self.vapor_phase.component_list
            & self.liquid_phase.properties_out.component_list
        )

        iscale.set_scaling_factor(self.KH_co2, 1e2)
        iscale.set_scaling_factor(self.KH_ch4, 1e2)
        iscale.set_scaling_factor(self.KH_h2, 1e2)
        iscale.set_scaling_factor(self.hydraulic_retention_time, 1e-6)
        iscale.set_scaling_factor(self.volume_AD, 1e-2)
        iscale.set_scaling_factor(self.volume_vapor, 1e-2)
        iscale.set_scaling_factor(self.liquid_phase.rate_reaction_generation, 1e4)
        iscale.set_scaling_factor(self.liquid_phase.mass_transfer_term, 1e2)
        iscale.set_scaling_factor(self.liquid_phase.rate_reaction_extent, 1e4)
        iscale.set_scaling_factor(self.liquid_phase.enthalpy_transfer, 1e0)
        iscale.set_scaling_factor(self.liquid_phase.volume, 1e-2)
        iscale.set_scaling_factor(self.electricity_consumption, 1e0)
        for i, c in self.ad_performance_eqn.items():
            iscale.constraint_scaling_transform(c, 1e2)

        # TODO: improve this later; for now, this resolved some scaling issues for modified adm1 test file
        if "S_IP" in self.config.liquid_property_package.component_list:
            sf = iscale.get_scaling_factor(
                self.liquid_phase.properties_out[0].conc_mass_comp["S_IP"],
                default=1e-5,
                warning=True,
            )
            iscale.set_scaling_factor(
                self.liquid_phase.properties_out[0].conc_mass_comp["S_IP"], sf
            )
            sf = iscale.get_scaling_factor(
                self.liquid_phase.properties_out[0].conc_mass_comp["S_IN"],
                default=1e-5,
                warning=True,
            )
            iscale.set_scaling_factor(
                self.liquid_phase.properties_out[0].conc_mass_comp["S_IN"], sf
            )

        for t, v in self.flow_vol_vap.items():
            iscale.constraint_scaling_transform(
                v,
                iscale.get_scaling_factor(
                    self.vapor_phase[t].flow_vol,
                    default=1,
                    warning=True,
                ),
            )

        for (t, j), v in self.unit_material_balance.items():
            if j in common_comps:
                iscale.constraint_scaling_transform(
                    v,
                    iscale.get_scaling_factor(
                        self.liquid_phase.mass_transfer_term[t, "Liq", j],
                        default=1,
                        warning=True,
                    ),
                )
            else:
                pass  # no need to scale this constraint

        for t, v in self.unit_temperature_equality.items():
            iscale.constraint_scaling_transform(
                v,
                iscale.get_scaling_factor(
                    self.liquid_phase.properties_out[t].temperature,
                    default=1,
                    warning=True,
                ),
            )

        for t, v in self.unit_enthalpy_balance.items():
            iscale.constraint_scaling_transform(
                v,
                iscale.get_scaling_factor(
                    self.liquid_phase.enthalpy_transfer[t], default=1, warning=True
                ),
            )

        for t, v in self.outlet_P.items():
            iscale.constraint_scaling_transform(
                v,
                iscale.get_scaling_factor(
                    self.liquid_phase.properties_out[t].pressure,
                    default=1,
                    warning=True,
                ),
            )
        for t, v in self.Sh2_conc.items():
            iscale.constraint_scaling_transform(
                v,
                iscale.get_scaling_factor(
                    self.liquid_phase.properties_out[t].conc_mass_comp["S_h2"],
                    default=1,
                    warning=True,
                ),
            )
        for t, v in self.Sch4_conc.items():
            iscale.constraint_scaling_transform(
                v,
                iscale.get_scaling_factor(
                    self.liquid_phase.properties_out[t].conc_mass_comp["S_ch4"],
                    default=1,
                    warning=True,
                ),
            )
        for t, v in self.Sco2_conc.items():
            iscale.constraint_scaling_transform(
                v,
                iscale.get_scaling_factor(
                    self.liquid_phase.properties_out[t].conc_mass_comp["S_ch4"],
                    default=1,
                    warning=True,
                ),
            )

    def _initialize_standard(
        self,
        liquid_state_args=None,
        vapor_state_args=None,
        outlvl=idaeslog.NOTSET,
        solver=None,
        optarg=None,
        healthy_seed=None,
    ):
        """
        Simplified-chemistry initialization routine. Used as-is for the
        ``standard`` method, and with ``healthy_seed`` for the modified-ADM1
        variant of ``healthy_root_auto``.

        Keyword Arguments:
            liquid_state_args : a dict of arguments to be passed to the
                liquid property packages to provide an initial state for
                initialization (see documentation of the specific property
                package) (default = none).
            vapor_state_args : a dict of arguments to be passed to the
                vapor property package to provide an initial state for
                initialization (see documentation of the specific property
                package) (default = none).
            outlvl : sets output level of initialization routine
            optarg : solver options dictionary object (default=None, use
                     default solver options)
            solver : str indicating which solver to use during
                     initialization (default = None, use default IDAES solver)

        Returns:
            None
        """
        if optarg is None:
            optarg = {}

        # Check DOF
        if degrees_of_freedom(self) != 0:
            raise InitializationError(
                f"{self.name} degrees of freedom were not 0 at the beginning "
                f"of initialization. DoF = {degrees_of_freedom(self)}"
            )

        # Set solver options
        init_log = idaeslog.getInitLogger(self.name, outlvl, tag="unit")
        solve_log = idaeslog.getSolveLogger(self.name, outlvl, tag="unit")

        solverobj = get_solver(solver, optarg)

        # ---------------------------------------------------------------------
        # Initialize liquid phase control volume block

        for t, v in self.liquid_phase.properties_out[0].conc_mass_comp.items():
            v.fix()

        flags = self.liquid_phase.initialize(
            outlvl=outlvl,
            optarg=optarg,
            solver=solver,
            state_args=liquid_state_args,
            hold_state=True,
        )
        init_log.info_high("Initialization Step 1 Complete.")

        for t, v in self.liquid_phase.properties_out[0].conc_mass_comp.items():
            v.unfix()

        # ---------------------------------------------------------------------
        # Initialize vapor phase state block

        for t, v in self.vapor_phase[0].conc_mass_comp.items():
            v.fix()

        self.vapor_phase.initialize(
            outlvl=outlvl,
            optarg=optarg,
            solver=solver,
            state_args=vapor_state_args,
            hold_state=False,
        )
        for t, v in self.vapor_phase[0].conc_mass_comp.items():
            v.unfix()

        init_log.info_high("Initialization Step 2 Complete.")

        # Seed the healthy (methane-producing) root, if requested
        if healthy_seed is not None:
            props_out = self.liquid_phase.properties_out[0]
            for c, val in healthy_seed.items():
                if c in props_out.conc_mass_comp:
                    props_out.conc_mass_comp[c].set_value(val)

        # ---------------------------------------------------------------------
        # # Solve unit model
        with idaeslog.solver_log(solve_log, idaeslog.DEBUG) as slc:
            self.liquid_phase.reactions[0.0].pKW.fix()
            self.liquid_phase.reactions[0.0].pK_a_co2.fix()
            self.liquid_phase.reactions[0.0].pK_a_IN.fix()
            self.liquid_phase.reactions[0.0].Dissociation.deactivate()
            self.liquid_phase.reactions[0.0].CO2_acid_base_equilibrium.deactivate()
            self.liquid_phase.reactions[0.0].IN_acid_base_equilibrium.deactivate()
            self.KH_co2.fix()
            self.KH_ch4.fix()
            self.KH_h2.fix()
            self.CO2_Henrys_law.deactivate()
            self.Ch4_Henrys_law.deactivate()
            self.H2_Henrys_law.deactivate()

            results = solverobj.solve(self, tee=slc.tee, options={"ma27_pivtol": 1e-2})

            if not check_optimal_termination(results):
                init_log.warning(
                    f"Trouble solving unit model {self.name}, trying one more time"
                )
                results = solverobj.solve(
                    self, tee=slc.tee, options={"ma27_pivtol": 1e-2}
                )
        init_log.info_high(
            "Initialization Step 3 {}.".format(idaeslog.condition(results))
        )

        # ---------------------------------------------------------------------
        # Release states
        self.liquid_phase.release_state(flags, outlvl)

        self.liquid_phase.reactions[0.0].pKW.unfix()
        self.liquid_phase.reactions[0.0].pK_a_co2.unfix()
        self.liquid_phase.reactions[0.0].pK_a_IN.unfix()
        self.liquid_phase.reactions[0.0].Dissociation.activate()
        self.liquid_phase.reactions[0.0].CO2_acid_base_equilibrium.activate()
        self.liquid_phase.reactions[0.0].IN_acid_base_equilibrium.activate()
        self.KH_co2.unfix()
        self.KH_ch4.unfix()
        self.KH_h2.unfix()
        self.CO2_Henrys_law.activate()
        self.Ch4_Henrys_law.activate()
        self.H2_Henrys_law.activate()

        with idaeslog.solver_log(solve_log, idaeslog.DEBUG) as slc:
            results = solverobj.solve(self, tee=slc.tee, options={"ma27_pivtol": 1e-2})

        if not check_optimal_termination(results):
            raise InitializationError(
                f"{self.name} failed to initialize successfully. Please check "
                f"the output logs for more information."
            )

        init_log.info("Initialization Complete: {}".format(idaeslog.condition(results)))

    @contextmanager
    def _fixed_inlet(self):
        fixed = []
        try:
            for var in self.inlet.vars.values():
                for idx in var:
                    if not var[idx].fixed:
                        var[idx].fix()
                        fixed.append(var[idx])
            props_in = self.liquid_phase.properties_in[0]
            for nm in ("anions", "cations"):
                v = getattr(props_in, nm, None)
                if v is not None and not v.fixed:
                    v.fix()
                    fixed.append(v)
            yield
        finally:
            for v in fixed:
                v.unfix()

    def _warn_if_washed_out(self, init_log):
        props_out = self.liquid_phase.properties_out[0]
        xm = [
            value(props_out.conc_mass_comp[c])
            for c in ("X_ac", "X_h2")
            if c in props_out.conc_mass_comp
        ]
        if xm and max(xm) < 1e-6:
            init_log.warning(
                f"{self.name} initialized onto the methanogen washout root "
                f"(X_ac, X_h2 < 1e-6 kg/m3); expect no methane production."
            )

    def _initialize_healthy_root_adm1(
        self,
        outlvl,
        solver,
        optarg,
        liquid_state_args=None,
        vapor_state_args=None,
    ):
        """
        Healthy-root routine for the standard ADM1 package. Seeds the full
        liquid outlet, then solves in two stages: methanogen pH inhibition is
        relaxed (I fixed to 1) so the seeded biomass establishes, then the true
        inhibition is restored and the unit is re-solved.
        """
        init_log = idaeslog.getInitLogger(self.name, outlvl, tag="unit")
        solve_log = idaeslog.getSolveLogger(self.name, outlvl, tag="unit")

        options = {"max_iter": 3000, "bound_push": 1e-8}
        options.update(optarg or {})
        solverobj = get_solver(solver, options)

        rblk = self.liquid_phase.reactions[0]
        keys = _methanogen_reaction_keys(self.config.reaction_package)
        if not keys:
            init_log.warning(
                f"{self.name}: no methanogenesis reactions were detected in the "
                f"reaction package; pH inhibition will not be relaxed."
            )

        with self._fixed_inlet():
            if degrees_of_freedom(self) != 0:
                raise InitializationError(
                    f"{self.name} degrees of freedom were not 0 at the beginning "
                    f"of initialization. DoF = {degrees_of_freedom(self)}"
                )

            # Apply user-supplied state args as initial guesses (outlet liquid
            # and vapor only; the inlet is fixed). Applied before the healthy-root
            # seed so the seed wins for the components it covers.
            props_out = self.liquid_phase.properties_out[0]
            for sblk, state_args in (
                (props_out, liquid_state_args),
                (self.vapor_phase[0], vapor_state_args),
            ):
                if not state_args:
                    continue
                state_vars = sblk.define_state_vars()
                for name, val in state_args.items():
                    if name not in state_vars:
                        raise InitializationError(
                            f"{sblk.name}: '{name}' in state_args is not a state "
                            f"variable. Valid names: {list(state_vars)}"
                        )
                    var = state_vars[name]
                    if var.is_indexed():
                        for idx, v in val.items():
                            if not var[idx].fixed:
                                var[idx].set_value(v)
                    elif not var.fixed:
                        var.set_value(val)

            # Seed the healthy root (biomass + near-neutral pH)
            props_out = self.liquid_phase.properties_out[0]
            for c, val in self._HEALTHY_SEED_ADM1.items():
                if c in props_out.conc_mass_comp:
                    props_out.conc_mass_comp[c].set_value(val)
            rblk.S_H.set_value(6e-8)

            with idaeslog.solver_log(solve_log, idaeslog.DEBUG) as slc:
                # Relax methanogen pH inhibition
                for r in keys:
                    rblk.I_fun[r].deactivate()
                    rblk.I[r].fix(1.0)
                results = solverobj.solve(self, tee=slc.tee)
                init_log.info_high(
                    "Initialization Stage 1 {}.".format(idaeslog.condition(results))
                )

                # Restore true inhibition
                for r in keys:
                    rblk.I[r].unfix()
                    rblk.I_fun[r].activate()
                results = solverobj.solve(self, tee=slc.tee)

        if not check_optimal_termination(results):
            raise InitializationError(
                f"{self.name} failed to initialize successfully. Please check "
                f"the output logs for more information."
            )
        self._warn_if_washed_out(init_log)
        init_log.info("Initialization Complete: {}".format(idaeslog.condition(results)))

    def initialize_build(
        self,
        liquid_state_args=None,
        vapor_state_args=None,
        outlvl=idaeslog.NOTSET,
        solver=None,
        optarg=None,
    ):
        """
        Initialization routine for anaerobic digester unit model. The routine
        used is selected by the ``initialization_method`` config option (see
        ADInitializationMethod).

        Keyword Arguments:
            liquid_state_args : a dict of arguments to be passed to the
                liquid property packages to provide an initial state for
                initialization (see documentation of the specific property
                package) (default = none).
            vapor_state_args : a dict of arguments to be passed to the
                vapor property package to provide an initial state for
                initialization (see documentation of the specific property
                package) (default = none).
            outlvl : sets output level of initialization routine
            optarg : solver options dictionary object (default=None, use
                     default solver options)
            solver : str indicating which solver to use during
                     initialization (default = None, use default IDAES solver)

        Returns:
            None
        """
        if self.config.initialization_method is ADInitializationMethod.standard:
            self._initialize_standard(
                liquid_state_args=liquid_state_args,
                vapor_state_args=vapor_state_args,
                outlvl=outlvl,
                solver=solver,
                optarg=optarg,
            )
        elif "S_IP" not in self.config.liquid_property_package.component_list:
            # healthy_root_auto, standard ADM1 package (e.g. BSM2)
            self._initialize_healthy_root_adm1(outlvl, solver, optarg)
        else:
            # healthy_root_auto, modified ADM1 package (e.g. BSM2-P)
            with self._fixed_inlet():
                self._initialize_standard(
                    liquid_state_args=liquid_state_args,
                    vapor_state_args=vapor_state_args,
                    outlvl=outlvl,
                    solver=solver,
                    optarg=optarg,
                    healthy_seed=self._HEALTHY_SEED_MODIFIED_ADM1,
                )
            self._warn_if_washed_out(
                idaeslog.getInitLogger(self.name, outlvl, tag="unit")
            )

    @property
    def default_costing_method(self):
        return cost_anaerobic_digester
