.. _ASMN:

ASMN Property Package
=====================

This package implements the Activated Sludge Model for Nitrogen (ASMN) of Hiatt and Grady (2008) [1], which extends :ref:`ASM1 <ASM1>` with two-step nitrification and four-step denitrification so that nitrite, nitric oxide, and nitrous oxide are tracked.

This ASMN property/reaction package:
   * supports 'H2O', 'S_I', 'S_S', 'S_O', 'S_NO3', 'S_NO2', 'S_NO', 'S_N2O', 'S_N2', 'S_NH', 'S_NS', 'X_I', 'X_S', 'X_BH', 'X_BA1', 'X_BA2', 'X_D', 'X_NS', 'S_Z', 'S_J', 'S_W', and 'S_ALK' as components
   * adds S_N2 to the components of [1], following [2], so that the nitrogen and COD balances close (see `Deviations from Hiatt and Grady (2008)`_)
   * supports only liquid phase


Sets
----
.. csv-table::
  :header: "Description", "Symbol", "Indices"

  "Components", ":math:`j`", "['H2O', 'S_I', 'S_S', 'S_O', 'S_NO3', 'S_NO2', 'S_NO', 'S_N2O', 'S_N2', 'S_NH', 'S_NS', 'X_I', 'X_S', 'X_BH', 'X_BA1', 'X_BA2', 'X_D', 'X_NS', 'S_Z', 'S_J', 'S_W', 'S_ALK']"
  "Phases", ":math:`p`", "['Liq']"

Components
----------
.. csv-table::
  :header: "Description", "Symbol", "Variable"

  "Soluble inert organic matter", ":math:`S_I`", "S_I"
  "Readily biodegradable substrate", ":math:`S_S`", "S_S"
  "Dissolved oxygen", ":math:`S_O`", "S_O"
  "Nitrate nitrogen", ":math:`S_{NO3}`", "S_NO3"
  "Nitrite nitrogen", ":math:`S_{NO2}`", "S_NO2"
  "Nitric oxide nitrogen", ":math:`S_{NO}`", "S_NO"
  "Nitrous oxide nitrogen", ":math:`S_{N2O}`", "S_N2O"
  "Dinitrogen", ":math:`S_{N2}`", "S_N2"
  "Ammonia nitrogen (NH4 :math:`^{+}` + NH :math:`_{3}`)", ":math:`S_{NH}`", "S_NH"
  "Soluble biodegradable organic nitrogen", ":math:`S_{NS}`", "S_NS"
  "Particulate inert organic matter", ":math:`X_I`", "X_I"
  "Slowly biodegradable substrate", ":math:`X_S`", "X_S"
  "Active heterotrophic biomass", ":math:`X_{B,H}`", "X_BH"
  "Active ammonia-oxidizing biomass (AOB)", ":math:`X_{B,A1}`", "X_BA1"
  "Active nitrite-oxidizing biomass (NOB)", ":math:`X_{B,A2}`", "X_BA2"
  "Debris from biomass death and lysis", ":math:`X_D`", "X_D"
  "Particulate biodegradable organic nitrogen", ":math:`X_{NS}`", "X_NS"
  "Salt", ":math:`S_Z`", "S_Z"
  "Biodegradable AOB inhibitor", ":math:`S_J`", "S_J"
  "Priority pollutant", ":math:`S_W`", "S_W"
  "Alkalinity", ":math:`S_{ALK}`", "S_ALK"

State variables
---------------
.. csv-table::
   :header: "Description", "Symbol", "Variable", "Index", "Units"

   "Total volumetric flowrate", ":math:`Q`", "flow_vol", "None", ":math:`\text{m}^3\text{/s}`"
   "Temperature", ":math:`T`", "temperature", "None", ":math:`\text{K}`"
   "Pressure", ":math:`P`", "pressure", "None", ":math:`\text{Pa}`"
   "Component mass concentrations", ":math:`C_j`", "conc_mass_comp", "[j]", ":math:`\text{kg/}\text{m}^3`"
   "Alkalinity in molar concentration", ":math:`A`", "alkalinity", "None", ":math:`\text{kmol HCO}_{3}^{-}\text{/m}^{3}`"
   "pH", ":math:`pH`", "pH", "None", ":math:`\text{dimensionless}`"

:Note: pH sets the free ammonia and free nitrous acid concentrations, but no balance determines it. Fix it at the outlet of each reactor, for example ``m.fs.R1.outlet.pH.fix(7)``.

Stoichiometric Parameters
-------------------------
Parameter values are at 20 °C. The temperature corrections of [1] are not implemented; temperature enters the model only through free ammonia and free nitrous acid.

.. csv-table::
   :header: "Description", "Symbol", "Parameter", "Value at 20 C", "Units"

   "Heterotrophic yield", ":math:`Y_H`", "Y_H", 0.6, ":math:`\text{dimensionless}`"
   "Autotrophic yield, AOB", ":math:`Y_{A1}`", "Y_A1", 0.18, ":math:`\text{dimensionless}`"
   "Autotrophic yield, NOB", ":math:`Y_{A2}`", "Y_A2", 0.06, ":math:`\text{dimensionless}`"
   "Anoxic yield factor", ":math:`η_Y`", "eta_Y", 0.9, ":math:`\text{dimensionless}`"
   "Fraction of biomass yielding biomass debris", ":math:`f'_D`", "f_D", 0.08, ":math:`\text{dimensionless}`"
   "Mass fraction of N per COD in active biomass", ":math:`i_{N/XB}`", "i_NXB", 0.086, ":math:`\text{dimensionless}`"
   "Mass fraction of N per COD in biomass debris", ":math:`i_{N/XD}`", "i_NXD", 0.06, ":math:`\text{dimensionless}`"
   "Conversion factor applied for TSS calculation", ":math:`CODtoSS`", "COD_to_SS", 0.75, ":math:`\text{dimensionless}`"
   "Conversion factor for BOD5 for raw wastewater", ":math:`BOD5_{factor, raw}`", "BOD5_factor[raw]", 0.65, ":math:`\text{dimensionless}`"
   "Conversion factor for BOD5 for effluent", ":math:`BOD5_{factor, effluent}`", "BOD5_factor[effluent]", 0.25, ":math:`\text{dimensionless}`"

Kinetic Parameters
------------------
.. csv-table::
   :header: "Description", "Symbol", "Parameter", "Value at 20 C", "Units"

   "Maximum specific growth rate for heterotrophic biomass", ":math:`µ_H`", "mu_H", 6.25, ":math:`\text{d}^{-1}`"
   "Decay coefficient for heterotrophic biomass", ":math:`b_{L,H}`", "b_LH", 0.408, ":math:`\text{d}^{-1}`"
   "Anoxic growth factor, R17, R18", ":math:`η_g`", "eta_g", 0.8, ":math:`\text{dimensionless}`"
   "Anoxic growth factor, R2", ":math:`η_{g2}`", "eta_g2", 0.28, ":math:`\text{dimensionless}`"
   "Anoxic growth factor, R3", ":math:`η_{g3}`", "eta_g3", 0.16, ":math:`\text{dimensionless}`"
   "Anoxic growth factor, R4", ":math:`η_{g4}`", "eta_g4", 0.35, ":math:`\text{dimensionless}`"
   "Anoxic growth factor, R5", ":math:`η_{g5}`", "eta_g5", 0.35, ":math:`\text{dimensionless}`"
   "Anoxic hydrolysis factor", ":math:`η_h`", "eta_h", 0.4, ":math:`\text{dimensionless}`"
   "Half-saturation coefficient for substrate, R1", ":math:`K_{S1}`", "K_S1", 0.02, ":math:`\text{kg COD/m}^3`"
   "Half-saturation coefficient for substrate, R2", ":math:`K_{S2}`", "K_S2", 0.02, ":math:`\text{kg COD/m}^3`"
   "Half-saturation coefficient for substrate, R3", ":math:`K_{S3}`", "K_S3", 0.02, ":math:`\text{kg COD/m}^3`"
   "Half-saturation coefficient for substrate, R4", ":math:`K_{S4}`", "K_S4", 0.02, ":math:`\text{kg COD/m}^3`"
   "Half-saturation coefficient for substrate, R5", ":math:`K_{S5}`", "K_S5", 0.04, ":math:`\text{kg COD/m}^3`"
   "Half-saturation coefficient for O2, heterotrophs, R1", ":math:`K_{OH1}`", "K_OH1", 0.0001, ":math:`\text{kg O}_2\text{/m}^3`"
   "Half-saturation coefficient for O2, heterotrophs, R2", ":math:`K_{OH2}`", "K_OH2", 0.0001, ":math:`\text{kg O}_2\text{/m}^3`"
   "Half-saturation coefficient for O2, heterotrophs, R3", ":math:`K_{OH3}`", "K_OH3", 0.0001, ":math:`\text{kg O}_2\text{/m}^3`"
   "Half-saturation coefficient for O2, heterotrophs, R4", ":math:`K_{OH4}`", "K_OH4", 0.0001, ":math:`\text{kg O}_2\text{/m}^3`"
   "Half-saturation coefficient for O2, heterotrophs, R5", ":math:`K_{OH5}`", "K_OH5", 0.0001, ":math:`\text{kg O}_2\text{/m}^3`"
   "Half-saturation coefficient for nitrate-nitrogen, heterotrophs", ":math:`K_{NO3}`", "K_NO3", 0.0002, ":math:`\text{kg N/m}^3`"
   "Half-saturation coefficient for nitrite-nitrogen, heterotrophs", ":math:`K_{NO2}`", "K_NO2", 0.0002, ":math:`\text{kg N/m}^3`"
   "Half-saturation coefficient for nitric oxide-nitrogen, heterotrophs", ":math:`K_{NO}`", "K_NO", 0.00005, ":math:`\text{kg N/m}^3`"
   "Half-saturation coefficient for nitrous oxide-nitrogen, heterotrophs", ":math:`K_{N2O}`", "K_N2O", 0.00005, ":math:`\text{kg N/m}^3`"
   "Nitric oxide inhibition coefficient, R3", ":math:`K_{I3NO}`", "K_I3NO", 0.0005, ":math:`\text{kg N/m}^3`"
   "Nitric oxide inhibition coefficient, R4", ":math:`K_{I4NO}`", "K_I4NO", 0.0003, ":math:`\text{kg N/m}^3`"
   "Nitric oxide inhibition coefficient, R5", ":math:`K_{I5NO}`", "K_I5NO", 0.000075, ":math:`\text{kg N/m}^3`"
   "Half-saturation coefficient for nitrate-nitrogen, ANRA R6", ":math:`K_{6NO3}`", "K_6NO3", 0.0001, ":math:`\text{kg N/m}^3`"
   "Nitrite inhibition coefficient, ANRA R6", ":math:`K_{I6NO2}`", "K_I6NO2", 0.00005, ":math:`\text{kg N/m}^3`"
   "Ammonia inhibition coefficient, ANRA R6", ":math:`K_{I6NH}`", "K_I6NH", 0.00005, ":math:`\text{kg N/m}^3`"
   "Half-saturation coefficient for nitrite-nitrogen, ANRA R7", ":math:`K_{7NO2}`", "K_7NO2", 0.0001, ":math:`\text{kg N/m}^3`"
   "Ammonia inhibition coefficient, ANRA R7", ":math:`K_{I7NH}`", "K_I7NH", 0.00005, ":math:`\text{kg N/m}^3`"
   "Half-saturation coefficient for NH3, heterotrophs", ":math:`K_{N1}`", "K_N1", 0.0001, ":math:`\text{kg N/m}^3`"
   "Hydrolysis coefficient", ":math:`k_h`", "k_h", 2.208, ":math:`\text{d}^{-1}`"
   "Half-saturation coefficient for hydrolysis of slowly biodegradable substrate", ":math:`K_X`", "K_X", 0.15, ":math:`\text{dimensionless}`"
   "Ammonification rate coefficient", ":math:`k_a`", "k_a", 0.1608, ":math:`\text{L/mg biomass COD/h}`"
   "Maximum specific growth rate for AOB", ":math:`µ_{A1}`", "mu_A1", 0.78, ":math:`\text{d}^{-1}`"
   "Maximum specific growth rate for NOB (autotrophic)", ":math:`µ_{A2}`", "mu_A2", 0.78, ":math:`\text{d}^{-1}`"
   "Decay coefficient, AOB", ":math:`b_{L,A1}`", "b_LA1", 0.096, ":math:`\text{d}^{-1}`"
   "Decay coefficient, NOB", ":math:`b_{L,A2}`", "b_LA2", 0.096, ":math:`\text{d}^{-1}`"
   "NOB mixotrophic growth factor", ":math:`β_g`", "beta_g", 6, ":math:`\text{dimensionless}`"
   "Half-saturation coefficient for free ammonia", ":math:`K_{FA}`", "K_FA", 0.0000075, ":math:`\text{kg N/m}^3`"
   "Half-saturation coefficient for free nitrous acid", ":math:`K_{FNA}`", "K_FNA", 0.0000001, ":math:`\text{kg N/m}^3`"
   "Half-saturation coefficient for substrate, S_S, R11", ":math:`K_{S11}`", "K_S11", 0.02, ":math:`\text{kg COD/m}^3`"
   "Half-saturation coefficient for O2, AOB", ":math:`K_{OA1}`", "K_OA1", 0.0006, ":math:`\text{kg O}_2\text{/m}^3`"
   "Half-saturation coefficient for O2, NOB", ":math:`K_{OA2}`", "K_OA2", 0.0012, ":math:`\text{kg O}_2\text{/m}^3`"
   "Free ammonia inhibition coefficient, R9", ":math:`K_{I9FA}`", "K_I9FA", 0.001, ":math:`\text{kg N/m}^3`"
   "Free nitrous acid inhibition coefficient, R9", ":math:`K_{I9FNA}`", "K_I9FNA", 0.0001, ":math:`\text{kg N/m}^3`"
   "Free ammonia inhibition coefficient, R10", ":math:`K_{I10FA}`", "K_I10FA", 0.0002, ":math:`\text{kg N/m}^3`"
   "Free nitrous acid inhibition coefficient, R10", ":math:`K_{I10FNA}`", "K_I10FNA", 0.00004, ":math:`\text{kg N/m}^3`"
   "Half-saturation coefficient for AOB inhibitor, S_J (10% of :math:`K_{S1}`, [1] p. 2152)", ":math:`K_{SJ}`", "K_SJ", 0.002, ":math:`\text{kg COD/m}^3`"
   "Half-saturation coefficient for priority pollutant, S_W (10% of :math:`K_{S1}`, [1] p. 2152)", ":math:`K_{SW}`", "K_SW", 0.002, ":math:`\text{kg COD/m}^3`"
   "Heterotrophic salt inhibition coefficient", ":math:`K_{IH,Z}`", "K_IHZ", "user input", ":math:`\text{kg salt/m}^3`"
   "AOB salt inhibition coefficient", ":math:`K_{IA1,Z}`", "K_IA1Z", "user input", ":math:`\text{kg salt/m}^3`"
   "NOB salt inhibition coefficient", ":math:`K_{IA2,Z}`", "K_IA2Z", "user input", ":math:`\text{kg salt/m}^3`"
   "AOB inhibitor inhibition coefficient", ":math:`K_{I,SJ}`", "K_ISJ", "user input", ":math:`\text{kg COD/m}^3`"

The salt inhibition coefficients exist only with ``include_salt_inhibition=True``, and K_ISJ only with ``include_aob_inhibitor=True``. They have no default values and must be provided by the user.

:Note: The default K_FNA of [1] was developed for wastewater with elevated nitrogen. For municipal wastewater, [2] (p. 47) and [4] lower it to 1e-9 kg N/m\ :sup:`3` so that nitrite oxidizers can grow.

Properties
----------
.. csv-table::
  :header: "Description", "Symbol", "Variable", "Index", "Units"

  "Fluid specific heat capacity", ":math:`c_p`", "cp_mass", "None", ":math:`\text{J/kg/K}`"
  "Mass density", ":math:`\rho`", "dens_mass", "None", ":math:`\text{kg/}\text{m}^3`"

Process Rate Equations
----------------------
.. csv-table::
   :header: "Description", "Expression"

   "Free ammonia [3], nitrogen basis, :math:`T` in K", ":math:`S_{FA} = \frac{S_{NH}10^{pH}}{e^{6344/T}+10^{pH}}`"
   "Free nitrous acid [3], nitrogen basis, :math:`T` in K", ":math:`S_{FNA} = \frac{S_{NO2}}{e^{-2300/T}10^{pH}}`"
   "Total nitrogen oxides", ":math:`S_{NOx} = S_{NO3}+S_{NO2}+S_{NO}+S_{N2O}`"
   "Heterotrophic growth rate with ammonia limitation", ":math:`µ_{H,eff} = µ_H\frac{S_{NH}}{K_{N1}+S_{NH}}`"
   "Heterotrophic growth rate with optional salt inhibition", ":math:`µ_{H,eff} = µ_H\frac{S_{NH}}{K_{N1}+S_{NH}}\frac{K_{IH,Z}}{K_{IH,Z}+S_Z}`"
   "AOB growth rate with optional inhibitor and salt terms", ":math:`µ_{A1,eff} = µ_{A1}\frac{K_{I,SJ}}{K_{I,SJ}+S_J}\frac{K_{IA1,Z}}{K_{IA1,Z}+S_Z}`"
   "NOB growth rate with optional salt inhibition", ":math:`µ_{A2,eff} = µ_{A2}\frac{K_{IA2,Z}}{K_{IA2,Z}+S_Z}`"
   "Total growth rate", ":math:`ρ_{growth} = ρ_1+ρ_2+ρ_3+ρ_4+ρ_5+ρ_9+ρ_{10}+ρ_{11}+ρ_{17}+ρ_{18}`"

.. csv-table::
   :header: "Description", "Equation"

   "R1: Aerobic growth of heterotrophs", ":math:`ρ_{1} = µ_{H,eff}\frac{S_S}{K_{S1}+S_S}\frac{S_O}{K_{OH1}+S_O}X_{B,H}`"
   "R2: Anoxic growth of heterotrophs, NO3 to NO2", ":math:`ρ_{2} = µ_{H,eff}η_{g2}\frac{S_S}{K_{S2}+S_S}\frac{S_{NO3}}{K_{NO3}+S_{NO3}}\frac{K_{OH2}}{K_{OH2}+S_O}X_{B,H}`"
   "R3: Anoxic growth of heterotrophs, NO2 to NO", ":math:`ρ_{3} = µ_{H,eff}η_{g3}\frac{S_S}{K_{S3}+S_S}\frac{S_{NO2}}{K_{NO2}+S_{NO2}}\frac{K_{OH3}}{K_{OH3}+S_O}\frac{K_{I3NO}}{K_{I3NO}+S_{NO}}X_{B,H}`"
   "R4: Anoxic growth of heterotrophs, NO to N2O", ":math:`ρ_{4} = µ_{H,eff}η_{g4}\frac{S_S}{K_{S4}+S_S}\frac{S_{NO}}{K_{NO}+S_{NO}+S_{NO}^2/K_{I4NO}}\frac{K_{OH4}}{K_{OH4}+S_O}X_{B,H}`"
   "R5: Anoxic growth of heterotrophs, N2O to N2", ":math:`ρ_{5} = µ_{H,eff}η_{g5}\frac{S_S}{K_{S5}+S_S}\frac{S_{N2O}}{K_{N2O}+S_{N2O}}\frac{K_{OH5}}{K_{OH5}+S_O}\frac{K_{I5NO}}{K_{I5NO}+S_{NO}}X_{B,H}`"
   "R6: Assimilative reduction of NO3 to NO2 (ANRA)", ":math:`ρ_{6} = 1.2i_{N/XB}\frac{S_{NO3}}{K_{6NO3}+S_{NO3}}\frac{K_{I6NH}}{K_{I6NH}+S_{NH}}\frac{K_{I6NO2}}{K_{I6NO2}+S_{NO2}}(ρ_{growth}-ρ_{14})`"
   "R7: Assimilative reduction of NO2 to NH4 (ANRA)", ":math:`ρ_{7} = 1.2i_{N/XB}\frac{S_{NO2}}{K_{7NO2}+S_{NO2}}\frac{K_{I7NH}}{K_{I7NH}+S_{NH}}(ρ_{growth}-ρ_{14})`"
   "R8: Death and lysis of heterotrophs", ":math:`ρ_{8} = b_{L,H}X_{B,H}`"
   "R9: Growth of AOB", ":math:`ρ_{9} = µ_{A1,eff}\frac{S_{FA}}{K_{FA}+S_{FA}+S_{FA}^2/K_{I9FA}}\frac{S_O}{K_{OA1}+S_O}\frac{K_{I9FNA}}{K_{I9FNA}+S_{FNA}}X_{B,A1}`"
   "R10: Growth of NOB", ":math:`ρ_{10} = µ_{A2,eff}\frac{S_{FNA}}{K_{FNA}+S_{FNA}+S_{FNA}^2/K_{I10FNA}}\frac{S_O}{K_{OA2}+S_O}\frac{K_{I10FA}}{K_{I10FA}+S_{FA}}X_{B,A2}`"
   "R11: Mixotrophic growth of NOB", ":math:`ρ_{11} = β_g\frac{S_S}{K_{S11}+S_S}ρ_{10}`"
   "R12: Death and lysis of AOB", ":math:`ρ_{12} = b_{L,A1}X_{B,A1}`"
   "R13: Death and lysis of NOB", ":math:`ρ_{13} = b_{L,A2}X_{B,A2}`"
   "R14: Ammonification of soluble organic nitrogen", ":math:`ρ_{14} = k_aS_{NS}X_{B,H}`"
   "R15: Hydrolysis of particulate organics", ":math:`ρ_{15} = k_h\frac{X_S}{K_XX_{B,H}+X_S}[\frac{S_O}{K_{OH1}+S_O}+η_h\frac{K_{OH1}}{K_{OH1}+S_O}\frac{S_{NOx}}{K_{NO3}+S_{NOx}}]X_{B,H}`"
   "R16: Hydrolysis of particulate organic nitrogen", ":math:`ρ_{16} = ρ_{15}(X_{NS}/X_S)`"
   "R17: Biodegradation of an inhibitory compound", ":math:`ρ_{17} = µ_{H,eff}\frac{S_J}{S_S}\frac{S_J}{K_{SJ}+S_J}[\frac{S_O}{K_{OH1}+S_O}+η_g\frac{K_{OH1}}{K_{OH1}+S_O}\frac{S_{NOx}}{K_{NO3}+S_{NOx}}]X_{B,H}`"
   "R18: Biodegradation of a special interest compound", ":math:`ρ_{18} = µ_{H,eff}\frac{S_W}{S_S}\frac{S_W}{K_{SW}+S_W}[\frac{S_O}{K_{OH1}+S_O}+η_g\frac{K_{OH1}}{K_{OH1}+S_O}\frac{S_{NOx}}{K_{NO3}+S_{NOx}}]X_{B,H}`"

:Note: Free ammonia and free nitrous acid are on a nitrogen basis: the 17/14 and 46/14 factors of [3] are omitted, as in [1], so :math:`K_{FA}`, :math:`K_{FNA}` and the related inhibition coefficients are also in kg N/m\ :sup:`3`.

:Note: As published in [1], R6 and R7 subtract ammonification (nitrogen basis) from growth (COD basis) before applying :math:`i_{N/XB}`. This matters mainly when ammonia is nearly depleted.

:Note: As published in [1], R17 and R18 have an anoxic term in their rates but consume only oxygen in their stoichiometry, so they can drive S_O to zero in anoxic reactors. Keep S_J and S_W near zero in the feed of anoxic reactors.

:Note: To help an aerated reactor converge, initialize it with ample oxygen in the feed, then unfix the inlet S_O and fix the outlet S_O instead.

Deviations from Hiatt and Grady (2008)
--------------------------------------
* **Dinitrogen.** S_N2 is added as the product of R5 (N2O to N2), following [2]. [1] does not track N2, so nitrogen and COD are otherwise not conserved under anoxic conditions. The kinetics are unchanged.
* **Oxygen coefficients.** S_O is consumed in R1, R9, R10, R11, R17 and R18 (negative coefficients). Table 4 of [1] prints these coefficients as positive, which would make aerobic growth produce oxygen.
* **Electron equivalents.** The exact values 8/7, 4/7 and 24/7 g COD/g N replace the rounded 1.143 and 1.14, 0.571, and 3.43 of Table 4 of [1], so that COD closes in every process. The coefficients change by less than 0.1%.
* **Free nitrous acid.** The form of [3] is used. Eqs. 4 and 5 of [1] as printed give a free nitrous acid concentration far below :math:`K_{FNA}`, so nitrite oxidizers could not grow.
* **R3 oxygen inhibition.** :math:`K_{OH3}` is used in both the numerator and the denominator. Table 3 of [1] prints :math:`K_{OH}` in the numerator.

Effluent Metrics
----------------
.. csv-table::
  :header: "Description", "Variable", "Equation"

  "Total suspended solids", ":math:`TSS`", ":math:`TSS = CODtoSS(X_{S} + X_{I} + X_{BH} + X_{BA1} + X_{BA2} + X_{D})`"
  "Five-day biological oxygen demand (raw wastewater)", ":math:`BOD5_{raw}`", ":math:`BOD5_{raw} = BOD5_{factor, raw}(S_{S} + X_{S} + (1 - f'_{D})(X_{BH} + X_{BA1} + X_{BA2}))`"
  "Five-day biological oxygen demand (effluent)", ":math:`BOD5_{effluent}`", ":math:`BOD5_{effluent} = BOD5_{factor, effluent}(S_{S} + X_{S} + (1 - f'_{D})(X_{BH} + X_{BA1} + X_{BA2}))`"
  "Chemical oxygen demand", ":math:`COD`", ":math:`COD = S_{S} + S_{I} + X_{S} + X_{I} + X_{BH} + X_{BA1} + X_{BA2} + X_{D} + S_{J} + S_{W}`"
  "Total Kjeldahl nitrogen", ":math:`TKN`", ":math:`TKN = S_{NH} + S_{NS} + X_{NS} + i_{N/XB}(X_{BH} + X_{BA1} + X_{BA2}) + i_{N/XD}(X_{D} + X_{I})`"
  "Total nitrogen (excludes dissolved N2)", ":math:`N_{total}`", ":math:`N_{total} = TKN + S_{NO3} + S_{NO2} + S_{NO} + S_{N2O}`"
  "Total nitrogen mass flowrate, for conservation checks", ":math:`F_{N}`", ":math:`F_{N} = Q(N_{total} + S_{N2})`"
  "Total COD-equivalent mass flowrate, for conservation checks", ":math:`F_{COD}`", ":math:`F_{COD} = Q(COD - S_{O} - \frac{32}{7}S_{NO3} - \frac{24}{7}S_{NO2} - \frac{20}{7}S_{NO} - \frac{16}{7}S_{N2O} - \frac{12}{7}S_{N2})`"

TSS, BOD5, COD, TKN and total nitrogen follow the Benchmark Simulation Model definitions [5], with the ASM1 components mapped to their ASMN counterparts. The flowrates :math:`F_{N}` and :math:`F_{COD}` include dissolved N2 and count nitrogen oxides at their COD equivalent relative to ammonium, so that they are conserved across a reactor.

Class Documentation
-------------------
.. currentmodule:: watertap.property_models.unit_specific.activated_sludge.asmn_properties

.. autoclass:: ASMNParameterBlock
    :members:
    :noindex:

.. autoclass:: ASMNParameterData
    :members:
    :noindex:

.. autoclass:: _ASMNStateBlock
    :members:
    :noindex:

.. autoclass:: ASMNStateBlockData
    :members:
    :noindex:

.. currentmodule:: watertap.property_models.unit_specific.activated_sludge.asmn_reactions

.. autoclass:: ASMNReactionParameterBlock
    :members:
    :noindex:

.. autoclass:: ASMNReactionParameterData
    :members:
    :noindex:

.. autoclass:: _ASMNReactionBlock
    :members:
    :noindex:

.. autoclass:: ASMNReactionBlockData
    :members:
    :noindex:


References
----------
[1] Hiatt, W.C., Grady, C.P.L. Jr., "An Updated Process Model for Carbon
Oxidation, Nitrification, and Denitrification", Water Environ. Res., 80, 2145 (2008).

[2] Snip, L.J.P., "Quantifying the greenhouse gas emissions of waste water
treatment plants", MSc thesis, Wageningen University (2010).

[3] Anthonisen, A.C., Loehr, R.C., Prakasam, T.B.S., Srinath, E.G., "Inhibition of
nitrification by ammonia and nitrous acid", J. Water Pollut. Control Fed., 48, 835 (1976).

[4] Guo, L., Vanrolleghem, P.A., "Calibration and validation of an activated sludge model
for greenhouse gases no. 1 (ASMG1): prediction of temperature-dependent N2O emission
dynamics", Bioprocess Biosyst. Eng., 37, 151 (2014).

[5] Alex, J. et al. Benchmark Simulation Model no.1 (BSM1). Lund University, 2008, 5-6.
