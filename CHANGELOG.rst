Changelog
=========

v2.4.1
------
(`#217 <https://github.com/OMS-NetZero/FAIR/pull/217>`_) The monthly CMIP6 SSP example no longer divides ``sigma_eta`` and ``sigma_xi`` by the square root of the timestep. Since v2.3.0 (`#200 <https://github.com/OMS-NetZero/FAIR/pull/200>`_) the energy balance model does this scaling itself, so from that version the example's internal variability was 3.5 times too large. If you copied this scaling into your own runs, remove it when using v2.3.0 or later

(`#218 <https://github.com/OMS-NetZero/FAIR/pull/218>`_) Fixed ``run`` keeping the ``ghg_forcing_offset`` calculated by an earlier run of the same object, which gave wrong greenhouse gas forcing if the configs had changed in between. An offset that you provide is still kept

v2.4.0
------
(`#215 <https://github.com/OMS-NetZero/FAIR/pull/215>`_) A run can be restarted with its stochastic forcing state, by initialising ``FAIR.stochastic_forcing`` along with ``temperature``. Before, it was overwritten with the total forcing at the first timestep. If it is not initialised, results are unchanged

(`#215 <https://github.com/OMS-NetZero/FAIR/pull/215>`_) New species config ``emissions_scaling`` (default 1), which multiplies the prescribed emissions and ``baseline_emissions`` of a species, for each ensemble member, without changing the emissions you provide. Use it where a calibration was made against a scaled inventory. Natural emissions are not scaled. ``FAIR.emissions`` keeps the values as provided, emissions diagnosed from concentrations are returned in the same units, and ``cumulative_emissions`` and ``airborne_emissions`` are of the scaled emissions

(`#215 <https://github.com/OMS-NetZero/FAIR/pull/215>`_) Greenhouse gases can be budgeted from zero concentration with explicit natural emissions (``concentration_offset``, ``natural_emissions``), which can depend on temperature and on greenhouse gas concentrations. Methane can have soil, stratospheric and tropospheric chlorine sinks alongside OH (``ch4_soil_lifetime``, ``ch4_stratosphere_lifetime``, ``ch4_chlorine_lifetime``). All are off by default, with no change to results

(`#215 <https://github.com/OMS-NetZero/FAIR/pull/215>`_) Greenhouse gases that only use the first gas box now skip the others in the gas cycle, which makes large ensembles faster, with no change to results

(`#215 <https://github.com/OMS-NetZero/FAIR/pull/215>`_) New methane lifetime method ``thornhill2021-exp``, which is ``thornhill2021`` with an exponential temperature dependence, ``exp(sensitivity * temperature)``, rather than ``1 + sensitivity * temperature``, which reaches zero at high warming. Both have the same slope at zero warming. Results with ``thornhill2021`` are unchanged

``FAIR.airborne_fraction`` is now calculated when requested instead of being stored, which saves memory. Its values are unchanged, but it can no longer be assigned to

(`#209 <https://github.com/OMS-NetZero/FAIR/pull/209>`_) Added irrigation as a forcing category. More than one specie of type ``land use`` is now allowed, although only one can be in calculated mode. The default species now include ``Irrigation``, which is forcing-driven: provide its forcing before running (``fill_from_rcmip`` sets it to zero, as RCMIP has no irrigation forcing). The default ``Land use`` specie is renamed ``Land use albedo``; code that refers to it by name needs updating (`#179 <https://github.com/OMS-NetZero/FAIR/issues/179>`_)

(`#210 <https://github.com/OMS-NetZero/FAIR/pull/210>`_) ``run`` now warns if emissions have been set for a calculated CO2 specie, as they are overwritten by the sum of the fossil and land use emissions

(`#211 <https://github.com/OMS-NetZero/FAIR/pull/211>`_) Added a contributing guide (`#7 <https://github.com/OMS-NetZero/FAIR/issues/7>`_)

v2.3.0
------
(`#207 <https://github.com/OMS-NetZero/FAIR/pull/207>`_) Made ``override_defaults`` much faster for large ensembles, with no change to the values it fills

(`#198 <https://github.com/OMS-NetZero/FAIR/issues/198>`_) ``ocean_heat_content_change`` and ``toa_imbalance`` are now calculated from the heat stored in the energy balance model layers, so that energy is conserved. Previously they omitted forcing efficacy, the lag in the forcing and the stochastic terms. ``toa_imbalance`` is now the mean over the preceding timestep. Temperatures are unchanged. ``calculate_toa_imbalance_postrun`` is replaced by ``calculate_heat_uptake_postrun``

(`#204 <https://github.com/OMS-NetZero/FAIR/pull/204>`_) Fixed ``EnergyBalanceModel.add_forcing`` giving wrong temperatures if its timestep is different from the one the model was created with

(`#181 <https://github.com/OMS-NetZero/FAIR/issues/181>`_) `read_properties` now raises a `DuplicateSpecieError` naming the species when a properties file has more than one row for it

(`#180 <https://github.com/OMS-NetZero/FAIR/pull/180>`_) `fill_from_pandas` and `fill_from_csv` now interpolate over missing values within the input data, and raise a `MissingDataError` if a required variable is absent or has only one value

(`#203 <https://github.com/OMS-NetZero/FAIR/pull/203>`_) Fixed the names of the aerosol-radiation and aerosol-cloud interactions in ``fill_from_rcmip``, so that their forcing can be filled in from RCMIP

(`#196 <https://github.com/OMS-NetZero/FAIR/pull/196>`_) Warn when `forcing_scale` is set for a forcing-driven species, where it has no effect. Solar and volcanic forcing are exempt, as these are routinely scaled before running (`#126 <https://github.com/OMS-NetZero/FAIR/issues/126>`_)

(`#201 <https://github.com/OMS-NetZero/FAIR/pull/201>`_) Correct the molecular weight of HFC-23 from 78.014 to 70.014

(`#197 <https://github.com/OMS-NetZero/FAIR/pull/197>`_) Added an option to `fill_from_rcmip` to correct the units of biomass burning NOx emissions in the historical and CMIP6 SSP scenarios (`#122 <https://github.com/OMS-NetZero/FAIR/issues/122>`_)

(`#195 <https://github.com/OMS-NetZero/FAIR/pull/195>`_) Fixed a loss of precision in the gas cycle for very long-lived gas boxes, which affected differences between scenarios such as small pulse experiments (`#193 <https://github.com/OMS-NetZero/FAIR/issues/193>`_)

(`#202 <https://github.com/OMS-NetZero/FAIR/pull/202>`_) Update python versioning and licence

(`#200 <https://github.com/OMS-NetZero/FAIR/pull/200>`_) Fixed the energy balance model so that results no longer depend on the timestep (`#199 <https://github.com/OMS-NetZero/FAIR/issues/199>`_)

v2.2.5
------
(`#190 <https://github.com/OMS-NetZero/FAIR/pull/190>`_) Add a lower bound to the logarthmic factor for partial methane lifetime adjustment to prevent crashes

v2.2.4
------
(`#178 <https://github.com/OMS-NetZero/FAIR/pull/178>`_) Patch to ensure that only halogenated species affect ozone.

(`#176 <https://github.com/OMS-NetZero/FAIR/pull/176>`_) Change source of external RCMIP datasets from Zenodo to Amazon AWS.

v2.2.3
------
(`#173 <https://github.com/OMS-NetZero/FAIR/pull/173>`_) Enable users to fill values (e.g. for solar and volcanic forcing) directly from a pandas.DataFrame.

v2.2.2
------

(`#170 <https://github.com/OMS-NetZero/FAIR/pull/170>`_) Fix to the radiative forcing scale factor in aerosol-radiation interactions (`#168 <https://github.com/OMS-NetZero/FAIR/issues/168>`_)

(`#169 <https://github.com/OMS-NetZero/FAIR/pull/169>`_) Removed logging messages which were too annoying and slowed down overrides in all but default cases (`#162 <https://github.com/OMS-NetZero/FAIR/issues/162>`_)

v2.2.1
------

(`#167 <https://github.com/OMS-NetZero/FAIR/pull/167>`_) Add support for python 3.13

(`#163 <https://github.com/OMS-NetZero/FAIR/pull/163>`_) Fixed bug with calibrated constained example (`#161 <https://github.com/OMS-NetZero/FAIR/issues/161>`_)

v2.2.0
------

(`#125 <https://github.com/OMS-NetZero/FAIR/pull/125>`_) Stratospheric water vapour forcing is now a function of concentration or emissions, rather than forcing

(`#158 <https://github.com/OMS-NetZero/FAIR/pull/158>`_) Add `fair` to `conda-forge`

(`#155 <https://github.com/OMS-NetZero/FAIR/pull/155>`_) Implement general CSV filling function

(`#153 <https://github.com/OMS-NetZero/FAIR/pull/153>`_) Add support for python 3.12

(`#134 <https://github.com/OMS-NetZero/FAIR/pull/134>`_) Increase code coverage to 100%

v2.1.4
------

(`#152 <https://github.com/OMS-NetZero/FAIR/pull/152>`_) Fix bug in reading in species_configs CSV file when either ch4 or aci are omitted

(`#150 <https://github.com/OMS-NetZero/FAIR/pull/150>`_) Reformat for black update

(`#149 <https://github.com/OMS-NetZero/FAIR/pull/149>`_) Add nightly tests


v2.1.3
------

(`#147 <https://github.com/OMS-NetZero/FAIR/pull/147>`_) Remove support for python 3.7

(`#146 <https://github.com/OMS-NetZero/FAIR/pull/146>`_) Restarts for ocean heat content working correctly

v2.1.2
------

(`#138 <https://github.com/OMS-NetZero/FAIR/pull/138>`_) Zenodo DOI error when using `pooch` fixed

v2.1.1
------

(`#118 <https://github.com/OMS-NetZero/FAIR/pull/118>`_) Development branch merged in

(`#130 <https://github.com/OMS-NetZero/FAIR/issues/130>`_) Fixed breaking change in xarray 2023.9.0

(`#127 <https://github.com/OMS-NetZero/FAIR/pull/127>`_) Add a calibrated, constrained example to the documentation

(`#121 <https://github.com/OMS-NetZero/FAIR/pull/121>`_) Make `FAIR.ghg_forcing_offset` an attribute

(`#120 <https://github.com/OMS-NetZero/FAIR/pull/120>`_) Fix a weird bug with scipy-1.10 and linear algebra. Remove support for python 3.6, add support for 3.11

v2.1.0
------

(`#112 <https://github.com/OMS-NetZero/FAIR/pull/112>`_) Write docs for v2.1

(`#111 <https://github.com/OMS-NetZero/FAIR/pull/111>`_) Large overhaul of FaIR including adding most features from v2.0.0-alpha, plus species-dependent methane lifetime and new interface

v1.6.4
------

(`#101 <https://github.com/OMS-NetZero/FAIR/pull/101>`_) Add the SSP emissions scenarios as a module interface, like RCPs

v1.6.3
------

(`#94 <https://github.com/OMS-NetZero/FAIR/pull/94>`_) Enable restarts with Geoffroy temperature function and GIR carbon cycle

v1.6.2
------

(`#99 <https://github.com/OMS-NetZero/FAIR/pull/99>`_) Add option to use ozone forcing dependent on N2O concentrations

v1.6.1
------

(`#87 <https://github.com/OMS-NetZero/FAIR/pull/87>`_) Add Geoffroy temperature and prescribed forcing to inverse

(`#84 <https://github.com/OMS-NetZero/FAIR/pull/84>`_) Fix concentration-driven runs for 45-species FaIR

(`#83 <https://github.com/OMS-NetZero/FAIR/pull/83>`_) Support scmdata >= 0.7.1

earlier
-------

(`#82 <https://github.com/OMS-NetZero/FAIR/pull/82>`_) Expand AR6 forcing diagnostics to get aerosol direct forcing by species

(`#78 <https://github.com/OMS-NetZero/FAIR/pull/78>`_) Optimise ``fair.tools.scmdf.scmdf_to_emissions`` a bit

(`#77 <https://github.com/OMS-NetZero/FAIR/pull/77>`_) Fixed ``fair.tools.scmdf.scmdf_to_emissions``

(`#76 <https://github.com/OMS-NetZero/FAIR/pull/76>`_) Added in the GIR carbon cycle as an option and ScmDataFrame reader, required for openscm-runner and iiasa-climate-assessment

(`#69 <https://github.com/OMS-NetZero/FAIR/pull/69>`_) Added in switch to directly specify tropospheric ozone forcing time series and added in AR6 radiative efficiencies, lifetimes and molecular weights

(`#68 <https://github.com/OMS-NetZero/FAIR/pull/68>`_) Attempting to infill CFCs before 1765 raises ValueError

(`#62 <https://github.com/OMS-NetZero/FAIR/pull/62>`_) Add inverse carbon cycle to diagnose emissions from concentrations

(`#60 <https://github.com/OMS-NetZero/FAIR/pull/60>`_) Refactor carbon cycle into separate function

(`#4 <https://github.com/OMS-NetZero/FAIR/issues/4>`_) Make ``iirf_h`` a keyword parameter

(`#57 <https://github.com/OMS-NetZero/FAIR/pull/57>`_) Update to the ensemble generator to use the variance of the input data rather than the standard deviation

(`#52 <https://github.com/OMS-NetZero/FAIR/pull/52>`_) Fixed bug that didn't pick up first year of CO2 concentrations and radiative forcing after restart_in. Changed internal book-keeping of CO2 concentrations to be absolute, rather than anomaly from pre-industrial, to be consistent with other GHGs.

(`#49 <https://github.com/OMS-NetZero/FAIR/issues/49>`_) Change name of model to FaIR in docs, README and example notebooks

(`#47 <https://github.com/OMS-NetZero/FAIR/pull/47>`_) Remove ``requirements.txt`` and add ``.readthedocs.yml`` to put install requirements all in one place
