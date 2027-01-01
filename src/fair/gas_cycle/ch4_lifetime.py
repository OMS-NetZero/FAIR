"""Methane lifetime definition that is based on multiple species."""

import numpy as np

from ..constants import SPECIES_AXIS


def calculate_alpha_ch4(
    emissions,
    concentration,
    temperature,
    baseline_emissions,
    baseline_concentration,
    ch4_lifetime_chemical_sensitivity,
    ch4_lifetime_temperature_sensitivity,
    emissions_indices,
    concentration_indices,
    floor=0.01,
    exponential_temperature=False,
):
    """Calculate methane lifetime scaling factor.

    Parameters
    ----------
    emissions : np.ndarray
        Emitted species
    concentration : np.ndarray
        Species derived from concentration (including EESC)
    temperature : np.ndarray
        Global mean surface level temperature anomaly
    baseline_emissions : np.ndarray
        reference, possibly pre-industrial, emissions
    baseline_concentration : np.ndarray
        reference, possibly pre-industrial, concentration
    ch4_lifetime_chemical_sensitivity : np.ndarray
        per-species sensitivity of change in CH4 lifetime per unit emission.
    ch4_lifetime_temperature_sensitivity : np.ndarray
        per-species sensitivity of change in CH4 lifetime per unit concentration
        increase.
    emissions_indices : np.ndarray of bool
        Which species indices to use emissions from.
    concentration_indices : np.ndarray of bool
        Which species indices to use concentration from.
    floor : float
        lowest value to use for logarithmic dependence in methane lifetime
        partial factor (negative values cause errors, and positive values
        close to zero may cause unrealistically short lifetimes)
    exponential_temperature : bool
        if True, the temperature factor is ``exp(sensitivity * temperature)``,
        which is positive at any warming. If False, it is
        ``1 + sensitivity * temperature``, limited below by ``floor``. Both have
        the same slope at zero warming.

    Returns
    -------
    alpha_ch4 : np.ndarray
        Scaling factor to baseline methane lifetime.
    """
    log_floor = np.log(floor)

    if exponential_temperature:
        log_temperature_scaling = temperature * ch4_lifetime_temperature_sensitivity
    else:
        log_temperature_scaling = np.log(
            np.fmax(1 + temperature * ch4_lifetime_temperature_sensitivity, floor)
        )

    log_lifetime_scaling = (
        np.sum(
            np.fmax(
                np.log(
                    1
                    + (
                        emissions[..., emissions_indices]
                        - baseline_emissions[..., emissions_indices]
                    )
                    * ch4_lifetime_chemical_sensitivity[..., emissions_indices]
                ),
                log_floor,
            ),
            axis=SPECIES_AXIS,
            keepdims=True,
        )
        + np.sum(
            np.fmax(
                np.log(
                    1
                    + (
                        concentration[..., concentration_indices]
                        - baseline_concentration[..., concentration_indices]
                    )
                    * ch4_lifetime_chemical_sensitivity[..., concentration_indices],
                ),
                log_floor,
            ),
            axis=SPECIES_AXIS,
            keepdims=True,
        )
        + log_temperature_scaling
    )

    return np.exp(log_lifetime_scaling)
