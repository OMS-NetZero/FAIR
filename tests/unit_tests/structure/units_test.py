"""Module for unit tests of units."""

import numpy as np
import pandas as pd

from fair.structure.units import DEFAULT_PROPERTIES_FILE


def test_molecular_weight_from_formula():
    df = pd.read_csv(DEFAULT_PROPERTIES_FILE, index_col=0)
    atoms = {"C": 12.011, "H": 1.008, "F": 18.998}
    for specie, (c, h, f) in {
        "CF4": (1, 0, 4),
        "HFC-23": (1, 1, 3),
        "HFC-32": (1, 2, 2),
        "HFC-125": (2, 1, 5),
        "HFC-134a": (2, 2, 4),
        "HFC-143a": (2, 3, 3),
        "HFC-152a": (2, 4, 2),
        "HFC-227ea": (3, 1, 7),
    }.items():
        expected = c * atoms["C"] + h * atoms["H"] + f * atoms["F"]
        np.testing.assert_allclose(
            df.loc[specie, "molecular_weight"], expected, atol=0.02
        )
