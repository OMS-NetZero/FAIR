"""Module for io tests."""

import pandas as pd
import pytest

from fair.exceptions import DuplicateSpecieError
from fair.io import DEFAULT_PROPERTIES_FILE, read_properties


def test_read_properties():
    read_properties(species=["CO2"])


def test_read_properties_duplicate_specie(tmp_path):
    df = pd.read_csv(DEFAULT_PROPERTIES_FILE)
    filename = tmp_path / "properties.csv"
    pd.concat([df, df[df["name"] == "CO2"]]).to_csv(filename, index=False)

    with pytest.raises(DuplicateSpecieError, match="CO2"):
        read_properties(filename)

    # duplicates of species that are not requested do not matter
    species, properties = read_properties(filename, species=["CH4"])
    assert list(properties) == ["CH4"]
