"""Unit tests for Kenneth French 49 Industry CSV parser and missing-value recoding."""

from __future__ import annotations

import numpy as np
from src.fetch_kf49 import parse_kf49_csv


SYNTHETIC_KF49_SAMPLE = """This file was created by CMPT_IND_RETS using the 2026 CRSP database.
  Missing data are indicated by -99.99 or -999.

  Average Value Weighted Returns -- Monthly
,Agric,Food,Soda
196906,  1.50, -99.99,  2.00
196907,  2.00,   1.00, -1.50
196908, -0.50,   0.25,  3.00

  Average Equal Weighted Returns -- Monthly
,Agric,Food,Soda
196906,  1.00, -999,    2.50
196907,  1.20,   0.80, -1.00
196908, -0.40,   0.10,  2.20
"""


def test_parse_kf49_csv_handles_missing_and_percent_units():
    vw, ew, meta = parse_kf49_csv(SYNTHETIC_KF49_SAMPLE)
    assert list(vw.columns) == ["Agric", "Food", "Soda"]
    assert len(vw) == 3 and len(ew) == 3
    # Missing codes -99.99 and -999 become NaN
    assert np.isnan(vw.loc["1969-06-01", "Food"])
    assert np.isnan(ew.loc["1969-06-01", "Food"])
    # Percent converted to decimal simple returns
    assert np.isclose(vw.loc["1969-07-01", "Agric"], 0.02)
    assert np.isclose(vw.loc["1969-07-01", "Soda"], -0.015)
    assert np.isclose(ew.loc["1969-08-01", "Soda"], 0.022)
    assert "CRSP" in meta["header_preview"]
