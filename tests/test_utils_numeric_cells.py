"""to_int / to_float keep their documented default for blank and NA cells (api-14)."""

import pytest

from viralscan._internal.utils import to_float, to_int


@pytest.mark.parametrize("value", ["", "NA", "nan", float("nan"), None, [1]])
def test_to_float_returns_the_default(value):
    assert to_float(value, 7.5) == 7.5


@pytest.mark.parametrize("value", ["", "NA", float("nan"), float("inf"), None])
def test_to_int_returns_the_default(value):
    assert to_int(value, 3) == 3


def test_numbers_and_numeric_strings_still_convert():
    assert to_int("4") == 4 and to_int(4.9) == 4
    assert to_float("2.5") == 2.5 and to_float(2) == 2.0
