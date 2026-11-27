"""ARTIFICIAL test fixtures. Nothing here is real observational data.

Every planet name starts with "FAKE-" and all values are invented to exercise
selection rules. Fixtures are written to pytest's temporary directories only,
never to data/.
"""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))


def fake_line(name, mobs, e_mobs, robs, e_robs, note, period="1.000", ref1="r1", mrref="r2"):
    """One table2.dat line in the documented fixed-width layout."""
    line = f"{name:<12} {period:>7} {mobs:>5} {e_mobs:>5} {robs:>5} {e_robs:>5} {ref1:>5} {mrref:>5} {note:<3}"
    assert len(line) == 60
    return line


# (name, Mobs, e_Mobs, Robs, e_Robs, Note) and the expected outcome under the
# default upper-limit policy.
FAKE_ROWS = [
    ("FAKE-001", "5.00", "1.00", "2.00", "0.10", "0", "included"),
    ("FAKE-002", "-1.20", "2.50", "1.50", "0.10", "0", "included"),  # negative mass kept
    ("FAKE-003", "0.00", "1.50", "3.00", "0.20", "0", "included"),  # zero mass kept
    ("FAKE-004", "4.00", "1.00", "1.00", "0.05", "0,1", "included"),  # compound note, lower edge
    ("FAKE-005", "9.00", "2.00", "4.00", "0.20", "0", "included"),  # upper edge
    ("FAKE-006", "3.00", "1.00", "0.99", "0.05", "0", "excluded"),  # just below range
    ("FAKE-007", "3.00", "1.00", "4.01", "0.20", "0", "excluded"),  # just above range
    ("FAKE-008", "3.00", "1.00", "2.00", "0.10", "1", "excluded"),  # not baseline
    ("FAKE-009", "7.00", "12.0", "2.00", "0.10", "0,4", "excluded"),  # e_Mobs is a 2-sigma bound
    ("FAKE-010", "6.00", "1.00", "2.50", "0.10", "0 5", "excluded"),  # upper bound only, space sep
    ("FAKE-015", "-0.50", "9.00", "3.50", "0.20", "0;6", "excluded"),  # interpolated bound, negative Mobs
    ("FAKE-011", "", "1.00", "2.00", "0.10", "0", "excluded"),  # missing mass
    ("FAKE-012", "2.00", "0.00", "2.00", "0.10", "0", "excluded"),  # zero uncertainty
    ("FAKE-013", "2.00", "1.00", "", "0.10", "0", "excluded"),  # missing radius
    ("FAKE-014", "2.00", "1.00", "2.00", "0.10", "0x", "unresolved"),  # unparsable note
]

FAKE_README = """\
ARTIFICIAL ReadMe fragment for tests (mimics the VizieR layout).

Byte-by-byte Description of file: table2.dat
--------------------------------------------------------------------------------
   Bytes Format Units   Label     Explanations
--------------------------------------------------------------------------------
   1- 12  A12   ---     Name      Planet name
  14- 20  F7.3  d       Period    Orbital period
  22- 26  F5.2  Mgeo    Mobs      Observed mass
  28- 32  F5.2  Mgeo    e_Mobs    Mass uncertainty
  34- 38  F5.2  Rgeo    Robs      Observed radius
  40- 44  F5.2  Rgeo    e_Robs    Radius uncertainty
  46- 50  A5    ---     1Ref      Reference
  52- 56  A5    ---     MRRef     Reference
  58- 60  A3    ---     Note      Notes
--------------------------------------------------------------------------------
Note (1): FAKE note text.
--------------------------------------------------------------------------------
"""


@pytest.fixture
def fake_raw_dir(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    lines = [fake_line(*row[:6]) for row in FAKE_ROWS]
    (raw / "table2.dat").write_text("\n".join(lines) + "\n")
    (raw / "refs.dat").write_text("r1 FAKE reference one\nr2 FAKE reference two\n")
    (raw / "ReadMe").write_text(FAKE_README)
    return raw
