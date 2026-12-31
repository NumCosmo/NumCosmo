#
# test_py_stamp.py
#
# Thu Dec 31 14:37:08 2026
# Copyright  2026  Sandro Dias Pinto Vitenti
# <vitenti@uel.br>
#
# test_py_stamp.py
# Copyright (C) 2026 Sandro Dias Pinto Vitenti <vitenti@uel.br>
#
# numcosmo is free software: you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the
# Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# numcosmo is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
# See the GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along
# with this program.  If not, see <http://www.gnu.org/licenses/>.

"""Test the Python comparison and hash of NcmStamp."""

import pytest

from numcosmo_py import Ncm

Ncm.cfg_init()


class _Plain:
    """A Python class unrelated to the library."""


def _copy(stamp: Ncm.Stamp) -> Ncm.Stamp:
    """Return another stamp with the time and the identifier of stamp."""
    return Ncm.Stamp(time=stamp.get_time(), id=stamp.peek_id())


def test_stamp_equal_stamps():
    """Two stamps with the same time and identifier are equal and hash alike."""
    stamp = Ncm.Stamp.new()
    copy = _copy(stamp)

    assert copy is not stamp
    assert (stamp == copy) is True
    assert (copy == stamp) is True
    assert (stamp != copy) is False
    assert hash(stamp) == hash(copy)
    assert stamp.equal(copy)


def test_stamp_different_stamps():
    """Two new stamps are different."""
    stamp = Ncm.Stamp.new()
    other = Ncm.Stamp.new()

    assert (stamp != other) is True
    assert (stamp == other) is False


def test_stamp_set_and_membership():
    """Equal stamps are one element of a set and are found in a list."""
    stamp = Ncm.Stamp.new()
    copy = _copy(stamp)
    other = Ncm.Stamp.new()

    assert len({stamp, copy, other}) == 2
    assert copy in [other, stamp]
    assert stamp in [3, "text", None, [1], _Plain(), copy]


@pytest.mark.parametrize(
    "value",
    [
        3,
        2.5,
        "text",
        None,
        True,
        [1, 2],
        {"k": 1},
        (1, 2),
        _Plain(),
        object(),
        Ncm.Vector.new(2),
    ],
    ids=[
        "int",
        "float",
        "str",
        "None",
        "bool",
        "list",
        "dict",
        "tuple",
        "plain",
        "object",
        "vector",
    ],
)
def test_stamp_other_types(value):
    """A stamp is different from a value of any other type, in both orders."""
    stamp = Ncm.Stamp.new()

    assert (stamp == value) is False
    assert (stamp != value) is True
    assert (value == stamp) is False
    assert (value != stamp) is True
