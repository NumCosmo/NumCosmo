#!/usr/bin/env python3
#
# check_umbrella_headers.py
#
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

"""Check that every installed header is included by an umbrella header.

`numcosmo/numcosmo.h` and `numcosmo/numcosmo-math.h` are the only public include
surface (CONTRIBUTING.md, "Adding a new class"). The build and the tests cannot
see a header left out of both, since the bindings reach every class through
introspection.

The installed headers are the `*_headers` lists named in the `install_headers()`
call of `numcosmo/meson.build`: the entries of each list's `files()` block and of
its `+=` lines. The script fails, listing them, if any is not included as
`#include <numcosmo/...>` by one of the two umbrella headers.

Usage:
    python3 .github/scripts/check_umbrella_headers.py
"""

import re
import sys
from pathlib import Path

SRC = Path(__file__).resolve().parents[2] / "numcosmo"
UMBRELLAS = ("numcosmo.h", "numcosmo-math.h")


def installed_headers(meson: str) -> set[str]:
    """Return the headers of the lists that install_headers() installs."""
    call = re.search(r"^install_headers\((.*?)^\)", meson, re.DOTALL | re.MULTILINE)
    assert call is not None, "no install_headers() call in numcosmo/meson.build"
    headers: set[str] = set()
    for name in set(re.findall(r"\b(\w+_headers)\b", call.group(1))):
        block = re.search(
            rf"^{name} = files\((.*?)^\)", meson, re.DOTALL | re.MULTILINE
        )
        assert block is not None, f"no files() list for {name}"
        headers.update(re.findall(r"'([^']+\.h)'", block.group(1)))
        for line in re.findall(rf"^{name} \+= (.*)$", meson, re.MULTILINE):
            headers.update(re.findall(r"'([^']+\.h)'", line))
    return headers


def main() -> int:
    """Report the installed headers missing from both umbrella headers."""
    headers = installed_headers((SRC / "meson.build").read_text())
    included = {
        path
        for umbrella in UMBRELLAS
        for path in re.findall(
            r"^#include <numcosmo/(.+)>", (SRC / umbrella).read_text(), re.MULTILINE
        )
    }
    missing = sorted(headers - included)
    if missing:
        print("Installed headers not included by numcosmo.h or numcosmo-math.h:")
        for path in missing:
            print(f"  numcosmo/{path}")
        return 1
    print(f"All {len(headers)} installed headers are in an umbrella header.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
