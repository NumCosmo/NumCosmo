#!/usr/bin/env python3
#
# check_test_paths.py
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

"""Check that the meson tests split by GLib test path run every subtest once.

A C test executable with a 'paths' key in `tests/c/meson.build` is registered
as one meson test per path, each running the subtree under its path with
`-r <path>`. A subtest registered in the executable's `main` under none of
those paths would never run, and one under two paths would run twice.

For every executable registered with `-r`, this script reads its meson tests
from `meson introspect --tests`, lists the executable's subtests with `-l` and
the subtests of each path with `-l -r <path>`, and fails unless every subtest
is selected by exactly one path. Every meson test of such an executable must
use `-r`; one without it runs all subtests. Finding no executable registered
with `-r` is an error, since the build registers at least one. `-l` lists
without running, and it omits the `/subprocess` paths, which run only through
their parent's trap.

Usage:
    python .github/scripts/check_test_paths.py <builddir>
"""

import argparse
import json
import os
import subprocess
import sys
from collections import defaultdict
from pathlib import Path


def list_subtests(exe: str, env: dict[str, str], prefix: str | None) -> list[str]:
    """Return the subtest paths `exe -l [-r prefix]` lists."""
    cmd = [exe, "-l"] + (["-r", prefix] if prefix is not None else [])
    out = subprocess.run(
        cmd, env=env, capture_output=True, text=True, check=True
    ).stdout
    paths = []
    for line in out.splitlines():
        line = line.removeprefix("# ").strip()
        if line.startswith("/"):
            paths.append(line)
    return paths


def find_executable(cmd: list[str], builddir: Path) -> str | None:
    """Return the first element of a test command that is a file in builddir."""
    for arg in cmd:
        path = Path(arg)
        if path.is_file() and builddir in path.resolve().parents:
            return arg
    return None


def check_executable(exe: str, tests: list[dict]) -> list[str]:
    """Return the errors of the path split of one executable."""
    errors = []
    name = Path(exe).name
    prefixes: dict[str, str] = {}
    env = dict(os.environ)
    env.update(tests[0].get("env", {}))
    for t in tests:
        cmd = t["cmd"]
        if "-r" not in cmd:
            errors.append(f"{t['name']}: has no -r, so it runs every subtest of {name}")
            continue
        prefixes[t["name"]] = cmd[cmd.index("-r") + 1]

    selected: dict[str, list[str]] = defaultdict(list)
    for test_name, prefix in prefixes.items():
        group = list_subtests(exe, env, prefix)
        if not group:
            errors.append(f"{test_name}: -r {prefix} selects no subtest")
        for path in group:
            selected[path].append(test_name)

    for path in list_subtests(exe, env, None):
        names = selected.get(path, [])
        if not names:
            errors.append(f"{name}: {path} is run by no meson test")
        elif len(names) > 1:
            errors.append(f"{name}: {path} is run by {', '.join(sorted(names))}")
    return errors


def main() -> int:
    """Check every executable registered with -r in the given build directory."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("builddir", type=Path)
    args = parser.parse_args()
    builddir = args.builddir.resolve()

    introspect = subprocess.run(
        ["meson", "introspect", "--tests", str(builddir)],
        capture_output=True,
        text=True,
        check=True,
    )
    by_exe: dict[str, list[dict]] = defaultdict(list)
    for t in json.loads(introspect.stdout):
        exe = find_executable(t["cmd"], builddir)
        if exe is not None:
            by_exe[exe].append(t)

    split = {
        exe: tests
        for exe, tests in by_exe.items()
        if any("-r" in t["cmd"] for t in tests)
    }
    errors = []
    if not split:
        errors.append(
            "no executable is registered with -r; check how tests/c/meson.build passes 'paths'"
        )
    for exe in sorted(split):
        errors += check_executable(exe, split[exe])

    for error in errors:
        print(error)
    print(f"{len(split)} executables split by test path, {len(errors)} errors")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
