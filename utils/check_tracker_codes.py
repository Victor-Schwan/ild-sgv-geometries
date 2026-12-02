"""Check (or write) TRACKER_CODES and TRACKER_NDF_PER_LAYER of the steering files.

    python utils/check_tracker_codes.py [GEOMETRY ...] [--write]

Without arguments all geometries of GEOMETRIES are checked. Needs SGV ($SGV_DIR) and the key4hep
release SGV was built with. Exit code 1 if a steering file doesn't match its geometry.

SGV (tests/usesgvlcio.F95) walks its tracking layers sorted by radius (barrel) and then by z
(forward), skipping calorimeter material, and starts a new group whenever the layer name changes.
TRACKER_CODES gives the number of groups, then one code per group, by position. A track's
subdetector hit numbers get, for code c, the entries 2c-2 and 2c-1 (hits in the fit, all hits),
counting TRACKER_NDF_PER_LAYER(c) / 2 hits per SGV layer.

Full simulation (MarlinTrk::addHitNumbersToTrack) fills the same entries from the system field of
the hit cell IDs, i.e. the DD4hep detector IDs. So the codes are those IDs:
    ILD@ILC (lcio::ILDDetID): VXD 1, SIT 2, FTD 3, TPC 4, SET 5, ETD 6
    ILD@FCC (k4geo ILD_common_FCCee/basic_defs.xml): vertex barrel 1, vertex endcap 2,
        inner tracker barrel 3, TPC 4, inner tracker endcap 5, SET 6

The group order depends on SGV's sort (an unstable quicksort, so layers of different names at the
same radius or z come out in an order that is hard to predict), so the groups are taken from the
table SGV prints at start-up, from a run on an empty input file.
"""

from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path

REPO_DIR = Path(__file__).resolve().parent.parent

# SGV keeps 14 characters of a layer name
NAME_LENGTH = 14
# steer(4, 0:100) in za_process.F95 holds 20 fixed entries, then the tracker codes, the
# calorimeter codes and the ndf per tracker code
STEER_SIZE = 100
STEER_FIXED = 20
CODES_PER_LINE = 20


@dataclass(frozen=True)
class TrackerScheme:
    """Layer-name patterns (full match, first match wins) -> code; pad rows of the TPC."""

    patterns: tuple[tuple[str, int], ...]
    tpc_code: int
    tpc_pad_rows: int


ILD_ILC_PATTERNS = (
    (r"VXD\d+", 1),
    (r"SIT\d+", 2),
    (r"FTD", 3),
    (r"TPC", 4),
    (r"SET", 5),
    (r"ETD", 6),
)
ILD_FCC_PATTERNS = (
    (r"VXD\d+", 1),
    (r"VXDENDCAP\d*", 2),
    (r"SIT\d+", 3),
    (r"TPC", 4),
    (r"SITENDCAP\d+", 5),
    (r"SET", 6),
)


@dataclass(frozen=True)
class Geometry:
    path: str
    steering: str
    scheme: TrackerScheme  # of the DD4hep model; TPC pad rows from its FixedPadSizeTPCData


GEOMETRIES = (
    Geometry(
        "ilc/sgv_geo_ILD_l5_v02.inp",
        "ilc/sgv_ild_ilc.steer",
        TrackerScheme(ILD_ILC_PATTERNS, tpc_code=4, tpc_pad_rows=220),
    ),
    Geometry(
        "fcc-ee/sgv_geo_ILD_FCCee_v01.inp",
        "fcc-ee/sgv_ild_fccee_v01.steer",
        TrackerScheme(ILD_FCC_PATTERNS, tpc_code=4, tpc_pad_rows=214),
    ),
    Geometry(
        "fcc-ee/sgv_geo_ILD_FCCee_v02.inp",
        "fcc-ee/sgv_ild_fccee_v02.steer",
        TrackerScheme(ILD_FCC_PATTERNS, tpc_code=4, tpc_pad_rows=158),
    ),
)

TRACKING_SECTIONS = ("BARREL_TRACKING", "FORWARD_TRACKING")
GROUP_LINE = re.compile(r"^\s+(\d+)\s+(\S+)\s+(-?\d+)(?:\s+\S+)?\s*$")
KEYWORD = re.compile(r"^\s*([A-Za-z_]+)\s*:(.*)$")


@dataclass(frozen=True)
class LayerGroups:
    tracking: tuple[str, ...]
    calorimeter: tuple[str, ...]


def parse_layer_groups(log: str) -> LayerGroups:
    """Tracking and calorimeter layer groups from the table SGV prints at start-up
    ("number name code [name]", numbered from 1 for the tracking and again for the calorimeter
    groups)."""
    runs: list[list[str]] = []
    for line in log.splitlines():
        match = GROUP_LINE.match(line)
        if not match:
            continue
        number, name = int(match.group(1)), match.group(2)
        if number == 1:
            if len(runs) == 2:
                break
            runs.append([])
        elif not runs or number != len(runs[-1]) + 1:
            continue  # not part of the table
        runs[-1].append(name)
    if len(runs) != 2:
        raise ValueError("SGV layer-group table not found in the SGV output")
    return LayerGroups(tuple(runs[0]), tuple(runs[1]))


def measuring_layers(geometry: str) -> dict[str, int]:
    """Number of measuring (CODE 1 or 2) tracking layers per layer name of an SGV geometry.

    Follows the SGV conventions: lines starting with C, c, * or ! are comments, a LAYER record
    without a name continues the previous name, REPEAT multiplies the layer.
    """
    counts: dict[str, int] = {}
    section = name = None
    layer: dict | None = None

    def finish():
        if layer and section in TRACKING_SECTIONS and layer["code"] in (1, 2):
            counts[layer["name"]] = counts.get(layer["name"], 0) + layer["times"]

    for line in geometry.splitlines():
        if not line.strip() or line[0] in "Cc*!":
            continue
        match = KEYWORD.match(line)
        if not match:
            continue
        keyword, rest = match.group(1).upper(), match.group(2)
        if keyword == "TYPE":
            finish()
            layer, section = None, rest.strip().upper()
        elif keyword == "LAYER":
            finish()
            name = rest.strip()[:NAME_LENGTH] or name
            layer = {"name": name, "code": 0, "times": 1}
        elif layer is not None and keyword == "REPEAT":
            times = re.search(r"TIMES\s*=\s*(\d+)", rest, re.IGNORECASE)
            layer["times"] = int(times.group(1)) if times else 1
        elif layer is not None and keyword == "MEASUREMENT":
            code = re.search(r"CODE\s*=\s*(\d+)", rest, re.IGNORECASE)
            if code:
                layer["code"] = int(code.group(1))
    finish()
    return counts


def _active_line(steering: list[str], key: str) -> int | None:
    pattern = re.compile(rf"^\s*{key}\s*=", re.IGNORECASE)
    return next((i for i, line in enumerate(steering) if pattern.match(line)), None)


def _continuation_end(steering: list[str], start: int) -> int:
    end = start + 1
    while end < len(steering):
        stripped = steering[end].strip()
        if not stripped or stripped[0] in "!&/" or "=" in stripped:
            break
        end += 1
    return end


def get_option(steering: str, key: str) -> list[int] | None:
    """Integer values of the active line "KEY = ..." incl. continuation lines, if any."""
    lines = steering.splitlines()
    start = _active_line(lines, key)
    if start is None:
        return None
    end = _continuation_end(lines, start)
    text = " ".join([lines[start].split("=", 1)[1], *lines[start + 1 : end]])
    return [int(v) for v in text.split()]


def set_option(steering: str, key: str, values: list[int]) -> str:
    """The steering with the active line "KEY = ..." (incl. continuation lines) replaced."""
    lines = steering.splitlines(keepends=True)
    start = _active_line(lines, key)
    if start is None:
        raise KeyError(f"no active {key} line in the steering")
    indent = lines[start][: len(lines[start]) - len(lines[start].lstrip())]
    chunks = [values[i : i + CODES_PER_LINE] for i in range(0, len(values), CODES_PER_LINE)]
    new = [f"{indent}{key} = {' '.join(map(str, chunks[0]))}\n"]
    new += [f"{indent}   {' '.join(map(str, chunk))}\n" for chunk in chunks[1:]]
    return "".join(lines[:start] + new + lines[_continuation_end(lines, start) :])


@dataclass(frozen=True)
class TrackerCodes:
    groups: tuple[str, ...]
    codes: tuple[int, ...]  # one per group
    ndf_per_layer: tuple[int, ...]  # one per code 1..max(codes)

    def options(self) -> dict[str, list[int]]:
        return {
            "TRACKER_CODES": [len(self.codes), *self.codes],
            "TRACKER_NDF_PER_LAYER": list(self.ndf_per_layer),
        }


def tracker_codes(groups: LayerGroups, geometry: Geometry) -> TrackerCodes:
    """Codes for SGV's tracking-layer groups of the geometry.

    Raises ValueError if a measuring layer has no code, a passive layer gets one, the steering's
    calorimeter codes don't match the calorimeter groups, or the lists overflow SGV's steering
    array.
    """
    scheme = geometry.scheme

    def code_of(name: str) -> int:
        for pattern, code in scheme.patterns:
            if re.fullmatch(pattern, name):
                return code
        return 0

    codes = tuple(code_of(g) for g in groups.tracking)
    measuring = measuring_layers((REPO_DIR / geometry.path).read_text())
    labelled = {g for g, c in zip(groups.tracking, codes) if c}
    problems = []
    if missing := sorted(set(measuring) - labelled):
        problems.append(f"measuring layers without a code: {', '.join(missing)}")
    if passive := sorted(labelled - set(measuring)):
        problems.append(f"passive layers with a code: {', '.join(passive)}")
    if unknown := sorted(set(measuring) - set(groups.tracking)):
        problems.append(f"measuring layers not in SGV's layer table: {', '.join(unknown)}")

    tpc_layers = sum(n for g, n in measuring.items() if code_of(g) == scheme.tpc_code)
    if not tpc_layers:
        problems.append("no measuring TPC layers")
    max_code = max(codes, default=0)
    ndf = [2] * max_code
    if tpc_layers and scheme.tpc_code <= max_code:
        # SGV counts layers * ndf / 2 hits, so a layer stands for pad_rows / layers rows
        ndf[scheme.tpc_code - 1] = round(2 * scheme.tpc_pad_rows / tpc_layers)

    calo = get_option((REPO_DIR / geometry.steering).read_text(), "CALORIMETER_CODES")
    n_calo = calo[0] if calo else 0
    if n_calo not in (0, len(groups.calorimeter)):
        problems.append(
            f"{geometry.steering} gives {n_calo} calorimeter codes, the geometry has "
            f"{len(groups.calorimeter)} calorimeter layer groups ({', '.join(groups.calorimeter)})"
        )
    used = STEER_FIXED + len(codes) + n_calo + max_code
    if used > STEER_SIZE:
        problems.append(
            f"tracker codes, calorimeter codes and ndf need {used} steering entries, SGV has "
            f"{STEER_SIZE}: give layers of one subdetector the same name"
        )
    if problems:
        raise ValueError("; ".join(problems))
    return TrackerCodes(groups.tracking, codes, tuple(ndf))


def sgv_layer_groups(geometry: Geometry) -> LayerGroups:
    """Runs SGV on an empty input file and reads its layer-group table."""
    sgv_dir = Path(os.environ["SGV_DIR"])
    work = Path(tempfile.mkdtemp(prefix="sgv-layers-"))
    try:
        shutil.copytree(sgv_dir / "tests", work, symlinks=True, dirs_exist_ok=True)
        for name in ("fort.17", "fort.51", "input.slcio"):
            (work / name).unlink(missing_ok=True)
        (work / "input.slcio").touch()
        (work / "fort.51").symlink_to(REPO_DIR / geometry.path)
        steering = (REPO_DIR / geometry.steering).read_text()
        steering = re.sub(r"(?im)^(\s*MAXEV\s*=).*$", r"\g<1> 0", steering)
        steering = re.sub(r"(?im)^(\s*INPUT_FILENAMES\s*=).*$", r"\g<1> 'input.slcio'", steering)
        steering = re.sub(r"(?im)^(\s*GENERATOR_INPUT_TYPE\s*=).*$", r"\g<1> 'LCIO'", steering)
        (work / "fort.17").write_text(steering)
        result = subprocess.run(
            ["bash", "-c", 'source "$SGV_DIR/sgvenv.sh" && ./usesgvlcio.exe'],
            cwd=work,
            capture_output=True,
            text=True,
            check=False,
        )
        if result.returncode != 0:
            output = (result.stdout + result.stderr)[-3000:]
            raise RuntimeError(f"SGV failed (exit code {result.returncode}):\n{output}")
        return parse_layer_groups(result.stdout)
    finally:
        shutil.rmtree(work)


def check(geometry: Geometry, write: bool) -> bool:
    """Prints the comparison; returns whether the steering matches (after writing, if asked)."""
    print(f"{geometry.path} with {geometry.steering}:")
    try:
        expected = tracker_codes(sgv_layer_groups(geometry), geometry).options()
    except (RuntimeError, ValueError) as e:
        print(f"  ERROR {e}")
        return False
    steering_path = REPO_DIR / geometry.steering
    steering = steering_path.read_text()
    ok = True
    for key, values in expected.items():
        current = get_option(steering, key)
        if current == values:
            print(f"  OK    {key}")
            continue
        if write:
            steering = set_option(steering, key, values)
            print(f"  WROTE {key} = {' '.join(map(str, values))}")
        else:
            ok = False
            shown = " ".join(map(str, current)) if current else "(not set)"
            expected_text = " ".join(map(str, values))
            print(f"  FAIL  {key}\n    steering: {shown}\n    expected: {expected_text}")
    if write:
        steering_path.write_text(steering)
    return ok


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("geometries", nargs="*", type=Path, help="Default: all")
    parser.add_argument("--write", action="store_true", help="Write the expected values")
    args = parser.parse_args()

    if "SGV_DIR" not in os.environ:
        sys.exit("$SGV_DIR not set: source the key4hep release SGV was built with and sgvenv.sh")
    known = {(REPO_DIR / g.path).resolve(): g for g in GEOMETRIES}
    selected = []
    for path in args.geometries or [REPO_DIR / g.path for g in GEOMETRIES]:
        if path.resolve() not in known:
            sys.exit(f"{path} is not in GEOMETRIES of {Path(__file__).name}")
        selected.append(known[path.resolve()])

    results = [check(g, args.write) for g in selected]
    return 0 if all(results) else 1


if __name__ == "__main__":
    sys.exit(main())
