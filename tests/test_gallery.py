"""Unit tests for gallery.py — slugification, path layout, sidecar round-trips.

The sidecar is the project's reproducibility guarantee: if the recorded
parameters don't round-trip exactly, a "reproducible" render isn't. Float
precision is the likely failure mode, so it's tested explicitly.
"""

from __future__ import annotations

import json
from datetime import datetime, timezone

import pytest

from skyrender import gallery


WHEN = datetime(2026, 7, 21, 14, 30, 45, tzinfo=timezone.utc)


# --------------------------------------------------------------------------
# slugify
# --------------------------------------------------------------------------

@pytest.mark.parametrize("raw,expected", [
    ("M51", "m51"),
    ("NGC 5194", "ngc5194"),
    ("  M31  ", "m31"),
    ("DSS2 Red", "dss2red"),
    ("2MASS-K", "2massk"),
    ("SDSSi/r/g", "sdssirg"),
    ("Andromeda Galaxy", "andromedagalaxy"),
    ("M8_hst", "m8hst"),
])
def test_slugify_known_inputs(raw, expected):
    assert gallery.slugify(raw) == expected


def test_slugify_strips_coordinate_punctuation():
    """Coordinate targets are legal input and must not produce path separators."""
    slug = gallery.slugify("13h29m52s +47d11m43s")
    assert slug == "13h29m52s47d11m43s"
    assert "/" not in slug and "\\" not in slug and " " not in slug


@pytest.mark.parametrize("hostile", ["../../etc/passwd", "..\\..\\windows", "/abs/path"])
def test_slugify_defuses_path_traversal(hostile):
    """A target name reaches the filesystem, so traversal must be impossible."""
    slug = gallery.slugify(hostile)
    assert ".." not in slug
    assert "/" not in slug and "\\" not in slug


def test_slugify_never_returns_empty():
    """An all-punctuation name would otherwise produce a nameless file."""
    assert gallery.slugify("!!!") == "x"
    assert gallery.slugify("") == "x"
    assert gallery.slugify("   ") == "x"


# --------------------------------------------------------------------------
# path layout
# --------------------------------------------------------------------------

def test_build_paths_matches_documented_layout(tmp_path):
    png, js = gallery.build_paths(tmp_path, "M51", "DSS2 Red", "linear", "percentile", WHEN)
    assert png.parent.name == "2026-07-21"
    assert png.name == "m51_dss2red_linear_percentile_143045.png"
    assert js.name == "m51_dss2red_linear_percentile_143045.json"
    assert png.suffix == ".png" and js.suffix == ".json"


def test_build_paths_creates_the_dated_directory(tmp_path):
    png, _ = gallery.build_paths(tmp_path, "M51", "DSS2 Red", "linear", "minmax", WHEN)
    assert png.parent.is_dir()


def test_png_and_json_share_a_stem(tmp_path):
    png, js = gallery.build_paths(tmp_path, "M51", "DSS2 Red", "linear", "minmax", WHEN)
    assert png.stem == js.stem


def test_build_color_paths_uses_palette_and_composite(tmp_path):
    png, _ = gallery.build_color_paths(tmp_path, "M8", "hstnarrow", "narrowband", WHEN)
    assert png.name == "m8_hstnarrow_narrowband_143045.png"


def test_build_sweep_dir_layout(tmp_path):
    d = gallery.build_sweep_dir(tmp_path, "M51", WHEN)
    assert d.is_dir()
    assert d.name == "m51_sweep_143045"
    assert d.parent.name == "2026-07-21"


def test_sweep_render_paths_are_unique_per_combo(tmp_path):
    d = gallery.build_sweep_dir(tmp_path, "M51", WHEN)
    a, _ = gallery.build_sweep_render_paths(d, "M51", "DSS2 Red", "linear", "percentile99.5")
    b, _ = gallery.build_sweep_render_paths(d, "M51", "DSS2 Red", "linear", "percentile98.0")
    assert a != b, "same-interval combos must not overwrite each other"


def test_identical_params_in_the_same_second_collide(tmp_path):
    """Documents a real, accepted limitation rather than asserting it's safe.

    Filenames are unique to the second. Two renders of the same target with
    identical parameters inside one second resolve to the same path, and the
    second silently overwrites the first. In practice a render takes far longer
    than a second and sweeps disambiguate via combo_label, so this has never
    fired — but it is a genuine collision, recorded here so it isn't a surprise.
    """
    first = gallery.build_paths(tmp_path, "M51", "DSS2 Red", "linear", "minmax", WHEN)
    second = gallery.build_paths(tmp_path, "M51", "DSS2 Red", "linear", "minmax", WHEN)
    assert first == second


# --------------------------------------------------------------------------
# sidecar round-trip
# --------------------------------------------------------------------------

def test_sidecar_round_trips_exactly(tmp_path):
    js = tmp_path / "render.json"
    meta = {
        "target": "M51",
        "resolved_name": "NGC 5194",
        "survey": "DSS2 Red",
        "stretch": "linear",
        "interval": "percentile",
        "percentile": 99.0,
        "size_arcmin": 30.0,
        "pixels": 1024,
        "invert": False,
        "coord": {"ra_deg": 202.4695833333, "dec_deg": 47.1952777778},
    }
    gallery.write_sidecar(js, meta)
    assert json.loads(js.read_text(encoding="utf-8")) == meta


def test_sidecar_preserves_float_precision(tmp_path):
    """Coordinates are the reproducibility-critical values; they must not drift."""
    js = tmp_path / "coords.json"
    meta = {"ra": 202.46958333333334, "dec": 47.19527777777778, "vmin": 1.0 / 3.0}
    gallery.write_sidecar(js, meta)
    loaded = json.loads(js.read_text(encoding="utf-8"))
    assert loaded["ra"] == meta["ra"]
    assert loaded["dec"] == meta["dec"]
    assert loaded["vmin"] == meta["vmin"]


def test_sidecar_is_human_readable(tmp_path):
    """The sidecar is meant to be read by a person diagnosing a bad render."""
    js = tmp_path / "s.json"
    gallery.write_sidecar(js, {"a": 1, "b": {"c": 2}})
    assert "\n" in js.read_text(encoding="utf-8")


def test_sidecar_handles_nested_per_channel_metadata(tmp_path):
    """Narrowband renders record a list of per-channel dicts."""
    js = tmp_path / "nb.json"
    meta = {"per_channel": [
        {"filter": "F658N", "vmin": 0.12, "vmax": 4.5},
        {"filter": "F656N", "vmin": 0.09, "vmax": 9.1},
        {"filter": "F502N", "vmin": 0.05, "vmax": 2.2},
    ]}
    gallery.write_sidecar(js, meta)
    assert json.loads(js.read_text(encoding="utf-8")) == meta


# --------------------------------------------------------------------------
# header_subset
# --------------------------------------------------------------------------

def test_header_subset_keeps_only_curated_keys():
    subset = gallery.header_subset({
        "SURVEY": "DSS2 Red", "NAXIS1": 1024, "TELESCOP": "HST",
        "RANDOM": "ignored", "COMMENT": "also ignored",
    })
    assert subset == {"SURVEY": "DSS2 Red", "NAXIS1": 1024, "TELESCOP": "HST"}


def test_header_subset_omits_absent_keys():
    assert gallery.header_subset({"SURVEY": "x"}) == {"SURVEY": "x"}


def test_header_subset_stringifies_non_json_safe_values():
    class Weird:
        def __str__(self):
            return "weird-value"

    subset = gallery.header_subset({"BUNIT": Weird()})
    assert subset["BUNIT"] == "weird-value"
    json.dumps(subset)  # must not raise


def test_header_subset_output_is_json_serializable():
    subset = gallery.header_subset({
        "SURVEY": "DSS2 Red", "CRVAL1": 202.46, "NAXIS1": 1024, "BUNIT": None,
    })
    assert json.loads(json.dumps(subset)) == subset


# --------------------------------------------------------------------------
# timestamp
# --------------------------------------------------------------------------

def test_utc_now_iso_format():
    stamp = gallery.utc_now_iso()
    assert stamp.endswith("Z")
    datetime.strptime(stamp, "%Y-%m-%dT%H:%M:%SZ")  # must not raise
