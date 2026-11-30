"""python -m pytest tests   (needs mcmr installed; the library is found automatically)"""
import warnings

import pytest

import mcmr


@pytest.fixture(scope="module")
def lib():
    return mcmr.SracLibrary()


def pin_world():
    w = mcmr.World(1.0, 1.0, [], [], [["water"]], [[1]], "reflective", "reflective", "reflective", "reflective")
    w.add_mixture("water", {"H1": 4.4e-2, "O16": 2.2e-2}, T=600, bound={"H1": "H2O"})
    return w


def test_search(lib):
    assert lib.temperatures == [293.15, 600.0, 900.0]
    assert "U235" in lib.isotopes("U") and "u-235" in lib
    assert lib.variants("H1")[0] is None and "H2O" in lib.variants("H1")


def test_same_data_as_full_file_parse(lib):
    full = mcmr.MaterialLibrary.load(f"{lib.path}/T0900.0K/isotopes.xml").isotopes["U238"]
    one = lib.isotope("U238", 900)
    for key in ("sigma_t", "sigma_s", "sigma_f", "nu", "chi_fission", "chi_scatter"):
        assert getattr(one, key) == getattr(full, key)


def test_temperature_and_variant_select_different_data(lib):
    assert lib.isotope("O16", 600).sigma_t != lib.isotope("O16", 900).sigma_t
    assert lib.isotope("H1", 600).sigma_t != lib.isotope("H1", 600, "H2O").sigma_t


def test_errors(lib):
    with pytest.raises(ValueError, match="no SRAC data at T"):
        lib.isotope("U235", 450)
    with pytest.raises(ValueError, match="no variant"):
        lib.isotope("U235", 600, "H2O")
    with pytest.raises(ValueError, match="needs a temperature"):
        pin_world().add_mixture("a", {"H1": 0.01}, bound={"H1": "H2O"})
    with pytest.raises(ValueError, match="not one of its isotopes"):
        pin_world().add_mixture("a", {"H1": 0.01}, T=600, bound={"O16": "UO2"})


def test_clamp_warning(lib):
    with pytest.warns(UserWarning, match="clamped to 800 K"):
        lib.isotope("H1", 900, "H2O")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        lib.isotope("H1", 293.15, "H2O")  # 0.45 K below the grid: not worth a warning


def test_run_loads_only_used_isotopes():
    fresh = mcmr.SracLibrary()
    pin_world().run(N=100, mode="group", group_materials=fresh, seed=1)
    assert sorted(name for _, name in fresh._cache) == ["H1", "O16"]


def test_run_matches_manual_library(lib):
    manual = lib.load(["H1", "O16"], T=600, bound={"H1": "H2O"})
    w = pin_world()
    plain = mcmr.World(1.0, 1.0, [], [], [["water"]], [[1]], "reflective", "reflective", "reflective", "reflective")
    plain.add_mixture("water", w.mixtures["water"])
    a = w.run(N=500, mode="group", group_materials=lib, seed=3).get_tally()
    b = plain.run(N=500, mode="group", group_materials=manual, seed=3).get_tally()
    assert a.flux_tally == b.flux_tally
    with pytest.raises(ValueError, match="only a SracLibrary"):
        w.run(N=10, mode="group", group_materials=manual)
    with pytest.raises(ValueError, match="no temperature"):
        plain.run(N=10, mode="group", group_materials=lib)


def test_world_and_geometry_round_trip(tmp_path):
    geom = mcmr.Geometry(1.0, 1.0, default_material="water", default_source=1)
    geom.add_mixture("water", {"H1": 4.4e-2, "O16": 2.2e-2}, T=600, bound={"H-1": "H2O"})
    path = str(tmp_path / "w.xml")
    geom.build().export(path)
    loaded = mcmr.World.load(path)
    assert loaded.mixture_conditions == {"water": {"T": 600.0, "bound": {"H1": "H2O"}}}


def test_directory_from_environment(monkeypatch, tmp_path):
    monkeypatch.setenv("MCMR_SRAC_DIR", str(tmp_path))
    with pytest.raises(FileNotFoundError):
        mcmr.SracLibrary()
