"""Parser caches: repeated substrings share one immutable component, and the caches stay bounded."""

import pytest

import paftacular as pft
from paftacular import parser
from paftacular.constants import MAX_CACHE_SIZE


@pytest.fixture(autouse=True)
def _empty_caches():
    parser._clear_caches()
    yield
    parser._clear_caches()


@pytest.mark.parametrize(
    ("text", "field"),
    [
        ("y5-H2O", "neutral_losses"),
        ("y5+2i13C", "isotopes"),
        ("y5[M+Na]", "adducts"),
    ],
)
def test_repeated_modifier_text_shares_components(text, field):
    first = pft.parse(text)
    second = pft.parse(text)
    assert first == second
    assert getattr(first, field) is getattr(second, field)


def test_repeated_ion_text_shares_ion_component():
    assert pft.parse("r[TMT127N]").ion_type is pft.parse("r[TMT127N]^2").ion_type


def test_repeated_mass_error_shares_component():
    assert pft.parse("y5/1.2ppm").mass_error is pft.parse("b3/1.2ppm").mass_error


def test_constructed_components_are_not_interned():
    # Constructors build fresh objects. Only the parser caches, by substring.
    assert pft.NeutralLoss(-1, base_formula="H2O") == pft.NeutralLoss(-1, base_formula="H2O")
    assert pft.NeutralLoss(-1, base_formula="H2O") is not pft.NeutralLoss(-1, base_formula="H2O")


def test_ion_cache_is_bounded():
    for index in range(MAX_CACHE_SIZE + 25):
        pft.parse(f"?{index}")
    assert len(parser._ION_CACHE) == MAX_CACHE_SIZE
    assert "?0" not in parser._ION_CACHE
    assert f"?{MAX_CACHE_SIZE + 24}" in parser._ION_CACHE


def test_modifier_cache_is_bounded():
    for index in range(MAX_CACHE_SIZE + 5):
        pft.parse(f"y2-{index + 1}.5")
    assert len(parser._LOSS_CACHE) == MAX_CACHE_SIZE


def test_clear_caches_empties_every_cache():
    pft.parse("y5-H2O+i[M+Na]/1.2ppm")
    parser._clear_caches()
    assert len(parser._ION_CACHE) == 0
    for cache in (parser._LOSS_CACHE, parser._ISOTOPE_CACHE, parser._ADDUCT_CACHE, parser._MASS_ERROR_CACHE):
        assert len(cache) == 0


def test_eviction_is_thread_safe():
    # Several threads filling and evicting the same caches must never leak a KeyError.
    import sys
    import threading

    errors: list[BaseException] = []

    def work(thread: int) -> None:
        try:
            for index in range(4000):
                pft.parse(f"y{index % 50 + 1}{{DE}}-{index}.{thread}5^{1 + index % 3}")
        except BaseException as error:  # noqa: BLE001
            errors.append(error)

    interval = sys.getswitchinterval()
    sys.setswitchinterval(1e-6)
    try:
        threads = [threading.Thread(target=work, args=(thread,)) for thread in range(4)]
        for thread in threads:
            thread.start()
        for thread in threads:
            thread.join()
    finally:
        sys.setswitchinterval(interval)
    assert errors == []
    assert len(parser._LOSS_CACHE) <= MAX_CACHE_SIZE
    assert len(parser._ION_CACHE) <= MAX_CACHE_SIZE


def test_clear_caches_empties_the_analyte_parse_cache():
    """_clear_caches() is the package's one clear-all, so it must reach resolution's cache too."""
    pytest.importorskip("peptacular")
    from paftacular import resolution

    resolution._parse_analyte.cache_clear()
    pft.parse("y3").resolve("PEPTIDEK")
    assert resolution._parse_analyte.cache_info().currsize == 1
    parser._clear_caches()
    assert resolution._parse_analyte.cache_info().currsize == 0


def test_clear_caches_empties_the_sequence_composition_cache():
    pytest.importorskip("peptacular")
    from paftacular.annotation import _cached_sequence_comp

    annotation = pft.parse("y5{PEPTI}")
    annotation.comp()
    annotation.comp()
    assert _cached_sequence_comp.cache_info().hits == 1
    assert _cached_sequence_comp.cache_info().currsize == 1
    parser._clear_caches()
    assert _cached_sequence_comp.cache_info().currsize == 0


def test_mutating_composition_does_not_affect_later_calls():
    pytest.importorskip("peptacular")
    annotation = pft.parse("y5{PEPTI}")
    composition = annotation.comp()
    expected = composition.copy()
    composition.clear()
    assert annotation.comp() == expected


def test_sequence_composition_distinguishes_labile_modifications():
    pytest.importorskip("peptacular")
    assert pft.parse("y2{{Glycan:Hex}PE}").comp() == pft.parse("y2{PE}").comp()
    assert pft.parse("p").resolve("{Glycan:Hex}PE").comp() != pft.parse("p").resolve("PE").comp()


def test_side_chain_composition_ignores_cached_sequence_modifications():
    pytest.importorskip("peptacular")
    pft.parse("y3{S[Phospho]EK}").comp()
    assert pft.parse("v3{S[Phospho]EK}").comp() == pft.parse("v3{SEK}").comp()
