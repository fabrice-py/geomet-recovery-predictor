"""Tests du Lot 3 de l'audit : calcul par classe granulometrique (liberation par classe selon
la texture, recuperation dependant de la taille, cyclone avec effet de densite et court-circuit,
broyage par mineral, convergence des boucles avec acceleration de Wegstein)."""
import numpy as np
import pytest

import gold as au
import texture as tx
from circuit import apply_unit
from classification import classify_stream
from comminution import grind_stream
from feed_generator import generate_feed, apply_p80
from flowsheet import make_flowsheet, solve_iterative
from laws_flotation import flotation_recovery
from separation import SeparationUnit
from size_classes import DEFAULT_GRID_UM

FLOT = {"collector_type": "xanthate_SIBX", "collector_gpt": 150, "frother_gpt": 25,
        "pulp_ph": 9.0, "residence_min": 6, "rotor_speed_rpm": 1200}
SIZES = np.asarray(tx.stream_sizes(type("S", (), {"size_grid": DEFAULT_GRID_UM,
                                                   "psd_curve": [0] * 17, "p80_um": 1})()))


def poly(p80=150):
    f = generate_feed("polymetallic_au_cu_zn_pb", 1, seed=42)[0]
    apply_p80(f, p80)
    return f


def mass_by_class(s, m):
    return s.solids_tph * s.modal[m] / 100.0 * tx.mineral_psd(s, m)


# ---------------------------------------------------------------- B2 : texture

def test_liberation_depend_de_la_taille_de_grain():
    f = poly(150)
    # Arsenopyrite (grains ~50 um) moins liberee que la pyrite (~100 um) au meme P80.
    assert f.liberation.degree["arsenopyrite"] < f.liberation.degree["pyrite_co"]
    # La gangue, abondante et grossiere, est presque toujours libre.
    assert f.liberation.degree["gangue_silicate"] > 0.95


def test_broyer_plus_fin_libere_davantage():
    f = poly(600)
    before = dict(f.liberation.degree)
    grind_stream(f, 13, 12)
    for m in ("chalcopyrite", "sphalerite", "galena"):
        assert f.liberation.degree[m] > before[m] + 0.05


def test_calage_meb():
    f = poly(150)
    tx.calibrate_mineral(f, "chalcopyrite", 0.80)
    assert f.liberation.degree["chalcopyrite"] == pytest.approx(0.80, abs=1e-4)
    L = tx.class_liberation(f, "chalcopyrite")
    assert np.all(np.diff(L) >= 0)          # la forme par classe est conservee


# ---------------------------------------------------------------- B1 : effet de taille

def test_flottation_en_cloche_selon_la_taille():
    f = poly(150)
    tx.set_uniform_liberation(f, 1.0)
    rec, _, _ = flotation_recovery(f, SeparationUnit("flotation", dict(FLOT, residence_min=2)),
                                   detailed=True)
    r = rec["chalcopyrite"]
    i_fine, i_mid, i_coarse = len(r) - 1, int(np.argmin(np.abs(SIZES - 45))), 2
    assert r[i_mid] > r[i_fine] and r[i_mid] > r[i_coarse]


def test_table_perd_les_fines():
    f = generate_feed("iron_flotation", 1, seed=1)[0]
    apply_p80(f, 150)
    tx.set_uniform_liberation(f, 1.0)
    conc, _ = apply_unit(f, SeparationUnit("shaking_table", {"deck_slope_deg": 3.0}))
    rec = mass_by_class(conc, "hematite") / mass_by_class(f, "hematite")
    i20 = int(np.argmin(np.abs(SIZES - 20)))
    i125 = int(np.argmin(np.abs(SIZES - 125)))
    assert rec[i20] < 0.6 * rec[i125]


def test_falcon_recupere_mieux_l_or_fin_que_la_table():
    f = poly(75)
    def native_rate(unit):
        c, _ = apply_unit(f, SeparationUnit(unit, {}))
        return c.assays["Au_native_gt"] * c.solids_tph / (f.assays["Au_native_gt"] * f.solids_tph)
    assert native_rate("falcon") > native_rate("shaking_table")


def test_finesse_de_broyage_pilote_la_flottation():
    def cu_rec(p80):
        f = poly(p80)
        c, _ = apply_unit(f, SeparationUnit("flotation", dict(FLOT)))
        return c.assays["Cu"] * c.solids_tph / (f.assays["Cu"] * f.solids_tph)
    assert cu_rec(75) > cu_rec(300) + 0.05


def test_separation_conserve_masse_par_classe():
    f = poly(150)
    c, t = apply_unit(f, SeparationUnit("flotation", dict(FLOT)))
    for m in f.modal:
        np.testing.assert_allclose(mass_by_class(c, m) + mass_by_class(t, m), mass_by_class(f, m),
                                   rtol=1e-9, atol=1e-12)


# ---------------------------------------------------------------- B4 : cyclone

def test_cyclone_effet_densite_et_court_circuit():
    f = poly(200)
    f.pct_solids_mass = 40.0
    over, under = classify_stream(f, diameter_cm=25, pressure_kpa=80)
    # Les denses (galene 7.5) partent davantage a la sousverse que la gangue (2.65).
    split = {m: under.modal[m] * under.solids_tph / (f.modal[m] * f.solids_tph) for m in f.modal}
    assert split["galena"] > split["gangue_silicate"] + 0.05
    # Court-circuit : la classe la plus fine part a la sousverse avec la fraction d'eau Rf.
    rf = under.cyclone_rf
    fine_split = mass_by_class(under, "gangue_silicate")[-1] / mass_by_class(f, "gangue_silicate")[-1]
    assert 0.05 < rf < 0.9
    assert fine_split == pytest.approx(rf, abs=0.02)
    # Bilans : masse par mineral et par classe, or.
    for m in f.modal:
        np.testing.assert_allclose(mass_by_class(over, m) + mass_by_class(under, m),
                                   mass_by_class(f, m), rtol=1e-9, atol=1e-12)
    g = lambda s: s.assays["Au_gt"] * s.solids_tph
    assert g(over) + g(under) == pytest.approx(g(f), rel=1e-9)


# ---------------------------------------------------------------- broyage par mineral

def test_broyage_population_par_mineral():
    f = poly(200)
    over, under = classify_stream(f, diameter_cm=25, pressure_kpa=80)
    grind_stream(under, 13, 10, modele="population")
    total = sum(mass_by_class(under, m) for m in under.modal) / under.solids_tph
    np.testing.assert_allclose(total, under.psd_curve, rtol=1e-9, atol=1e-12)


# ---------------------------------------------------------------- B11 : convergence

@pytest.mark.parametrize("modele", ["bond", "population"])
def test_boucle_broyage_converge_or_inclus(modele):
    f = poly(1200)
    fs = make_flowsheet(
        nodes={"mill": {"unit_type": "ball_mill", "settings": {"work_index": 13.0, "energy_kwht": 8.0,
                                                                "modele_broyage": modele}},
               "cyc": {"unit_type": "hydrocyclone", "settings": {"diameter_cm": 25.0, "pressure_kpa": 80.0}}},
        connections=[{"from": ("FEED", "out"), "to": "mill"}, {"from": ("mill", "out"), "to": "cyc"},
                     {"from": ("cyc", "underflow"), "to": "mill"}, {"from": ("cyc", "overflow"), "to": "FINAL"}])
    res = solve_iterative(fs, f)
    assert res["status"] == "converged"
    out = res["finals"][0][1]
    assert out.solids_tph == pytest.approx(f.solids_tph, rel=1e-5)
    assert out.assays["Au_gt"] * out.solids_tph == pytest.approx(f.assays["Au_gt"] * f.solids_tph, rel=1e-5)
    # L'or, dense, s'accumule dans la charge circulante (phenomene reel) : la sousverse est plus
    # riche en or que l'alimentation et que la surverse.
    under = res["node_outputs"]["cyc"]["underflow"]
    assert under.assays["Au_gt"] > 1.3 * f.assays["Au_gt"]
    assert under.assays["Au_gt"] > out.assays["Au_gt"]


def test_taille_de_grain_des_mineraux_personnalises():
    """La taille de grain fournie pour un mineral personnalise pilote sa liberation."""
    from data_models import Stream, LiberationState

    def lib(grain):
        props = {"minerai_x": {"density": 4.5, "magnetic": "diamagnetique",
                               "floatability": 0.8, "grain_um": grain},
                 "gangue_y": {"density": 2.7, "magnetic": "diamagnetique",
                              "floatability": 0.1, "grain_um": 400.0}}
        s = Stream(name="custom", solids_tph=100.0, modal={"minerai_x": 5.0, "gangue_y": 95.0},
                   liberation=LiberationState(degree={"minerai_x": 1.0, "gangue_y": 1.0}),
                   p80_um=150.0)
        apply_p80(s, 150.0, mineral_props=props)
        return s.liberation.degree["minerai_x"]
    assert lib(20.0) < lib(100.0) < lib(400.0)



def test_taille_de_grain_de_l_or():
    """Des grains d'or plus gros se liberent plus tot et se recuperent mieux sur table."""
    def run(grain):
        f = generate_feed("polymetallic_au_cu_zn_pb", 1, seed=42)[0]
        f.au_grain_um = grain
        apply_p80(f, 150)
        comp = au.components(f.assays)
        native = sum(comp[c] for c in au.NATIVE)
        c, _ = apply_unit(f, SeparationUnit("shaking_table", {}))
        rate = c.assays["Au_native_gt"] * c.solids_tph / (native * f.solids_tph)
        return comp["native_liberated"] / native, rate
    lib_fin, rate_fin = run(15.0)
    lib_gros, rate_gros = run(150.0)
    assert lib_gros > lib_fin + 0.2
    assert rate_gros > rate_fin
    # La taille de grain voyage avec le flux a travers une separation.
    f = generate_feed("polymetallic_au_cu_zn_pb", 1, seed=42)[0]
    f.au_grain_um = 80.0
    c, t = apply_unit(f, SeparationUnit("flotation", dict(FLOT)))
    assert c.au_grain_um == t.au_grain_um == 80.0
