"""Tests de non-regression du Lot 1 de l'audit (decembre 2026) : chaque test verrouille un bug
corrige (bilan or, bilan par element, flottation en serie, coherence de la liberation,
associations, broyage a sec, etat global des presets, convergence des boucles)."""
import copy

import pytest

import gold as au
import population_grinding as pg
from circuit import run_series, apply_unit
from comminution import grind_stream
from feed_generator import generate_feed, apply_p80, liberation_from_p80, liberation_law
from flowsheet import make_flowsheet, solve_iterative, merge_streams
from geomet_curves import kinetics_curve
from laws_flotation import flotation_recovery
from laws_gravity import gravity_cutpoint
from separation import SeparationUnit
from size_classes import DEFAULT_GRID_UM

FLOT = {"collector_type": "xanthate_SIBX", "collector_gpt": 150, "frother_gpt": 25,
        "pulp_ph": 9.0, "residence_min": 6, "rotor_speed_rpm": 1200}


def feed_au(p80=150):
    f = generate_feed("polymetallic_au_cu_zn_pb", 1, seed=42)[0]
    apply_p80(f, p80)
    return f


def gold_g(stream):
    return stream.assays.get("Au_gt", 0.0) * stream.solids_tph


def element_t(stream, el):
    return stream.assays.get(el, 0.0) * stream.solids_tph


def products(result):
    return list(result["concentrates"].values()) + [result["final_tail"]]


# ---------------------------------------------------------------- A2 / A3 / A4 : or

@pytest.mark.parametrize("unit", [
    SeparationUnit("flotation", dict(FLOT)),
    SeparationUnit("shaking_table", {"deck_slope_deg": 4.0}),
    SeparationUnit("magnetic", {"mode": "WHIMS_wet"}),
])
def test_separation_conserve_or(unit):
    f = feed_au()
    c, t = apply_unit(f, unit)
    assert gold_g(c) + gold_g(t) == pytest.approx(gold_g(f), rel=1e-9)


def test_composantes_or_somment_au_total():
    f = feed_au()
    comp = au.components(f.assays)
    assert sum(comp.values()) == pytest.approx(f.assays["Au_gt"], rel=1e-12)


def test_serie_conserve_or_et_elements():
    f = feed_au()
    stages = [("flot1", SeparationUnit("flotation", dict(FLOT))),
              ("table", SeparationUnit("shaking_table", {"deck_slope_deg": 3.0})),
              ("flot2", SeparationUnit("flotation", dict(FLOT, activated_minerals=["pyrite_co"])))]
    r = run_series(f, stages)
    prods = products(r)
    assert sum(gold_g(p) for p in prods) == pytest.approx(gold_g(f), rel=1e-9)
    for el in ("Cu", "Zn", "Pb", "Fe", "S", "SiO2"):
        assert sum(element_t(p, el) for p in prods) == pytest.approx(element_t(f, el), rel=1e-9)


def test_or_natif_recupere_en_gravite_en_aval():
    """Une table placee apres un premier etage doit encore voir l'or natif qui lui arrive, et
    le recuperer au meme taux qu'une table placee en tete (memes grains d'or)."""
    f = feed_au()
    table = SeparationUnit("shaking_table", {"deck_slope_deg": 3.0})
    stages = [("flot", SeparationUnit("flotation", dict(FLOT, collector_gpt=20, residence_min=2))),
              ("table", table)]
    r = run_series(f, stages)
    table_feed = r["stage_feeds"]["table"]
    native_in = table_feed.assays["Au_native_gt"] * table_feed.solids_tph
    native_conc = r["concentrates"]["table"].assays["Au_native_gt"] * r["concentrates"]["table"].solids_tph
    c1, _ = apply_unit(f, table)
    rate_head = c1.assays["Au_native_gt"] * c1.solids_tph / (f.assays["Au_native_gt"] * f.solids_tph)
    assert native_in > 0
    assert native_conc / native_in == pytest.approx(rate_head, rel=0.05)


def test_merge_conserve_or_et_etat():
    f = feed_au()
    f.liberation.associations = {"chalcopyrite": {"gangue_silicate": 1.0}}
    c, t = apply_unit(f, SeparationUnit("flotation", dict(FLOT)))
    m = merge_streams([c, t])
    assert gold_g(m) == pytest.approx(gold_g(f), rel=1e-9)
    for mineral, pct in f.modal.items():
        assert m.modal[mineral] == pytest.approx(pct, rel=1e-9)
    assert m.liberation.associations is not None
    assert m.profile_name == f.profile_name
    # Liberation ponderee par la masse du mineral : recombiner conc + rejet rend celle du feed.
    for mineral, lib in f.liberation.degree.items():
        assert m.liberation.degree[mineral] == pytest.approx(lib, rel=1e-9)


# ---------------------------------------------------------------- A1 / A5 : liberation

def test_liberation_coherente_partout():
    """Lot 3 : le degre scalaire est la moyenne massique de la liberation par classe, la
    liberation decroit avec la taille de la classe, et la liberation moyenne avec le P80."""
    import numpy as np
    import texture as tx
    f = feed_au()
    means = []
    for p80 in (60, 150, 300, 1000):
        apply_p80(f, p80)
        for m in f.modal:
            L = tx.class_liberation(f, m)
            assert np.all(np.diff(L) >= -1e-12)          # classes rangees du grossier au fin
            w = tx.mineral_psd(f, m)
            assert f.liberation.degree[m] == pytest.approx(float(np.dot(w, L) / w.sum()))
        means.append(f.liberation.degree["chalcopyrite"])
    assert means == sorted(means, reverse=True)


def test_broyage_conserve_associations_et_libere():
    f = feed_au(p80=800)
    f.liberation.associations = {"chalcopyrite": {"gangue_silicate": 1.0}}
    before = dict(f.liberation.degree)
    grind_stream(f, 13, 12)
    assert f.liberation.associations == {"chalcopyrite": {"gangue_silicate": 1.0}}
    assert all(f.liberation.degree[m] >= before[m] - 1e-12 for m in before)


def test_rebroyage_conserve_l_or_par_famille():
    f = feed_au(p80=800)
    comp0 = au.components(f.assays)
    grind_stream(f, 13, 12)
    comp1 = au.components(f.assays)
    assert comp1["sulfide"] == pytest.approx(comp0["sulfide"])
    assert sum(comp1[c] for c in au.NATIVE) == pytest.approx(sum(comp0[c] for c in au.NATIVE))
    assert comp1["native_liberated"] >= comp0["native_liberated"] - 1e-12
    assert sum(comp1.values()) == pytest.approx(sum(comp0.values()))


# ---------------------------------------------------------------- A6 : flottation en serie

def test_flottation_serie_equivaut_a_temps_cumule():
    f = generate_feed("polymetallic_refractory_au", 1, seed=3)[0]
    cell = lambda t: SeparationUnit("flotation", {"collector_gpt": 100, "residence_min": t})
    r3 = run_series(f, [(f"c{i}", cell(5)) for i in range(3)])
    r1 = run_series(f, [("c", cell(15))])
    for el in ("Cu", "Zn", "SiO2"):
        rec3 = sum(element_t(c, el) for c in r3["concentrates"].values()) / element_t(f, el)
        rec1 = element_t(r1["concentrates"]["c"], el) / element_t(f, el)
        assert rec3 == pytest.approx(rec1, abs=0.005)


def test_mineral_deprime_puis_active_reste_flottable():
    """Un mineral deprime a l'etage 1 doit flotter normalement une fois active a l'etage 2."""
    f = generate_feed("polymetallic_refractory_au", 1, seed=3)[0]
    st1 = SeparationUnit("flotation", dict(FLOT, depressed_minerals=["sphalerite"]))
    st2 = SeparationUnit("flotation", dict(FLOT, activated_minerals=["sphalerite"]))
    _, tail = apply_unit(f, st1)
    rec_stage1 = flotation_recovery(f, st1)["sphalerite"]
    rec_after = flotation_recovery(tail, st2)["sphalerite"]
    rec_fresh = flotation_recovery(f, st2)["sphalerite"]
    # Legerement sous la valeur fraiche (l'etage deprime a quand meme preleve les meilleures
    # particules), mais loin d'etre "non flottable" comme le refus de l'etage 1 le laisserait croire.
    assert rec_after > 0.95 * rec_fresh
    assert rec_after > 3 * rec_stage1


def test_courbe_cinetique_coherente_avec_la_separation():
    f = feed_au()
    unit = SeparationUnit("flotation", dict(FLOT, residence_min=6.0))
    curves = kinetics_curve(f, unit, t_max=12.0, n_points=3)   # t = 0, 6, 12
    reco = flotation_recovery(f, unit)
    for m, (times, recs) in curves.items():
        assert times[1] == pytest.approx(6.0)
        assert recs[1] == pytest.approx(100 * reco[m], abs=0.01)


# ---------------------------------------------------------------- A7 / A9 : broyage

def test_broyage_sec_plus_grossier_que_humide():
    def p80(mode):
        g = generate_feed("iron_flotation", 1, seed=1)[0]
        apply_p80(g, 1000)
        g.pct_solids_mass = 96.0   # minerai concasse : le broyeur humide le dilue a 75 %
        grind_stream(g, 13, 10, mode=mode, pct_solids=75)
        return g.p80_um
    assert p80("sec") > p80("humide")


def test_preset_materiau_sans_etat_global():
    before = (pg.SEL_ALPHA, pg.SEL_LAMBDA, pg.SEL_K_MU, pg.MATERIAL_VITESSE_REL)

    def ground(mat):
        g = generate_feed("iron_flotation", 1, seed=1)[0]
        apply_p80(g, 1000)
        grind_stream(g, 13, 10, modele="population", materiau=mat)
        return g.p80_um
    p_marbre, p_perso = ground("marbre"), ground("personnalise")
    assert (pg.SEL_ALPHA, pg.SEL_LAMBDA, pg.SEL_K_MU, pg.MATERIAL_VITESSE_REL) == before
    assert p_marbre != p_perso


# ---------------------------------------------------------------- A8 : reglages actifs

def test_eau_de_lavage_et_fluidisation_actives():
    d_lo, _ = gravity_cutpoint(SeparationUnit("shaking_table", {"wash_water_lpm": 5.0}))
    d_hi, _ = gravity_cutpoint(SeparationUnit("shaking_table", {"wash_water_lpm": 40.0}))
    assert d_hi > d_lo
    f_lo, _ = gravity_cutpoint(SeparationUnit("falcon", {"fluid_water_lpm": 2.0}))
    f_hi, _ = gravity_cutpoint(SeparationUnit("falcon", {"fluid_water_lpm": 20.0}))
    assert f_hi > f_lo


# ---------------------------------------------------------------- A10 : convergence

def test_boucle_fermee_bilan_strict_or_compris():
    f = feed_au(p80=1200)
    fs = make_flowsheet(
        nodes={
            "mill": {"unit_type": "ball_mill", "settings": {"work_index": 13.0, "energy_kwht": 8.0}},
            "cyc": {"unit_type": "hydrocyclone", "settings": {"diameter_cm": 25.0, "pressure_kpa": 80.0}},
            "flot": {"unit_type": "flotation", "settings": dict(FLOT)},
            "scav": {"unit_type": "flotation", "settings": dict(FLOT, residence_min=4)},
        },
        connections=[
            {"from": ("FEED", "out"), "to": "mill"},
            {"from": ("mill", "out"), "to": "cyc"},
            {"from": ("cyc", "underflow"), "to": "mill"},
            {"from": ("cyc", "overflow"), "to": "flot"},
            {"from": ("flot", "concentre"), "to": "FINAL"},
            {"from": ("flot", "rejet"), "to": "scav"},
            {"from": ("scav", "concentre"), "to": "flot"},
            {"from": ("scav", "rejet"), "to": "FINAL"},
        ],
    )
    res = solve_iterative(fs, f, grid=DEFAULT_GRID_UM)
    assert res["status"] == "converged"
    finals = [s for _, s in res["finals"]]
    assert sum(s.solids_tph for s in finals) == pytest.approx(f.solids_tph, rel=1e-4)
    assert sum(gold_g(s) for s in finals) == pytest.approx(gold_g(f), rel=1e-4)
    assert sum(element_t(s, "Cu") for s in finals) == pytest.approx(element_t(f, "Cu"), rel=1e-4)
