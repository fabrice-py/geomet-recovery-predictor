"""Tests du Lot 2 de l'audit : population de particules (libres / mixtes), liberation des
produits, modele de cellule, interpolation log du P80, broyeur pilote en puissance, bilan eau."""
import numpy as np
import pytest

import texture as tx

from circuit import run_series, apply_unit
from comminution import grind_stream
from feed_generator import generate_feed, apply_p80
from flowsheet import make_flowsheet, solve_iterative
from laws_flotation import flotation_recovery
from laws_gravity import gravity_recovery, gravity_cutpoint, partition_probability
from liberation_physics import mixed_density, others_density
from mineral_properties import get_densities
from separation import SeparationUnit
from size_classes import DEFAULT_GRID_UM, make_psd_rosin_rammler, p80_from_psd
from water import water_of

FLOT = {"collector_type": "xanthate_SIBX", "collector_gpt": 150, "frother_gpt": 25,
        "pulp_ph": 9.0, "residence_min": 6, "rotor_speed_rpm": 1200}


def iron_feed(lib):
    f = generate_feed("iron_flotation", 1, seed=1)[0]
    apply_p80(f, 150)
    tx.set_uniform_liberation(f, lib)
    return f


# ---------------------------------------------------------------- B3 : populations

def test_gravite_ponderee_par_population():
    """R = L.P(pur) + (1-L).P(mixte avec le reste du minerai), et non P(propriete moyenne)."""
    f = iron_feed(0.6)
    unit = SeparationUnit("shaking_table", {"deck_slope_deg": 3.0})
    d50, ep = gravity_cutpoint(unit)
    reco = gravity_recovery(f, d50, ep)   # sans type d'appareil : pas d'effet de taille
    rho = get_densities()
    others = {m: p for m, p in f.modal.items() if m != "hematite"}
    rho_rest = others_density(others, lambda m: rho[m])
    expected = (0.6 * partition_probability(rho["hematite"], d50, ep)
                + 0.4 * partition_probability(mixed_density(rho["hematite"], rho_rest), d50, ep))
    assert reco["hematite"] == pytest.approx(expected, rel=1e-12)


@pytest.mark.parametrize("unit", [
    SeparationUnit("shaking_table", {"deck_slope_deg": 3.0}),
    SeparationUnit("magnetic", {"mode": "WHIMS_wet"}),
])
def test_mauvaise_liberation_degrade_la_selectivite(unit):
    good, poor = iron_feed(0.95), iron_feed(0.5)
    rg = apply_unit(good, unit)[0]
    rp = apply_unit(poor, unit)[0]
    # Concentre moins riche en fer et plus pollue en silice quand la liberation est mauvaise.
    assert rp.assays["Fe"] < rg.assays["Fe"]


def test_flottation_liberation_degrade_le_metal_valorisable():
    f_good = generate_feed("polymetallic_refractory_au", 1, seed=3)[0]
    f_poor = generate_feed("polymetallic_refractory_au", 1, seed=3)[0]
    tx.set_uniform_liberation(f_good, 0.95)
    tx.set_uniform_liberation(f_poor, 0.5)
    unit = SeparationUnit("flotation", dict(FLOT))
    assert flotation_recovery(f_poor, unit)["chalcopyrite"] < flotation_recovery(f_good, unit)["chalcopyrite"]
    assert flotation_recovery(f_poor, unit)["gangue_silicate"] > flotation_recovery(f_good, unit)["gangue_silicate"]


def test_liberation_des_produits():
    """Le concentre d'un mineral valorisable est mieux libere que l'alimentation, le rejet moins."""
    f = iron_feed(0.7)
    conc, tail = apply_unit(f, SeparationUnit("shaking_table", {"deck_slope_deg": 3.0}))
    assert conc.liberation.degree["hematite"] > 0.7 > tail.liberation.degree["hematite"]
    # Bilan de la part liberee, classe par classe : libre conc + libre rejet = libre alimentation.
    def free_mass(s):
        return (s.solids_tph * s.modal["hematite"] / 100 * tx.mineral_psd(s, "hematite")
                * tx.class_liberation(s, "hematite"))
    np.testing.assert_allclose(free_mass(conc) + free_mass(tail), free_mass(f), rtol=1e-9, atol=1e-12)


# ---------------------------------------------------------------- B6 : modele de cellule

def test_banc_continu_moins_efficace_que_batch():
    f = generate_feed("polymetallic_refractory_au", 1, seed=3)[0]
    batch = flotation_recovery(f, SeparationUnit("flotation", dict(FLOT)))["chalcopyrite"]
    cont4 = flotation_recovery(f, SeparationUnit("flotation", dict(FLOT, cell_model="continu", n_cells=4)))["chalcopyrite"]
    cont20 = flotation_recovery(f, SeparationUnit("flotation", dict(FLOT, cell_model="continu", n_cells=20)))["chalcopyrite"]
    assert cont4 < cont20 < batch


def test_banc_continu_en_serie_coherent():
    """3 bancs de 4 cellules x 5 min = 1 banc de 12 cellules x 15 min (meme temps par cellule)."""
    f = generate_feed("polymetallic_refractory_au", 1, seed=3)[0]
    f.pct_solids_mass = 32.0
    bank = lambda n, t: SeparationUnit("flotation", {"collector_gpt": 100, "residence_min": t,
                                                     "cell_model": "continu", "n_cells": n})
    r3 = run_series(f, [(f"b{i}", bank(4, 5)) for i in range(3)])
    r1 = run_series(f, [("b", bank(12, 15))])
    cu3 = sum(c.assays["Cu"] * c.solids_tph for c in r3["concentrates"].values())
    cu1 = r1["concentrates"]["b"].assays["Cu"] * r1["concentrates"]["b"].solids_tph
    assert cu3 == pytest.approx(cu1, rel=0.01)


# ---------------------------------------------------------------- B10 : P80

def test_p80_interpolation_log_precise():
    for p80 in (40, 75, 120, 200, 500, 1500):
        psd = make_psd_rosin_rammler(DEFAULT_GRID_UM, p80)
        assert p80_from_psd(DEFAULT_GRID_UM, psd) == pytest.approx(p80, rel=0.02)


# ---------------------------------------------------------------- B5 : puissance

def test_puissance_equivaut_a_energie_en_circuit_ouvert():
    def p80(**kw):
        g = generate_feed("iron_flotation", 1, seed=1)[0]
        apply_p80(g, 1000)
        grind_stream(g, 13, 10, **kw)
        return g.p80_um, g.specific_energy_kwht
    p_e, e_e = p80()
    p_p, e_p = p80(energy_mode="puissance", power_kw=1000.0)   # 1000 kW / 100 t/h = 10 kWh/t
    assert e_p == pytest.approx(10.0) and p_p == pytest.approx(p_e)


def test_puissance_diluee_par_la_charge_circulante():
    f = generate_feed("iron_flotation", 1, seed=1)[0]
    apply_p80(f, 1500)
    f.pct_solids_mass = 96.0

    def loop(mode):
        mill = {"work_index": 13.0, "energy_kwht": 10.0, "energy_mode": mode, "power_kw": 1000.0}
        fs = make_flowsheet(
            nodes={"mill": {"unit_type": "ball_mill", "settings": mill},
                   "cyc": {"unit_type": "hydrocyclone", "settings": {"diameter_cm": 25.0, "pressure_kpa": 80.0}}},
            connections=[{"from": ("FEED", "out"), "to": "mill"}, {"from": ("mill", "out"), "to": "cyc"},
                         {"from": ("cyc", "underflow"), "to": "mill"}, {"from": ("cyc", "overflow"), "to": "FINAL"}])
        res = solve_iterative(fs, f)
        assert res["status"] == "converged"
        return res["node_outputs"]["mill"]["out"].specific_energy_kwht, res["finals"][0][1].p80_um
    e_energy, p80_energy = loop("energie_specifique")
    e_power, p80_power = loop("puissance")
    assert e_energy == pytest.approx(10.0)
    assert e_power < 10.0             # 1000 kW repartis sur alimentation fraiche + charge circulante
    assert p80_power > p80_energy     # donc un produit plus grossier qu'en energie "gratuite"


# ---------------------------------------------------------------- B9 : bilan eau

def test_bilan_eau_serie():
    f = generate_feed("polymetallic_au_cu_zn_pb", 1, seed=42)[0]
    apply_p80(f, 900)
    f.pct_solids_mass = 96.0
    stages = [("mill", SeparationUnit("ball_mill", {"energy_kwht": 12.0})),
              ("flot", SeparationUnit("flotation", dict(FLOT))),
              ("mag", SeparationUnit("magnetic", {"mode": "LIMS_dry"})),
              ("table", SeparationUnit("shaking_table", {}))]
    r = run_series(f, stages)
    wb = r["water_balance"]
    assert wb["ecart_tph"] == pytest.approx(0.0, abs=1e-6)
    assert r["concentrates"]["flot"].pct_solids_mass == pytest.approx(30.0)
    assert r["concentrates"]["mag"].pct_solids_mass == pytest.approx(100.0)   # voie seche


def test_bilan_eau_boucle_et_sousverse():
    f = generate_feed("polymetallic_au_cu_zn_pb", 1, seed=42)[0]
    apply_p80(f, 1200)
    f.pct_solids_mass = 96.0
    fs = make_flowsheet(
        nodes={"mill": {"unit_type": "ball_mill", "settings": {"energy_kwht": 8.0}},
               "cyc": {"unit_type": "hydrocyclone", "settings": {"diameter_cm": 25.0, "pressure_kpa": 80.0}},
               "flot": {"unit_type": "flotation", "settings": dict(FLOT)}},
        connections=[{"from": ("FEED", "out"), "to": "mill"}, {"from": ("mill", "out"), "to": "cyc"},
                     {"from": ("cyc", "underflow"), "to": "mill"}, {"from": ("cyc", "overflow"), "to": "flot"},
                     {"from": ("flot", "concentre"), "to": "FINAL"}, {"from": ("flot", "rejet"), "to": "FINAL"}])
    res = solve_iterative(fs, f)
    assert res["status"] == "converged"
    assert res["water_balance"]["ecart_tph"] == pytest.approx(0.0, abs=1e-3)
    under = res["node_outputs"]["cyc"]["underflow"]
    assert under.pct_solids_mass == pytest.approx(70.0, abs=1e-6)


def test_appareil_ne_peut_pas_epaissir():
    """Une alimentation plus diluee que la consigne n'est pas epaissie : l'eau se conserve."""
    f = generate_feed("polymetallic_refractory_au", 1, seed=3)[0]
    f.pct_solids_mass = 20.0
    conc, tail = apply_unit(f, SeparationUnit("flotation", dict(FLOT, pct_solids=32.0)))
    assert conc.water_added_tph == pytest.approx(0.0)
    assert water_of(conc) + water_of(tail) == pytest.approx(water_of(f), rel=1e-9)
