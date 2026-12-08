"""Tests du d50 de l'hydrocyclone (correlation de Plitt complete, sans normalisation)."""
import csv
import os

import pytest

from classification import (cyclone_cutpoint, mass_from_cv, cv_from_mass, d50_for_density,
                            classify_stream)
from feed_generator import generate_feed, apply_p80

REF = os.path.join(os.path.dirname(os.path.dirname(__file__)), "calibration", "data",
                   "hydrocyclone_plitt_reference.csv")


def test_reproduit_la_reference_plitt():
    """Aux conditions du jeu de reference (CV et densite donnes), le d50 egale la correlation."""
    with open(REF, encoding="utf-8") as f:
        rows = list(csv.DictReader(l for l in f if not l.lstrip().startswith("#")))
    assert len(rows) == 35
    for r in rows:
        rho = float(r["rho_s"])
        d50, _ = cyclone_cutpoint(float(r["diameter_cm"]), float(r["pressure_kpa"]),
                                  pct_solids=mass_from_cv(float(r["CV_pct"]), rho), rho_s=rho)
        assert d50 == pytest.approx(float(r["d50_um"]), rel=0.005)


def test_ordre_de_grandeur_industriel():
    """Un cyclone de 25 cm a 80 kPa et 40-50 % de solides coupe a quelques dizaines de um."""
    for pct in (40.0, 50.0):
        d50, _ = cyclone_cutpoint(25.0, 80.0, pct_solids=pct)
        assert 40.0 < d50 < 70.0


def test_sens_de_variation():
    base, _ = cyclone_cutpoint(25.0, 80.0, pct_solids=45.0)
    assert cyclone_cutpoint(38.0, 80.0, pct_solids=45.0)[0] > base    # plus gros -> plus grossier
    assert cyclone_cutpoint(25.0, 150.0, pct_solids=45.0)[0] < base   # plus de pression -> plus fin
    assert cyclone_cutpoint(25.0, 80.0, pct_solids=55.0)[0] > base    # plus dense -> plus grossier


def test_conversion_masse_volume():
    assert cv_from_mass(mass_from_cv(10.0)) == pytest.approx(10.0)
    assert mass_from_cv(10.0) == pytest.approx(22.75, abs=0.01)


def test_d50_par_densite():
    assert d50_for_density(50.0, 2.65) == pytest.approx(50.0)
    assert d50_for_density(50.0, 7.5) < 0.6 * 50.0      # galene : coupe bien plus fine


def test_classify_utilise_la_densite_de_pulpe_effective():
    f = generate_feed("polymetallic_au_cu_zn_pb", 1, seed=42)[0]
    apply_p80(f, 200)
    # Alimentation plus DILUEE que la consigne : pas d'epaississement possible, le cyclone
    # travaille a 20 % et coupe plus fin qu'a la consigne de 40 %.
    f.pct_solids_mass = 20.0
    over_dilue, _ = classify_stream(f, diameter_cm=25, pressure_kpa=80, pct_solids=40.0)
    # Alimentation plus DENSE que la consigne : diluee jusqu'a 40 %.
    f.pct_solids_mass = 60.0
    over_dense, _ = classify_stream(f, diameter_cm=25, pressure_kpa=80, pct_solids=40.0)
    assert over_dilue.cyclone_d50_um < over_dense.cyclone_d50_um
    assert over_dense.water_added_tph > 0 and over_dilue.water_added_tph == 0
