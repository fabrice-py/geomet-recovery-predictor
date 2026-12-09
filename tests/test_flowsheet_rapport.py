"""Tests du flowsheet du rapport PDF : les chiffres portes sur le schema (charge circulante,
puissance des broyeurs, tableau des flux) doivent etre coherents avec le circuit resolu, et la
generation du PDF ne doit pas casser, en francais comme en anglais."""
import json

import pytest
from feed_generator import generate_feed, apply_p80
from flowsheet import run_series_as_graph
from flowsheet_diagram import (collect_flowsheet_data, series_flowsheet_data,
                               draw_flowsheet_png, final_tail_stream, FINAL_SINK)
from separation import SeparationUnit
from circuit import apply_unit
from size_classes import DEFAULT_GRID_UM

GRID = DEFAULT_GRID_UM


def _feed(p80=1500):
    f = generate_feed("polymetallic_au_cu_zn_pb", 1, seed=42, feed_tph=100.0, grid=GRID)[0]
    apply_p80(f, p80, grid=GRID)
    return f


@pytest.fixture(scope="module")
def circuit_ferme():
    """Broyeur en circuit ferme avec cyclone (souverse -> broyeur), puis deux flottations."""
    feed = _feed()
    stages = [
        {"name": "S1", "unit_type": "ball_mill", "settings": {"energy_kwht": 12}},
        {"name": "S2", "unit_type": "hydrocyclone",
         "settings": {"diameter_cm": 25, "pressure_kpa": 90}},
        {"name": "S3", "unit_type": "flotation", "metal": "Cu", "settings": {}},
        {"name": "S4", "unit_type": "flotation", "metal": "Zn", "settings": {}},
    ]
    returns = [{"from_stage": "S2", "from_output": "underflow", "to_stage": "S1"}]
    r = run_series_as_graph(feed, stages, grid=GRID, apply_p80_func=apply_p80, returns=returns)
    data = collect_flowsheet_data(stages, r["flowsheet"]["connections"], r["node_outputs"],
                                  r["stage_feeds"], feed, circulating=r["circulating"])
    return feed, r, data


def test_donnees_serialisables(circuit_ferme):
    """Le flowsheet est stocke en session et dans le rapport : il doit etre du JSON pur."""
    _, _, data = circuit_ferme
    json.dumps(data)


def test_un_flux_par_connexion(circuit_ferme):
    _, r, data = circuit_ferme
    assert len(data["streams"]) == len(r["flowsheet"]["connections"])
    assert [s["num"] for s in data["streams"]] == list(range(1, len(data["streams"]) + 1))
    assert data["streams"][0]["src"] == "FEED"


def test_charge_circulante(circuit_ferme):
    """La souverse renvoyee au broyeur est marquee recirculation, avec CC = debit / alim. fraiche."""
    feed, r, data = circuit_ferme
    rec = [s for s in data["streams"] if s["recycle"]]
    assert len(rec) == 1
    s = rec[0]
    assert (s["src"], s["src_out"], s["dst"]) == ("S2", "underflow", "S1")
    under = r["node_outputs"]["S2"]["underflow"].solids_tph
    assert s["tph"] == pytest.approx(under, abs=0.01)
    assert s["cl_pct"] == pytest.approx(100.0 * under / feed.solids_tph, abs=0.1)
    assert data["circulating"]["status"] == r["circulating"]["status"]


def test_puissance_broyeur(circuit_ferme):
    """Puissance absorbee = energie specifique x debit reel (alimentation fraiche + recirculation)."""
    _, r, data = circuit_ferme
    mill = data["nodes"][0]["metrics"]
    debit_reel = r["stage_feeds"]["S1"].solids_tph
    assert mill["feed_tph"] == pytest.approx(debit_reel, abs=0.01)
    assert debit_reel > 100.0   # la recirculation s'ajoute a l'alimentation fraiche
    assert mill["power_kw"] == pytest.approx(mill["energy_kwht"] * debit_reel, abs=1.0)


def test_bilan_des_sorties_finales(circuit_ferme):
    """La somme des flux sortant du circuit egale l'alimentation fraiche."""
    feed, _, data = circuit_ferme
    sortie = sum(s["tph"] for s in data["streams"] if s["dst"] == FINAL_SINK)
    assert sortie == pytest.approx(feed.solids_tph, rel=1e-3)


def test_rejet_final_identifie(circuit_ferme):
    _, _, data = circuit_ferme
    num = final_tail_stream(data)
    s = next(x for x in data["streams"] if x["num"] == num)
    assert (s["src"], s["src_out"], s["dst"]) == ("S4", "rejet", FINAL_SINK)


def test_serie_simple():
    """Separateur seul : alimentation -> appareil -> concentre (bas) + rejet final (droite)."""
    feed = _feed()
    conc, rej = apply_unit(feed, SeparationUnit("spiral", {}))
    data = series_flowsheet_data(
        feed, [{"name": "S1", "unit_type": "spiral", "settings": {}, "metal": "Au"}],
        {"S1": {"concentre": conc, "rejet": rej}}, {"S1": feed})
    assert len(data["streams"]) == 3
    assert not any(s["recycle"] for s in data["streams"])
    m = data["nodes"][0]["metrics"]
    assert m["mass_pull_pct"] == pytest.approx(100.0 * conc.solids_tph / feed.solids_tph, abs=0.01)
    assert data["circulating"] is None


@pytest.mark.parametrize("lang", ["fr", "en"])
def test_dessin_et_pdf(circuit_ferme, lang):
    from reporting import generer_rapport
    _, _, data = circuit_ferme
    buf, ratio = draw_flowsheet_png(data, lang)
    assert buf.getvalue()[:8] == b"\x89PNG\r\n\x1a\n"
    assert 0.1 < ratio < 1.5
    donnees = {"lang": lang, "minerai": "-", "metal_suivi": "Cu", "f80_um": 1500,
               "mode": "multi", "etages": [], "flowsheet": data}
    pdf = generer_rapport(donnees, lang)
    assert pdf[:4] == b"%PDF"


def test_rapport_sans_flowsheet():
    """Un rapport sans flowsheet (anciennes donnees) se genere toujours."""
    from reporting import generer_rapport
    pdf = generer_rapport({"lang": "fr", "minerai": "-", "metal_suivi": "Cu", "f80_um": 100,
                           "mode": "simple", "etages": []}, "fr")
    assert pdf[:4] == b"%PDF"
