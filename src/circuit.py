"""
circuit.py
Chaînage d'unités de séparation en série, car une usine enchaîne les opérations : ainsi
le rejet d'une unité alimente la suivante, et l'on collecte tous les concentrés produits.

Le chaînage reste générique, car il ne connaît pas la physique : ainsi une fonction
d'aiguillage appelle la bonne loi selon le type d'unité, et la cascade se contente de
faire circuler les flux.
"""

import copy

from separation import separate
from laws_gravity import gravity_recovery, gravity_cutpoint, gold_gravity_recovery
from laws_magnetic import magnetic_recovery, magnetic_cutpoint
from laws_flotation import flotation_recovery, gold_flotation_recovery
from comminution import grind_stream
from classification import classify_stream

def apply_unit(stream, unit, conc_name="concentre", tail_name="rejet",  prop_lookup=None, assay_func=None,
               cut_override=None):
    """
    Application d'une unite de separation a un flux : conditionnement de la pulpe a la consigne
    de % solides (dilution, ou sechage en voie seche), loi de la voie (qui recoit le % solides
    EFFECTIF), partage du flux, puis repartition de l'eau entre concentre et rejet (Lot 2, B9).
    L'eau ajoutee est notee sur le concentre (water_added_tph).
    cut_override : (d50, ep) impose pour un concentrateur gravimetrique (mode "coupure directe").
    """
    from water import condition_feed, split_water, water_of, TYPICAL_CONC_SOLIDS
    s = unit.settings
    dry = unit.unit_type == "magnetic" and s.get("mode", "").endswith("dry")
    setpoint = s.get("pct_solids", stream.pct_solids_mass)
    stream, added, pct_eff = condition_feed(stream, setpoint, dry=dry)
    eff_unit = copy.copy(unit)
    eff_unit.settings = dict(s, pct_solids=pct_eff)

    if unit.unit_type in ("shaking_table", "spiral", "falcon"):
        d50, ep = cut_override if cut_override else gravity_cutpoint(eff_unit)
        reco, free = gravity_recovery(stream, d50, ep, densities=prop_lookup, detailed=True,
                                      unit_type=unit.unit_type)
        au = gold_gravity_recovery(stream, reco, eff_unit, d50=d50, ep=ep)
        conc, tail = separate(stream, reco, gold_recovery=au, conc_name=conc_name,
                              tail_name=tail_name, assay_func=assay_func, free_recovery=free)

    elif unit.unit_type == "magnetic":
        thr, sharp = magnetic_cutpoint(eff_unit)
        reco, free = magnetic_recovery(stream, thr, sharp, mineral_props=prop_lookup,
                                       pct_solids=pct_eff, mode=s.get("mode", "WHIMS_wet"),
                                       detailed=True)
        conc, tail = separate(stream, reco, conc_name=conc_name, tail_name=tail_name,
                              assay_func=assay_func, free_recovery=free)

    elif unit.unit_type == "flotation":
        reco, bins, free = flotation_recovery(stream, eff_unit, mineral_props=prop_lookup,
                                              detailed=True)
        au_reco, au_bins = gold_flotation_recovery(stream, reco, eff_unit, detailed=True)
        bins.update(au_bins)
        conc, tail = separate(stream, reco, gold_recovery=au_reco, bin_recovery=bins,
                              free_recovery=free, conc_name=conc_name, tail_name=tail_name,
                              assay_func=assay_func)
    else:
        raise ValueError(f"Type d'unité inconnu : {unit.unit_type}")

    conc_target = 100.0 if dry else s.get("conc_pct_solids",
                                           TYPICAL_CONC_SOLIDS.get(unit.unit_type, 40.0))
    split_water(water_of(stream), conc, tail, conc_target)
    conc.water_added_tph = added
    return conc, tail


def run_series(feed, stages, prop_lookup=None, assay_func=None,
               grid=None, apply_p80_func=None):
    """
    Application d'une cascade d'unites en serie, car le rejet de chaque etage alimente le
    suivant : ainsi on collecte un concentre par etage et un unique rejet final.
    stages : liste de tuples (nom_etage, SeparationUnit).
    Un etage de type 'ball_mill' TRANSFORME le flux (broyage) au lieu de le separer : il ne
    produit pas de concentre, il affine le flux qui continue vers l'etage suivant.
    grid, apply_p80_func : requis pour le broyage (reconstruction PSD + liberation).
    Retour : dict avec les concentres par etage, le rejet final, les flux d'entree, et la
    liste des etages de broyage (pour l'affichage).
    """
    concentrates = {}
    stage_feeds = {}
    mill_outputs = {}           # flux de sortie des broyeurs, car ils ne font pas de concentre
    cyclone_outputs = {}
    current = feed
    for stage_name, unit in stages:
        stage_feeds[stage_name] = current
        if unit.unit_type in ("ball_mill", "hydrocyclone"):
            # Meme physique que le moteur graphe (une seule implementation).
            from flowsheet import apply_node
            outs = apply_node(unit.unit_type, unit.settings, current, prop_lookup=prop_lookup,
                              assay_func=assay_func, grid=grid)
            if unit.unit_type == "ball_mill":
                mill_outputs[stage_name] = outs["out"]
                current = outs["out"]
            else:
                over, under = outs["overflow"], outs["underflow"]
                cyclone_outputs[stage_name] = {"overflow": over, "underflow": under}
                if unit.settings.get("continue_flux", "overflow") == "underflow":
                    current = under
                    concentrates[f"{stage_name}_overflow"] = over   # produit de sortie
                else:
                    current = over
                    concentrates[f"{stage_name}_underflow"] = under  # produit de sortie
        else:
            conc, tail = apply_unit(current, unit,
                                    conc_name=f"conc_{stage_name}",
                                    tail_name=f"rejet_{stage_name}",
                                    prop_lookup=prop_lookup, assay_func=assay_func)
            concentrates[stage_name] = conc
            current = tail         # le rejet devient l'alimentation de l'étage suivant
    # Bilan eau (Lot 2, B9) : eau alimentation + ajouts = eau des produits.
    from water import water_of
    unit_outputs = {id(st): st for st in list(concentrates.values()) + list(mill_outputs.values())
                    + [o for d in cyclone_outputs.values() for o in d.values()]
                    if st is not None}   # dedoublonne (un produit de cyclone est aussi un "concentre")
    added = sum(getattr(st, "water_added_tph", 0.0) or 0.0 for st in unit_outputs.values())
    w_out = sum(water_of(c) for c in concentrates.values()) + water_of(current)
    water_balance = {"eau_alimentation_tph": water_of(feed), "eau_ajoutee_tph": added,
                     "eau_produits_tph": w_out, "ecart_tph": water_of(feed) + added - w_out}
    return {"feed": feed, "concentrates": concentrates, "final_tail": current,
            "water_balance": water_balance,
            "stage_feeds": stage_feeds, "mill_outputs": mill_outputs,
            "cyclone_outputs": cyclone_outputs}


def mass_check(result):
    """
    Vérification de la conservation de la masse sur tout le circuit, car un bilan doit
    toujours boucler : ainsi la somme des concentrés + le rejet final doit égaler
    l'alimentation, à l'arrondi près.
    """
    conc_total = sum(c.solids_tph for c in result["concentrates"].values())
    tail = result["final_tail"].solids_tph
    feed = result["feed"].solids_tph
    return conc_total, tail, feed, round(conc_total + tail, 4)


if __name__ == "__main__":
    # Test : une cascade de trois cellules de flottation identiques (rougher), car on veut
    # voir la récupération cumulée monter d'étage en étage et la masse boucler.
    from feed_generator import generate_feed
    from separation import SeparationUnit

    feed = generate_feed("polymetallic_refractory_au", n_samples=1, seed=3)[0]
    print(f"Alimentation : {feed.solids_tph} t/h | Cu = {feed.assays.get('Cu', 0):.2f} %\n")

    # Trois cellules successives, car en pratique on flotte en plusieurs cellules : ainsi
    # chaque cellule récupère une part du Cu restant dans le rejet de la précédente.
    cell = lambda: SeparationUnit("flotation", {"collector_gpt": 100, "pulp_ph": 9.0,
                                                "residence_min": 5, "rotor_speed_rpm": 1200})
    stages = [("cell1", cell()), ("cell2", cell()), ("cell3", cell())]

    result = run_series(feed, stages)

    cu_cumule = 0.0
    for name, conc in result["concentrates"].items():
        cu_g = conc.assays.get("Cu", 0) * conc.solids_tph
        cu_cumule += cu_g
        print(f"  {name}: {conc.solids_tph:5.1f} t/h | Cu={conc.assays.get('Cu', 0):.2f}% "
              f"| Cu cumulé récupéré = {cu_cumule:.2f} g·%")

    conc_total, tail, feed_m, somme = mass_check(result)
    print(f"\nRejet final : {tail:.1f} t/h | Cu={result['final_tail'].assays.get('Cu', 0):.2f}%")
    print(f"Conservation masse : concentrés {conc_total:.1f} + rejet {tail:.1f} "
          f"= {somme:.1f} t/h (alim. {feed_m})")