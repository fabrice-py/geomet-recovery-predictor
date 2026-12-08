"""
Bilan eau des flux (Lot 2, B9), car une usine est un circuit de PULPE : l'eau entre avec
l'alimentation, est ajoutee aux points de dilution (puisard de cyclone, broyeur, cellules),
retiree par sechage en voie seche, et se repartit entre les produits de chaque appareil.

Conventions :
- l'eau d'un flux est portee par son % solides massique (pct_solids_mass) ; water_tph est tenu
  a jour en parallele ;
- conditionner une alimentation a une consigne de % solides ne peut qu'AJOUTER de l'eau : un
  flux plus dilue que la consigne reste tel quel (pas d'epaississeur implicite) et l'appareil
  travaille alors a la densite reelle, que les lois de reponse recoivent ;
- l'eau ajoutee (ou retiree, valeur negative) par un appareil est notee sur son premier produit
  (attribut water_added_tph), ce qui permet de boucler le bilan eau d'un circuit :
  eau alimentation + somme des ajouts = eau des produits finaux.
"""
import copy

# % solides typiques du CONCENTRE de chaque separateur (valeurs indicatives de la litterature,
# reglables par l'utilisateur via conc_pct_solids) ; le rejet prend le reste de l'eau.
TYPICAL_CONC_SOLIDS = {
    "flotation": 30.0,       # mousse
    "shaking_table": 40.0,
    "spiral": 45.0,
    "falcon": 50.0,
    "magnetic": 55.0,
}
TYPICAL_UNDERFLOW_SOLIDS = 70.0   # sousverse de cyclone (65-75 % typique)


def water_of(stream):
    """Debit d'eau (t/h) d'un flux, deduit de son % solides."""
    if stream is None or stream.solids_tph <= 0:
        return getattr(stream, "water_tph", 0.0) if stream is not None else 0.0
    pct = stream.pct_solids_mass
    if pct >= 100.0:
        return 0.0
    if pct <= 0.0:
        return stream.water_tph
    return stream.solids_tph * (100.0 / pct - 1.0)


def set_water(stream, water_tph):
    """Fixe l'eau d'un flux (et son % solides en consequence)."""
    water_tph = max(0.0, water_tph)
    stream.water_tph = water_tph
    total = stream.solids_tph + water_tph
    stream.pct_solids_mass = 100.0 * stream.solids_tph / total if total > 1e-12 else 100.0
    return stream


def condition_feed(stream, setpoint_pct, dry=False):
    """Dilue un flux jusqu'a la consigne de % solides (ou le seche en voie seche).
    Retour : (copie conditionnee, eau ajoutee en t/h (negative si sechage), % solides effectif)."""
    out = copy.deepcopy(stream)
    w_in = water_of(stream)
    if dry:
        set_water(out, 0.0)
        return out, -w_in, 100.0
    target = stream.solids_tph * (100.0 / setpoint_pct - 1.0) if setpoint_pct < 100 else 0.0
    added = max(0.0, target - w_in)
    set_water(out, w_in + added)
    return out, added, out.pct_solids_mass


def split_water(feed_water, first, second, first_target_pct):
    """Repartit l'eau d'alimentation entre deux produits : le premier recoit l'eau
    correspondant a son % solides cible (plafonnee a l'eau disponible), le second le reste."""
    w_first = first.solids_tph * (100.0 / first_target_pct - 1.0) if first_target_pct < 100 else 0.0
    w_first = min(w_first, feed_water)
    set_water(first, w_first)
    set_water(second, feed_water - w_first)
    return first, second
