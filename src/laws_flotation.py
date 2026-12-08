"""
laws_flotation.py
Loi de flottation par cinétique de premier ordre, car la flottation dépend du temps
contrairement aux autres voies : ainsi chaque minéral récupère selon
R = Rmax * (1 - exp(-k * t)), où sa flottabilité native fixe Rmax et k de référence,
que les réglages (collecteur, moussant, rotor) viennent ensuite moduler.

Modèle cinétique (macroscopique), car il accueille tous les réglages de conduite sans
exiger les données microscopiques de collision bulle-particule (extension Option B).
Ce fichier traite la flottation DIRECTE au xanthate (5a) ; pH et flottation inverse
viendront au 5b.
"""

import math

import numpy as np

from mineral_properties import MINERAL_PROPERTIES
from liberation_physics import effective_floatability_assoc

def kinetic_recovery(rmax, k, t):
    """
    Récupération cinétique de premier ordre, car la flottation progresse dans le temps
    vers un plateau : ainsi la récupération croît puis sature à Rmax.
    """
    return rmax * (1.0 - math.exp(-k * t))


# --- Etat de flottabilite (Lot 1, A6) -------------------------------------------------------
# La loi R = Rmax (1 - exp(-k t)) dit qu'une fraction Rmax du mineral flotte (constante k) et que
# le reste (1 - Rmax) ne flotte pas DANS CES CONDITIONS. Appliquer a nouveau Rmax au rejet d'une
# cellule re-flottait la part deja refusee : 3 cellules de 5 min recuperaient bien plus qu'une
# cellule de 15 min. On represente donc chaque mineral par une distribution de sa masse sur des
# classes de "qualite de flottation" q (0-1) ; des conditions de Rmax donne font flotter les
# particules de q >= 1 - Rmax. Le rejet garde la memoire de ce qui a ete refuse, et des
# conditions plus favorables (activation, plus de collecteur) remontent le seuil normalement.
N_FLOT_BINS = 200
_EDGES = np.linspace(0.0, 1.0, N_FLOT_BINS + 1)
FREE_GOLD_KEY = "_Au_free"   # etat de flottabilite de l'or libre (natif + gangue liberee)


def uniform_bins():
    return np.full(N_FLOT_BINS, 1.0 / N_FLOT_BINS)


def floatable_overlap(rmax):
    """Part de chaque classe de qualite qui est flottable sous des conditions de Rmax donne."""
    thr = 1.0 - rmax
    return np.clip((_EDGES[1:] - thr) * N_FLOT_BINS, 0.0, 1.0)


def bin_flotation(bins, rmax, k, t, entrainment=0.0, reverse=False):
    """Recuperation au concentre par classe et totale, pour une population donnee.
    Retour : (recuperation totale, recuperation par classe)."""
    bins = uniform_bins() if bins is None else np.asarray(bins, dtype=float)
    f = floatable_overlap(rmax) * (1.0 - math.exp(-k * t))
    if not reverse and entrainment > 0:
        f = f + entrainment * (1.0 - f)
    rec_bins = (1.0 - f) if reverse else f
    return float(np.dot(bins, rec_bins)), rec_bins


def rotor_bell_factor(rpm, rpm_opt=1200.0, width=350.0):
    """
    Facteur cloche de l'agitation du rotor sur k, car il existe un optimum d'agitation :
    ainsi trop peu de rotation limite les collisions bulle-particule et trop de rotation
    détache les particules et fait coalescer les bulles, k chutant des deux côtés.
    """
    return math.exp(-((rpm - rpm_opt) ** 2) / (2 * width ** 2))

def solids_effect_flotation(pct_solids, optimum=32.0):
    """Effet du % solides sur la flottation (phenomenologique, leger), car la densite de pulpe
    conditionne la cinetique et la selectivite :
    - trop dilue (< optimum) : moins de collisions bulle-particule -> k reduit (facteur < 1).
    - trop dense (> optimum) : mousse chargee -> entrainement de gangue (recuperation parasite).
    Retour : (k_factor, entrainment). k_factor module la cinetique ; entrainment ajoute une
    recuperation parasite aux mineraux peu flottables."""
    ecart = pct_solids - optimum
    if ecart < 0:
        k_factor = max(0.6, 1.0 + 0.0075 * ecart)   # dilue -> k baisse doucement
        entrainment = 0.0
    else:
        k_factor = 1.0
        entrainment = min(0.15, 0.0035 * ecart)      # dense -> entrainement leger
    return k_factor, entrainment

def effective_floatability(mineral, unit_settings, mineral_props=None):
    """
    Flottabilité effective d'un minéral selon le collecteur et les modificateurs, car la
    sélectivité d'un circuit différentiel se pilote minéral par minéral : ainsi tout
    minéral listé comme déprimé est écrasé et tout minéral listé comme activé est rendu
    fortement flottable, quel qu'il soit (sphalérite, galène, pyrite...).
    """
    collector = unit_settings["collector_type"]

    # Flottation inverse : seule la gangue silicatée flotte.
    if collector == "amine_inverse":
        return 0.85 if mineral in ("quartz", "gangue_silicate") else 0.05

    # Dépression / activation génériques, car elles priment sur la flottabilité native :
    # ainsi on interroge les listes fournies par l'étage plutôt qu'un minéral en dur.
    if mineral in unit_settings.get("depressed_minerals", []):
        return 0.05                          # déprimé : reste au fond
    if mineral in unit_settings.get("activated_minerals", []):
        return 0.90                          # activé : flotte comme un bon sulfure

    # Flottabilite custom si fournie, sinon la base, car l'utilisateur peut definir des
    # mineraux hors base : ainsi on lit sa valeur en priorite.
    if mineral_props is not None and mineral in mineral_props:
        return mineral_props[mineral]["floatability"]
    return MINERAL_PROPERTIES[mineral]["floatability"]


def ph_pyrite_factor(ph):
    """
    Facteur de dépression de la pyrite selon le pH, car la pyrite est déprimée en milieu
    alcalin : ainsi son Rmax reste plein à pH neutre et chute fortement vers pH 12.
    """
    return max(0.1, min(1.0, 1.0 - (ph - 8.0) / 4.0))


def flotation_kinetic_params(stream, unit, mineral_props=None):
    """Parametres cinetiques (rmax, k) par mineral et entrainement, car la recuperation, la
    courbe cinetique et le suivi de l'etat de flottabilite doivent partager EXACTEMENT la meme
    loi : ainsi on la calcule a un seul endroit.
    Retour : ({mineral: (rmax, k)}, entrainment, reverse)."""
    s = unit.settings
    collector = s["collector_type"]
    reverse = (collector == "amine_inverse")
    dose_factor = 1.0 - math.exp(-s["collector_gpt"] / 80.0)
    bell = rotor_bell_factor(s["rotor_speed_rpm"])
    rmax_bonus = 0.10 * (1.0 - math.exp(-s["frother_gpt"] / 25.0))
    ph = s["pulp_ph"]
    k_solids, entrainment = solids_effect_flotation(s.get("pct_solids", 32.0))

    floatab_table = {mm: effective_floatability(mm, s, mineral_props=mineral_props)
                     for mm in stream.modal}
    associations = getattr(stream.liberation, "associations", None)
    depressed = s.get("depressed_minerals", [])
    activated = s.get("activated_minerals", [])

    params = {}
    for m in stream.modal:
        floatab = floatab_table[m]
        # Associations (chemin 2) : seule la flottabilite native est modulee par la liberation,
        # car depression/activation sont des choix chimiques qui priment.
        if m not in depressed and m not in activated:
            lib = stream.liberation.degree.get(m, 1.0)
            f_assoc = effective_floatability_assoc(m, floatab, lib, associations, floatab_table)
            if f_assoc is not None:
                floatab = f_assoc
        rmax = min(0.98, 0.02 + 0.95 * (floatab ** 2) + rmax_bonus)
        k = (0.15 + 1.60 * floatab) * dose_factor * bell * k_solids
        # Depression de la pyrite en milieu alcalin (flottation directe uniquement).
        if m == "pyrite_co" and not reverse:
            rmax *= ph_pyrite_factor(ph)
        params[m] = (rmax, k)
    return params, entrainment, reverse


def flotation_recovery(stream, unit, mineral_props=None, t=None, detailed=False):
    """
    Recuperation par mineral en flottation : flottabilite effective -> (rmax, k) -> cinetique
    du premier ordre appliquee a l'ETAT DE FLOTTABILITE du flux (une cellule ne re-flotte pas
    ce qu'une cellule identique a deja refuse), plus entrainement mecanique (pulpe dense,
    flottation directe). En flottation inverse la mousse est le rejet.
    t : temps de sejour (min), par defaut celui de l'unite (sert a la courbe cinetique).
    detailed=True renvoie aussi la recuperation par classe de flottabilite (pour separate()).
    """
    if t is None:
        t = unit.settings["residence_min"]
    params, entrainment, reverse = flotation_kinetic_params(stream, unit, mineral_props)
    bins_state = stream.flot_bins or {}
    recovery, bin_rec = {}, {}
    for m, (rmax, k) in params.items():
        rec, rb = bin_flotation(bins_state.get(m), rmax, k, t, entrainment, reverse)
        recovery[m] = rec
        bin_rec[m] = rb
    return (recovery, bin_rec) if detailed else recovery


def gold_flotation_recovery(stream, mineral_recovery, unit, t=None, detailed=False):
    """
    Recuperation de l'or au concentre en flottation, par mode : l'or des sulfures suit ses
    hotes, l'or libre (natif + gangue liberee) a sa flottabilite propre passee dans la meme
    cinetique et le meme suivi d'etat que les mineraux, l'or de gangue enferme suit la gangue
    (gere par gold.component_rates). En flottation inverse (fer), l'or n'est pas traite.
    """
    empty = ({}, {}) if detailed else {}
    if unit.settings["collector_type"] == "amine_inverse":
        return empty
    total_au = stream.assays.get("Au_gt", None)
    if total_au is None or total_au <= 1e-9:
        return empty

    # 1) Or des sulfures : suit ses hotes (moyenne ponderee par leur masse).
    hosts = ["arsenopyrite", "pyrite_co"]
    host_mass = {h: stream.modal.get(h, 0.0) for h in hosts}
    total_host = sum(host_mass.values())
    host_recovery = (sum(mineral_recovery.get(h, 0.0) * host_mass[h] for h in hosts)
                     / total_host) if total_host > 1e-9 else 0.0

    # 2) Or libre : flottabilite propre (0.85, a calibrer), meme cinetique que les mineraux.
    s = unit.settings
    if t is None:
        t = s["residence_min"]
    dose_factor = 1.0 - math.exp(-s["collector_gpt"] / 80.0)
    bell = rotor_bell_factor(s["rotor_speed_rpm"])
    rmax_bonus = 0.10 * (1.0 - math.exp(-s["frother_gpt"] / 25.0))
    k_solids, _ = solids_effect_flotation(s.get("pct_solids", 32.0))
    native_floatab = 0.85
    rmax_nat = min(0.98, 0.02 + 0.95 * (native_floatab ** 2) + rmax_bonus)
    k_nat = (0.15 + 1.60 * native_floatab) * dose_factor * bell * k_solids
    bins = (stream.flot_bins or {}).get(FREE_GOLD_KEY)
    free_rec, free_bins = bin_flotation(bins, rmax_nat, k_nat, t)

    rates = {"sulfide": host_recovery, "native": free_rec, "gangue": free_rec}
    return (rates, {FREE_GOLD_KEY: free_bins}) if detailed else rates


if __name__ == "__main__":
    # Test : flottation directe d'un minerai polymétallique, car on veut voir les
    # sulfures (chalcopyrite en tête) monter dans la mousse et la gangue rester au rejet.
    from feed_generator import generate_feed
    from separation import separate, SeparationUnit

    flux = generate_feed("polymetallic_refractory_au", n_samples=1, seed=3)[0]
    print("Alimentation (minéralogie) :")
    for m, p in sorted(flux.modal.items(), key=lambda kv: kv[1], reverse=True):
        print(f"  {m:16s} {p:5.1f} %   (flottabilité {MINERAL_PROPERTIES[m]['floatability']})")

    unit = SeparationUnit("flotation", {"collector_gpt": 100, "residence_min": 8,
                                        "rotor_speed_rpm": 1200})
    reco = flotation_recovery(flux, unit)
    print("\nRécupération par minéral (flottation directe) :")
    for m, r in sorted(reco.items(), key=lambda kv: kv[1], reverse=True):
        print(f"  {m:16s} {r*100:5.1f} %")

    conc, rejet = separate(flux, reco)
    print(f"\nCu alimentation : {flux.assays.get('Cu', 0):.2f} %")
    print(f"Cu concentré    : {conc.assays.get('Cu', 0):.2f} %   (masse {conc.solids_tph:.1f} t/h)")
    print(f"Cu rejet        : {rejet.assays.get('Cu', 0):.2f} %")