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
from functools import lru_cache

import numpy as np

from mineral_properties import MINERAL_PROPERTIES
from liberation_physics import (mixed_floatability, mixed_density, locked_partners,
                                others_density)
import texture as tx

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
LOCKED_SUFFIX = "|mixte"     # etat de flottabilite de la part non liberee d'un mineral


def uniform_bins():
    return np.full(N_FLOT_BINS, 1.0 / N_FLOT_BINS)


def floatable_overlap(rmax):
    """Part de chaque classe de qualite qui est flottable sous des conditions de Rmax donne."""
    thr = 1.0 - rmax
    return np.clip((_EDGES[1:] - thr) * N_FLOT_BINS, 0.0, 1.0)


def bin_flotation(bins, population, t, entrainment=0.0, reverse=False,
                  cell_model="batch", n_cells=1, n_cls=1):
    """Recuperation au concentre par classe granulometrique et par etat de flottabilite.
    population : liste de (poids, rmax, k) ; k peut etre un tableau par classe (effet de taille).
    entrainment : scalaire ou tableau par classe. bins : (classes x etats) ou None (frais).
    Retour : (recuperation par classe, recuperation par classe et par etat)."""
    if bins is None:
        bins = np.full((n_cls, N_FLOT_BINS), 1.0 / N_FLOT_BINS)
    bins = np.asarray(bins, dtype=float)
    if bins.ndim == 1:
        bins = np.tile(bins, (n_cls, 1))
    f = np.zeros((bins.shape[0], N_FLOT_BINS))
    for w, rmax, k in population:
        kf = np.atleast_1d(np.asarray(kinetic_factor(np.asarray(k, dtype=float), t, cell_model,
                                                     n_cells), dtype=float))
        f = f + w * kf[:, None] * floatable_overlap(rmax)[None, :]
    e = np.atleast_1d(np.asarray(entrainment, dtype=float))[:, None]
    if not reverse:
        f = f + e * (1.0 - f)
    rec_bins = (1.0 - f) if reverse else f
    return (bins * rec_bins).sum(axis=1), rec_bins


# --- Effet de la taille sur la flottation (Lot 3, B1) ---------------------------------------
# Courbe en cloche classique : les fines (< ~10 um) collisionnent mal avec les bulles, les
# grossieres se detachent (limite d'autant plus basse que la particule est dense). Valeurs
# types, a caler sur essais par classe.
FLOT_FINE_UM = 8.0           # taille de demi-efficacite cote fines
FLOT_COARSE_REF_UM = 150.0   # limite grossiere pour une densite de reference ~4
ENTRAINMENT_SIZE_UM = 40.0   # l'entrainement mecanique decroit avec la taille


def coarse_limit(density):
    return FLOT_COARSE_REF_UM * math.sqrt(3.0 / max(density - 1.0, 0.3))


def size_factor(sizes, density):
    """Facteur multiplicatif de k par classe, normalise a 1 a la taille optimale."""
    sizes = np.asarray(sizes, dtype=float)
    xc = coarse_limit(density)

    return (sizes / (sizes + FLOT_FINE_UM) / (1.0 + (sizes / xc) ** 3)) / _size_factor_ref(round(xc, 6))


@lru_cache(maxsize=256)
def _size_factor_ref(xc):
    x = np.geomspace(1.0, 5000.0, 400)
    return float((x / (x + FLOT_FINE_UM) / (1.0 + (x / xc) ** 3)).max())


def entrainment_by_size(entrainment, sizes):
    sizes = np.asarray(sizes, dtype=float)
    return np.minimum(0.3, entrainment * 2.0 * np.exp(-sizes / ENTRAINMENT_SIZE_UM))


def kinetic_factor(k, t, cell_model="batch", n_cells=1):
    """Fraction de la part flottable recuperee en un temps t (Lot 2, B6) :
    - batch (essai de laboratoire, ecoulement piston) : 1 - exp(-k t) ;
    - continu (banc industriel de N cellules en melange parfait, temps total t, t/N par
      cellule) : 1 - (1 + k t / N)^-N."""
    if cell_model == "continu":
        n = max(1, int(round(n_cells)))
        return 1.0 - (1.0 + k * t / n) ** (-n)
    return 1.0 - np.exp(-k * t)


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


def _rmax_k(floatab, dose_factor, bell, rmax_bonus, k_solids):
    rmax = min(0.98, 0.02 + 0.95 * (floatab ** 2) + rmax_bonus)
    k = (0.15 + 1.60 * floatab) * dose_factor * bell * k_solids
    return rmax, k


def flotation_kinetic_params(stream, unit, mineral_props=None):
    """Population cinetique par mineral et entrainement, car la recuperation, la courbe
    cinetique et le suivi de l'etat de flottabilite doivent partager EXACTEMENT la meme loi.
    Population (Lot 2, B3) : la part liberee flotte avec la flottabilite du mineral pur, la part
    non liberee forme des particules mixtes (modele C, biaise vers le plus flottable) avec ses
    associes MEB ou, a defaut, avec le reste du minerai. Depression/activation s'appliquent a la
    flottabilite de chaque mineral, si bien qu'un mineral deprime accole a un sulfure flottable
    peut etre entraine au concentre par son associe.
    Retour : ({mineral: [(poids, rmax, k), ...]}, entrainment, reverse)."""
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

    sizes = tx.stream_sizes(stream)

    def dens(x):
        if mineral_props is not None and x in mineral_props:
            return float(mineral_props[x].get("density", 2.65))
        return float(MINERAL_PROPERTIES.get(x, {}).get("density", 2.65))

    params = {}
    for m in stream.modal:
        f_pur = floatab_table[m]
        L = tx.class_liberation(stream, m)
        partners = locked_partners(m, associations, stream.modal,
                                   lambda x: floatab_table.get(x, 0.05))
        partners_rho = locked_partners(m, associations, stream.modal, dens,
                                       mean_func=others_density)
        if not partners:
            L = np.ones(len(sizes))

        def term(floatab, rho):
            rmax, k = _rmax_k(floatab, dose_factor, bell, rmax_bonus, k_solids)
            # Depression de la pyrite en milieu alcalin (flottation directe uniquement).
            if m == "pyrite_co" and not reverse:
                rmax *= ph_pyrite_factor(ph)
            return rmax, k * size_factor(sizes, rho)
        free = [(1.0,) + term(f_pur, dens(m))]
        locked = [(fr,) + term(mixed_floatability(f_pur, f_b), mixed_density(dens(m), rb))
                  for (fr, f_b), (_, rb) in zip(partners, partners_rho)]
        params[m] = (L, free, locked)
    return params, entrainment_by_size(entrainment, sizes), reverse


def flotation_recovery(stream, unit, mineral_props=None, t=None, detailed=False):
    """
    Recuperation par mineral en flottation : population de particules -> (rmax, k) -> cinetique
    du premier ordre (batch ou banc continu de N cellules) appliquee a l'ETAT DE FLOTTABILITE du
    flux (une cellule ne re-flotte pas ce qu'une cellule identique a deja refuse), plus
    entrainement mecanique (pulpe dense, flottation directe). En flottation inverse la mousse
    est le rejet.
    t : temps de sejour (min), par defaut celui de l'unite (sert a la courbe cinetique).
    detailed=True renvoie (recuperation, recuperation par classe d'etat, recuperation de la
    part liberee), pour que separate() mette a jour l'etat et la liberation des produits.
    """
    s = unit.settings
    if t is None:
        t = s["residence_min"]
    cell_model, n_cells = s.get("cell_model", "batch"), s.get("n_cells", 1)
    params, entrainment, reverse = flotation_kinetic_params(stream, unit, mineral_props)
    bins_state = stream.flot_bins or {}
    nc = tx.n_classes(stream)
    recovery, free_recovery, bin_rec = {}, {}, {}
    for m, (L, free, locked) in params.items():
        # Chaque population (libre / mixte) a son propre etat de flottabilite PAR CLASSE.
        r_free, b_free = bin_flotation(bins_state.get(m), free, t, entrainment, reverse,
                                       cell_model, n_cells, nc)
        bin_rec[m] = b_free
        if locked and np.any(L < 1.0):
            r_lock, b_lock = bin_flotation(bins_state.get(m + LOCKED_SUFFIX), locked, t,
                                           entrainment, reverse, cell_model, n_cells, nc)
            bin_rec[m + LOCKED_SUFFIX] = b_lock
        else:
            r_lock = r_free
        recovery[m] = L * r_free + (1.0 - L) * r_lock
        free_recovery[m] = r_free
    if detailed:
        return recovery, bin_rec, free_recovery
    return {m: tx.overall(stream, m, r) for m, r in recovery.items()}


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
    host_recovery = (sum(tx.overall(stream, h, mineral_recovery.get(h, 0.0)) * host_mass[h] for h in hosts)
                     / total_host) if total_host > 1e-9 else 0.0

    # 2) Or libre : flottabilite propre (0.85, a calibrer), meme cinetique que les mineraux.
    s = unit.settings
    if t is None:
        t = s["residence_min"]
    dose_factor = 1.0 - math.exp(-s["collector_gpt"] / 80.0)
    bell = rotor_bell_factor(s["rotor_speed_rpm"])
    rmax_bonus = 0.10 * (1.0 - math.exp(-s["frother_gpt"] / 25.0))
    k_solids, _ = solids_effect_flotation(s.get("pct_solids", 32.0))
    rmax_nat, k_nat = _rmax_k(0.85, dose_factor, bell, rmax_bonus, k_solids)
    # Grains d'or libre : effet de taille evalue a leur taille typique (Lot 3).
    k_nat = k_nat * size_factor([tx.gold_particle_size(stream)], 19.3)
    bins = (stream.flot_bins or {}).get(FREE_GOLD_KEY)
    free_rec, free_bins = bin_flotation(bins, [(1.0, rmax_nat, k_nat)], t,
                                        cell_model=s.get("cell_model", "batch"),
                                        n_cells=s.get("n_cells", 1), n_cls=1)
    free_rec = float(free_rec[0])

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