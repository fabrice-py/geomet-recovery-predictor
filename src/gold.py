"""
Deportement de l'or en COMPOSANTES conservatives, car l'or n'est pas porte par la
stoechiometrie des mineraux : ainsi on le decrit par des teneurs partielles (g/t) qui
s'additionnent toujours a l'or total, et que chaque operation (separation, melange,
broyage) transporte en grammes, sans jamais en perdre.

Composantes (teneurs partielles, g/t ; leur somme = Au_gt) :
  - sulfide          : or refractaire, piege dans le reseau des sulfures hotes ;
  - native_liberated : or natif bien libere (densite effective ~19) ;
  - native_medium    : or natif partiellement degage (~11) ;
  - native_locked    : or natif enchasse (~7) ;
  - gangue_recoverable : or de gangue libere par le broyage (se comporte comme du natif) ;
  - gangue_locked    : or de gangue encore enferme dans la silice (suit la gangue).

Cles derivees (recalculees, jamais transportees) : Au_gt, Au_native_gt, Au_gangue_gt,
Au_free_gt, Au_refractory_frac.
"""

COMPONENTS = ("sulfide", "native_liberated", "native_medium", "native_locked",
              "gangue_recoverable", "gangue_locked")

KEYS = {
    "sulfide": "Au_sulfide_gt",
    "native_liberated": "Au_native_liberated_gt",
    "native_medium": "Au_native_medium_gt",
    "native_locked": "Au_native_locked_gt",
    "gangue_recoverable": "Au_gangue_recoverable_gt",
    "gangue_locked": "Au_gangue_locked_gt",
}

NATIVE = ("native_liberated", "native_medium", "native_locked")

# Mineraux de gangue (l'or de gangue enferme suit leur recuperation).
GANGUE_MINERALS = ("gangue_silicate", "quartz")

DERIVED_KEYS = ("Au_gt", "Au_native_gt", "Au_gangue_gt", "Au_free_gt", "Au_refractory_frac")


def has_gold(assays):
    return any(assays.get(k, 0.0) > 0 for k in KEYS.values()) or assays.get("Au_gt", 0.0) > 0


def components(assays):
    """Teneurs partielles (g/t) de chaque composante, lues depuis les assays, car d'anciens
    flux peuvent ne porter que les cles agregees : ainsi on complete de facon conservative
    (natif sans sous-classes -> tout en 'libere' ; gangue enfermee = gangue - recuperable ;
    or total sans detail -> tout en 'sulfide')."""
    comp = {c: float(assays.get(KEYS[c], 0.0) or 0.0) for c in COMPONENTS}
    native_total = float(assays.get("Au_native_gt", 0.0) or 0.0)
    if sum(comp[c] for c in NATIVE) <= 1e-12 and native_total > 0:
        comp["native_liberated"] = native_total
    if KEYS["gangue_locked"] not in assays and "Au_gangue_gt" in assays:
        comp["gangue_locked"] = max(0.0, float(assays["Au_gangue_gt"]) - comp["gangue_recoverable"])
    total = float(assays.get("Au_gt", 0.0) or 0.0)
    if sum(comp.values()) <= 1e-12 and total > 0:
        comp["sulfide"] = total
    return comp


def write(assays, comp):
    """Ecrit les composantes et les cles derivees dans un dict d'assays (en place)."""
    for k in list(KEYS.values()) + list(DERIVED_KEYS):
        assays.pop(k, None)
    total = sum(comp.values())
    if total <= 0:
        return assays
    for c in COMPONENTS:
        assays[KEYS[c]] = comp[c]
    native = sum(comp[c] for c in NATIVE)
    assays["Au_gt"] = total
    assays["Au_native_gt"] = native
    assays["Au_gangue_gt"] = comp["gangue_recoverable"] + comp["gangue_locked"]
    assays["Au_free_gt"] = native + comp["gangue_recoverable"]
    assays["Au_refractory_frac"] = comp["sulfide"] / total
    return assays


def component_rates(gold_recovery, recovery_by_mineral, modal):
    """Taux de recuperation (0-1) par composante, car les lois fournissent soit un float
    (meme taux partout), soit un dict par MODE ('sulfide', 'native', 'gangue') eventuellement
    detaille par sous-classe : ainsi on normalise vers un taux par composante. L'or de gangue
    enferme suit la gangue (recuperation massique moyenne des mineraux de gangue)."""
    gangue_mass = sum(modal.get(g, 0.0) for g in GANGUE_MINERALS)
    if gangue_mass > 0:
        gangue_rec = sum(recovery_by_mineral.get(g, 0.0) * modal.get(g, 0.0)
                         for g in GANGUE_MINERALS) / gangue_mass
    else:
        gangue_rec = 0.0
    if gold_recovery is None:
        rates = {c: 0.0 for c in COMPONENTS}
        rates["gangue_locked"] = gangue_rec
        return rates
    if not isinstance(gold_recovery, dict):
        r = float(gold_recovery)
        return {c: r for c in COMPONENTS}
    g = gold_recovery
    native = float(g.get("native", 0.0))
    return {
        "sulfide": float(g.get("sulfide", 0.0)),
        "native_liberated": float(g.get("native_liberated", native)),
        "native_medium": float(g.get("native_medium", native)),
        "native_locked": float(g.get("native_locked", native)),
        "gangue_recoverable": float(g.get("gangue", 0.0)),
        "gangue_locked": float(g.get("gangue_locked", gangue_rec)),
    }


def split_native(native_total, fineness):
    """Repartit l'or natif en trois classes de liberation selon la finesse (0 grossier - 1 fin)."""
    f_lib = fineness
    f_lock = (1.0 - fineness) ** 2
    f_med = max(0.0, 1.0 - f_lib - f_lock)
    return {"native_liberated": native_total * f_lib,
            "native_medium": native_total * f_med,
            "native_locked": native_total * f_lock}


def regrind(comp, fineness):
    """Nouveau deportement apres broyage d'un flux DEJA existant, car broyer ne cree ni ne
    detruit d'or et ne libere pas l'or de reseau des sulfures : ainsi on conserve le total de
    chaque famille (sulfures / natif / gangue) et on ne re-repartit qu'A L'INTERIEUR des
    familles selon la nouvelle finesse. Un broyeur ne fait que liberer : on ne reverrouille
    jamais de l'or deja libere (max avec l'etat precedent)."""
    out = dict(comp)
    native_total = sum(comp[c] for c in NATIVE)
    target = split_native(native_total, fineness)
    # Liberation monotone : la part 'liberated' ne peut que croitre, 'locked' que baisser.
    lib = max(comp["native_liberated"], target["native_liberated"])
    lock = min(comp["native_locked"], target["native_locked"])
    lock = min(lock, native_total - lib)
    out["native_liberated"] = lib
    out["native_locked"] = max(0.0, lock)
    out["native_medium"] = max(0.0, native_total - lib - out["native_locked"])
    gangue_total = comp["gangue_recoverable"] + comp["gangue_locked"]
    rec = max(comp["gangue_recoverable"], gangue_total * fineness)
    out["gangue_recoverable"] = min(rec, gangue_total)
    out["gangue_locked"] = gangue_total - out["gangue_recoverable"]
    return out
