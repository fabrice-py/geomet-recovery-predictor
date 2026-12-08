"""
laws_magnetic.py
Loi de séparation magnétique, car certains minéraux se trient par leur réponse à un
champ et non par leur densité : ainsi on traduit la catégorie magnétique de chaque
minéral en une susceptibilité indicative, puis on capture ceux dont la susceptibilité
dépasse le seuil fixé par la machine.

Susceptibilités = valeurs INDICATIVES par catégorie (posture phénoménologique), car on
vise les bons sens de variation et non une précision calibrée.
"""

import math

import numpy as np

import texture as tx

from mineral_properties import MINERAL_PROPERTIES
from liberation_physics import mixed_susceptibility, locked_partners, population_recovery

# Traduction catégorie magnétique -> susceptibilité indicative (échelle 0-1), car la
# base stocke une catégorie texte alors que le calcul de seuil exige un nombre : ainsi
# on ordonne les catégories du plus au moins magnétique.
SUSCEPTIBILITY = {
    "ferromagnetique":        1.00,   # magnétite : capté même à faible champ (LIMS)
    "paramagnetique":         0.35,   # hématite, arsénopyrite : nécessite un fort champ
    "paramagnetique_faible":  0.12,   # sulfures faiblement paramagnétiques
    "diamagnetique":          0.00,   # quartz, gangue : non magnétiques
}


def magnetic_capture(susceptibility, threshold, sharpness):
    """
    Probabilité de capture d'un minéral au concentré magnétique, car la capture n'est
    jamais tout-ou-rien : ainsi on utilise une transition logistique autour du seuil,
    dont la raideur est fixée par la machine (un bon séparateur tranche net).
    """
    return 1.0 / (1.0 + math.exp(-sharpness * (susceptibility - threshold)))

def solids_effect_magnetic(pct_solids, mode, optimum=35.0):
    """Effet du % solides sur le magnetique HUMIDE (phenomenologique, leger), car une pulpe
    dense entraine mecaniquement la gangue non magnetique dans le concentre :
    - trop dense (> optimum) : entrainement -> recuperation parasite des non-magnetiques.
    - trop dilue : effet faible (surtout un probleme de debit, non modelise ici).
    Ne s'applique qu'en voie humide (mode terminant par 'wet') : en voie seche, pas de pulpe.
    Retour : entrainment (recuperation parasite ajoutee, forte pour les peu-magnetiques)."""
    if not mode.endswith("wet"):
        return 0.0
    ecart = pct_solids - optimum
    if ecart > 0:
        return min(0.12, 0.0035 * ecart)
    return 0.0

def magnetic_recovery(stream, threshold, sharpness, mineral_props=None,
                      pct_solids=35.0, mode="WHIMS_wet", detailed=False):
    """
    Récupération par minéral au concentré magnétique, car c'est le produit qu'attend
    separate() : ainsi on lit la catégorie magnétique de chaque minéral, on la traduit
    en susceptibilité, puis on applique la loi de capture.

    threshold, sharpness : fournis par la machine selon son mode et son champ.
    """
    # Table des susceptibilites de tous les mineraux du flux, car les associations ont besoin
    # de la susceptibilite des mineraux associes (pas seulement celle du mineral courant).
    def chi_of(mineral):
        if mineral_props is not None and mineral in mineral_props:
            return SUSCEPTIBILITY[mineral_props[mineral]["magnetic"]]
        return SUSCEPTIBILITY[MINERAL_PROPERTIES[mineral]["magnetic"]]
    susceptibilities = {mm: chi_of(mm) for mm in stream.modal}

    # Population de particules (Lot 2, B3) : part liberee a la susceptibilite pure, part non
    # liberee en particules mixtes 50/50 (moyenne arithmetique massique) avec ses associes MEB,
    # ou a defaut avec le reste du minerai ; on pondere les CAPTURES, pas les susceptibilites.
    associations = getattr(stream.liberation, "associations", None)
    recovery, free = {}, {}
    eta = magnetic_size_efficiency(tx.stream_sizes(stream), mode)
    for m in stream.modal:
        chi = susceptibilities[m]
        L = tx.class_liberation(stream, m)
        partners = locked_partners(m, associations, stream.modal,
                                   lambda x: susceptibilities.get(x, 0.0))
        p_free = magnetic_capture(chi, threshold, sharpness)
        p_lock = (sum(f * magnetic_capture(mixed_susceptibility(chi, cb), threshold, sharpness)
                      for f, cb in partners) if partners else p_free)
        free[m] = eta * p_free
        recovery[m] = eta * (L * p_free + (1.0 - L) * p_lock)

    # Entrainement mecanique (% solides eleve, voie humide) : une pulpe dense emporte la gangue
    # non magnetique dans le concentre, car elle n'est pas assez dispersee : ainsi on ajoute une
    # recuperation parasite forte pour les mineraux peu magnetiques (deja peu captes).
    entrainment = solids_effect_magnetic(pct_solids, mode)
    if entrainment > 0:
        for m in recovery:
            recovery[m] = recovery[m] + entrainment * (1.0 - recovery[m])
            free[m] = free[m] + entrainment * (1.0 - free[m])

    if detailed:
        return recovery, free
    return {m: tx.overall(stream, m, r) for m, r in recovery.items()}


# Taille sous laquelle les fines echappent a la capture (um) : la force magnetique (volume)
# decroit plus vite que la trainee hydraulique (surface). Valeurs types, a caler.
MAGNETIC_FINE_LIMIT_UM = {"LIMS_wet": 20.0, "LIMS_dry": 40.0, "WHIMS_wet": 8.0, "WHIMS_dry": 30.0}


def magnetic_size_efficiency(sizes, mode):
    lo = MAGNETIC_FINE_LIMIT_UM.get(mode, 15.0)
    sizes = np.asarray(sizes, dtype=float)
    return 1.0 / (1.0 + (lo / sizes) ** 2)


def magnetic_cutpoint(unit):
    """
    Traduction des réglages du séparateur magnétique en (seuil, raideur), car
    l'utilisateur règle un mode et un champ, pas un seuil de susceptibilité : ainsi le
    mode LIMS/WHIMS fixe la plage captée et le champ ajuste finement le seuil.
    """
    from separation import SEPARATION_SPECS
    if unit.unit_type != "magnetic":
        raise ValueError(f"{unit.unit_type} n'est pas un séparateur magnétique")
    s = unit.settings
    mode = s["mode"]

    # Le mode fixe le seuil de base, car LIMS ne capte que le ferromagnétique tandis que
    # WHIMS descend capter les paramagnétiques : ainsi WHIMS a un seuil bien plus bas.
    if mode.startswith("LIMS"):
        base_threshold = 0.65      # au-dessus de para (0.35), ne prend que le ferro (1.0)
    else:  # WHIMS
        base_threshold = 0.22      # descend capter les paramagnétiques (0.35)

    field = s["field_tesla"]
    field_frac = (field - 0.05) / (2.0 - 0.05)
    threshold = base_threshold - 0.10 * field_frac
    # La vitesse du tambour arbitre recuperation vs proprete, car un tambour rapide laisse
    # moins de temps de capture et projette les particules faiblement retenues : ainsi
    # monter la vitesse REMONTE le seuil (capte moins, mais concentre plus propre).
    rpm = s["drum_speed_rpm"]
    rpm_frac = (rpm - 10.0) / (120.0 - 10.0)          # 0 (lent) a 1 (rapide)
    threshold = threshold + 0.08 * rpm_frac
    # La voie seche trie moins finement les particules fines, car elles s'agglomerent
    # faute d'eau pour les disperser : ainsi la voie seche est un peu moins raide. Un
    # tambour rapide resserre aussi la coupure (plus selectif).
    sharpness = (25.0 if mode.endswith("wet") else 18.0) + 8.0 * rpm_frac
    return round(threshold, 3), round(sharpness, 1)


if __name__ == "__main__":
    # Test : le MÊME flux de fer séparé en LIMS puis en WHIMS, car on veut voir la
    # magnétite captée dans les deux, mais l'hématite seulement en WHIMS.
    from feed_generator import generate_feed
    from separation import separate, SeparationUnit

    flux = generate_feed("iron_flotation", n_samples=1, seed=1)[0]
    print(f"Alimentation : hematite={flux.modal['hematite']:.1f}% "
          f"magnetite={flux.modal['magnetite']:.1f}% quartz={flux.modal['quartz']:.1f}%\n")

    for mode in ["LIMS_wet", "WHIMS_wet"]:
        unit = SeparationUnit("magnetic", {"mode": mode, "field_tesla": 1.0})
        thr, sharp = magnetic_cutpoint(unit)
        reco = magnetic_recovery(flux, threshold=thr, sharpness=sharp)
        conc, rejet = separate(flux, reco)
        print(f"{mode:10s} seuil={thr:.2f} | "
              f"récup: mag={reco['magnetite']*100:.0f}% hem={reco['hematite']*100:.0f}% "
              f"qz={reco['quartz']*100:.0f}% | "
              f"concentré {conc.solids_tph:.1f}t/h à Fe={conc.assays['Fe']:.1f}%")