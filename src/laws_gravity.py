"""
laws_gravity.py
Loi de séparation gravimétrique commune aux concentrateurs (table, spirale, Falcon),
car ils partagent tous la même physique — un partage selon la densité — et ne diffèrent
que par leurs réglages et leur plage de taille : ainsi une seule loi, déclinée par
machine, produit la récupération par minéral qu'attend la machinerie separate().
"""

import math

import numpy as np

import texture as tx

from mineral_properties import get_densities
from liberation_physics import (mixed_density, locked_partners, others_density,
                                population_recovery)
from gold import components as au_components
RHO_WATER = 1.0


def partition_probability(density, d50, ep):
    """
    Probabilité qu'une particule de densité donnée parte au concentré, car la séparation
    réelle n'est jamais franche : ainsi on utilise une courbe de partage logistique
    centrée sur le d50, dont la pente est fixée par l'Ep (netteté de coupure).
    """
    # Un Ep faible rend la transition raide, car la coupure est nette : ainsi on relie
    # la pente à l'Ep, en le bornant pour éviter une division par zéro.
    ep = max(ep, 0.05)
    # Facteur 1.099 = ln(3), car l'Ep est par définition la demi-distance entre les
    # densités à 25 % et 75 % de récupération : ainsi la logistique respecte cette norme.
    k = 1.099 / ep
    return 1.0 / (1.0 + math.exp(-k * (density - d50)))


def effective_density(mineral_density, liberation_degree, mean_density):
    """
    Densité effective d'un minéral compte tenu de sa libération, car une particule mal
    libérée reste accrochée à sa gangue et voit sa densité tirée vers la moyenne : ainsi
    une mauvaise libération rapproche les densités et rend le tri plus difficile.
    """
    # liberation = 1 -> densité pure ; liberation = 0 -> densité moyenne du minerai.
    return liberation_degree * mineral_density + (1 - liberation_degree) * mean_density

def solids_effect_gravity(pct_solids, optimum=22.0):
    """Effet du % solides sur la gravite (phenomenologique, leger), car la densite de pulpe
    conditionne la stratification par densite :
    - trop dense (> optimum) : viscosite elevee, les particules ne se stratifient plus -> Ep
      AUGMENTE (coupure floue). Effet plus fort cote dense.
    - trop dilue (< optimum) : turbulence, legere degradation aussi (plus douce).
    Retour : facteur multiplicatif sur Ep (>= 1), car degrader la coupure = augmenter Ep."""
    ecart = pct_solids - optimum
    if ecart > 0:
        return 1.0 + 0.020 * ecart       # dense : Ep monte plus vite
    return 1.0 + 0.010 * abs(ecart)      # dilue : Ep monte doucement

def gravity_recovery(stream, d50, ep, densities=None, detailed=False, unit_type=None):
    """
    Récupération par minéral pour un concentrateur gravimétrique, car c'est le produit
    final qu'attend separate() : ainsi on calcule, pour chaque minéral, sa densité
    effective (via la libération) puis sa probabilité de partage sur la courbe.

    d50, ep : paramètres de coupure fournis par la machine (calculés à partir de ses
    réglages), car c'est la machine qui fixe où et comment on coupe.
    """
    # Densites custom si fournies (mineraux hors base), sinon la base interne, car la
    # fonction doit accepter des mineraux que l'utilisateur definit lui-meme : ainsi on
    # complete par la base pour tout mineral non fourni.
    base_densities = get_densities()
    if densities is None:
        densities = base_densities
    else:
        # On fusionne : les proprietes custom priment, la base comble le reste.
        merged = dict(base_densities)
        for m, props in densities.items():
            merged[m] = props["density"] if isinstance(props, dict) else props
        densities = merged
    # Population de particules (Lot 2, B3), PAR CLASSE granulometrique (Lot 3) : part liberee a
    # la densite du mineral pur, part non liberee en particules mixtes (50/50 en masse, densite
    # harmonique) avec ses associes MEB ou, a defaut, le reste du minerai ; la liberation de
    # chaque classe pondere les deux. L'efficacite de l'appareil selon la taille (pertes des
    # fines et des trop grossiers, B1) multiplie la probabilite de partage.
    associations = getattr(stream.liberation, "associations", None)
    eta = size_efficiency(stream, unit_type)
    recovery, free = {}, {}
    for m in stream.modal:
        L = tx.class_liberation(stream, m)
        rho = densities[m]
        partners = locked_partners(m, associations, stream.modal,
                                   lambda x: densities.get(x, 2.65), mean_func=others_density)
        p_free = partition_probability(rho, d50, ep)
        p_lock = (sum(f * partition_probability(mixed_density(rho, rb), d50, ep) for f, rb in partners)
                  if partners else p_free)
        free[m] = eta * p_free
        recovery[m] = eta * (L * p_free + (1.0 - L) * p_lock)
    if detailed:
        return recovery, free
    return {m: tx.overall(stream, m, r) for m, r in recovery.items()}


# Efficacite granulometrique des concentrateurs (Lot 3, B1) : (taille sous laquelle les fines
# sont perdues dans les schlamms, taille au-dessus de laquelle les grossiers ne stratifient
# plus), en um. Valeurs types de la litterature, a caler sur essais.
GRAVITY_SIZE_RANGE = {
    "shaking_table": (40.0, 2000.0),
    "spiral": (75.0, 1000.0),
    "falcon": (10.0, 500.0),
}


def size_efficiency(stream, unit_type, sizes=None):
    """Fraction des particules de chaque classe effectivement soumise au tri (le reste part au
    rejet) : eta(x) = 1/(1+(x_fin/x)^2) * 1/(1+(x/x_gros)^4). Sans type d'appareil : 1."""
    if sizes is None:
        sizes = tx.stream_sizes(stream)
    sizes = np.asarray(sizes, dtype=float)
    if unit_type not in GRAVITY_SIZE_RANGE:
        return np.ones(len(sizes))
    lo, hi = GRAVITY_SIZE_RANGE[unit_type]
    return 1.0 / (1.0 + (lo / sizes) ** 2) / (1.0 + (sizes / hi) ** 4)

def gold_gravity_recovery(stream, mineral_recovery, unit, d50=None, ep=None):
    """
    Recuperation de l'or au concentre gravimetrique, physiquement, car chaque mode d'or a
    une densite effective differente selon son hote : ainsi on traite chaque mode comme une
    particule et on lui applique la MEME courbe de partage que les mineraux (d50, ep issus
    des reglages machine). L'or devient donc sensible aux reglages ET a la liberation.

    - or natif : densite proche de l'or pur (~19), tres bien recupere ;
    - or gangue : densite effective = moyenne or/silicate ponderee par la liberation (mal
      libere -> tire vers la gangue legere -> moins recupere) ; en plus, seule la part
      liberee par le broyage est recuperable (Au_gangue_recoverable_gt) ;
    - or sulfures : densite effective = moyenne or/sulfure ; suit ses sulfures, qui en
      gravimetrie partent peu au concentre.

    Renvoie une fraction 0-1 de l'or TOTAL partant au concentre (ce qu'attend separate()).
    """
    total_au = stream.assays.get("Au_gt", None)
    if total_au is None or total_au <= 1e-9:
        return {"sulfide": 0.0, "native": 0.0, "gangue": 0.0}

    # Coupure imposee si fournie (mode direct), sinon calculee depuis la machine, car l'or
    # doit suivre la MEME coupure que les mineraux : ainsi il reste coherent avec la separation.
    if d50 is None:
        d50, ep = gravity_cutpoint(unit)
    rho_gold = 19.3
    rho_gangue = 2.65
    rho_sulfide = 5.5   # moyenne pyrite/arsenopyrite, hotes typiques de l'or

    # Libération moyenne (sert a moduler la densite effective de l'or gangue/sulfures).
    lib_gangue = stream.liberation.degree.get("gangue_silicate", 0.85)

    # Or natif reparti en classes de liberation, car un grain mal degage a une densite
    # effective plus basse et se recupere moins bien : ainsi on applique la courbe de
    # partage a chaque classe (bien libere ~19, moyen ~11, enchasse ~7), ce qui etale la
    # courbe teneur-recuperation au lieu d'un "tout ou rien".
    # Or libre : grains fins (Lot 3), l'efficacite granulometrique de l'appareil s'applique a la
    # taille typique des grains d'or liberes (min(P50 du flux, 40 um)).
    eta_au = float(size_efficiency(stream, unit.unit_type, [tx.gold_particle_size(stream)])[0])
    p_nat_lib = eta_au * partition_probability(19.0, d50, ep)
    p_nat_med = eta_au * partition_probability(11.0, d50, ep)
    p_nat_lock = eta_au * partition_probability(7.0, d50, ep)
    comp = au_components(stream.assays)
    au_native_total = comp["native_liberated"] + comp["native_medium"] + comp["native_locked"]
    native_recovered = (comp["native_liberated"] * p_nat_lib + comp["native_medium"] * p_nat_med
                        + comp["native_locked"] * p_nat_lock)

    # Or gangue : densite effective tiree vers la gangue selon la liberation, car un grain
    # d'or mal degage de la silice se comporte comme un composite plus leger.
    # Melange en masse -> densite HARMONIQUE (les volumes s'additionnent), pas arithmetique.
    rho_gangue_eff = mixed_density(rho_gold, rho_gangue, w_a=lib_gangue)
    p_gangue = eta_au * partition_probability(rho_gangue_eff, d50, ep)

    # Or sulfures : densite effective or/sulfure, mais on la pondere par la recuperation
    # gravimetrique reelle des sulfures hotes, car l'or suit ses hotes : si les sulfures ne
    # partent pas au concentre, leur or non plus.
    hosts = ["pyrite_co", "arsenopyrite"]
    host_mass = {h: stream.modal.get(h, 0.0) for h in hosts}
    total_host = sum(host_mass.values())
    host_grav = (sum(tx.overall(stream, h, mineral_recovery.get(h, 0.0)) * host_mass[h] for h in hosts)
                 / total_host) if total_host > 1e-9 else 0.0

    native_rate = (native_recovered / au_native_total) if au_native_total > 1e-9 else 0.0

    # Taux PAR SOUS-CLASSE, car separate() transporte chaque classe de liberation de l'or
    # natif separement : ainsi un etage aval voit l'or natif qui lui reste reellement.
    return {
        "sulfide": host_grav,
        "native": native_rate,
        "native_liberated": p_nat_lib,
        "native_medium": p_nat_med,
        "native_locked": p_nat_lock,
        "gangue": p_gangue,
    }

def gravity_cutpoint(unit):
    """
    Traduction des réglages d'un concentrateur en paramètres de coupure (d50, Ep), car
    l'utilisateur règle une machine et non une densité : ainsi chaque type de
    concentrateur interprète ses propres réglages pour positionner le d50 dans sa plage
    et fixer l'Ep, la même loi de partage étant ensuite appliquée à tous.

    Relations phénoménologiques : sens de variation corrects et ordres de grandeur
    réalistes, mais non calibrées sur des essais, comme prévu au cahier des charges.
    """
    from separation import SEPARATION_SPECS
    spec = SEPARATION_SPECS[unit.unit_type]
    d50_lo, d50_hi = spec["_d50_range"]
    ep_base = spec["_ep_base"]
    s = unit.settings

    if unit.unit_type == "shaking_table":
        # Plus la table est inclinée, plus le d50 monte (plus sélectif), car seules les
        # particules très denses restent : ainsi on place le d50 selon l'inclinaison.
        frac = (s["deck_slope_deg"] - 1.5) / (6.0 - 1.5)
        d50 = d50_lo + frac * (d50_hi - d50_lo)
        # Une fréquence loin de l'optimum (~5.5 Hz) dégrade l'Ep, car le tri devient flou.
        ep = ep_base + 0.15 * abs(s["stroke_freq_hz"] - 5.5) / 1.5
        # Eau de lavage (phenomenologique, a calibrer) : plus d'eau entraine davantage les
        # legers ET les mixtes vers le rejet, ce qui remonte le d50 (concentre plus propre,
        # recuperation plus faible). Loin de l'optimum (~20 L/min) le film d'eau est soit trop
        # mince (stratification incomplete) soit turbulent : l'Ep se degrade.
        ww = s.get("wash_water_lpm", 20.0)
        d50 += 0.30 * (ww - 20.0) / 20.0
        ep += 0.10 * abs(ww - 20.0) / 20.0

    elif unit.unit_type == "spiral":
        # La position des splitters règle le d50, car elle décide où l'on coupe le ruban.
        frac = (s["splitter_pos"] - 0.2) / (0.8 - 0.2)
        d50 = d50_lo + frac * (d50_hi - d50_lo)
        # Un débit élevé surcharge la spirale et dégrade l'Ep.
        ep = ep_base + 0.10 * (s["feed_rate_tph"] - 3.0) / 3.0

    elif unit.unit_type == "falcon":
        # Plus la force G est élevée, plus on capte les particules légères/fines, donc
        # le d50 accessible BAISSE : ainsi une forte rotation abaisse le d50.
        frac = (s["rotation_g"] - 50.0) / (300.0 - 50.0)
        d50 = d50_hi - frac * (d50_hi - d50_lo)   # inversé : plus de G -> d50 plus bas
        # Eau de fluidisation (phenomenologique, a calibrer) : plus d'eau fluidise le lit et en
        # expulse les particules legeres et mixtes -> d50 remonte (concentre plus propre). Trop
        # peu d'eau compacte le lit (les legers restent pieges) et trop d'eau le lessive : l'Ep
        # se degrade de part et d'autre de l'optimum (~8 L/min).
        fw = s.get("fluid_water_lpm", 8.0)
        d50 += 0.25 * (fw - 8.0) / 8.0
        ep = ep_base + 0.08 * abs(fw - 8.0) / 8.0

    else:
        raise ValueError(f"{unit.unit_type} n'est pas un concentrateur gravimétrique")
    # Effet du % solides : une pulpe hors de l'optimum degrade la stratification, donc AUGMENTE
    # l'Ep (coupure floue), car la viscosite (dense) ou la turbulence (dilue) brouillent le tri.
    ep *= solids_effect_gravity(s.get("pct_solids", 22.0))
    return round(d50, 3), round(max(ep, 0.05), 3)

if __name__ == "__main__":
    # Test : le MÊME flux séparé par trois concentrateurs différents, car on veut voir
    # que le choix de machine et ses réglages changent réellement le résultat.
    from feed_generator import generate_feed
    from separation import separate, SeparationUnit

    flux = generate_feed("iron_flotation", n_samples=1, seed=1)[0]
    print(f"Alimentation : Fe = {flux.assays['Fe']:.1f} %  (100 t/h)\n")

    machines = [
        SeparationUnit("shaking_table", {"deck_slope_deg": 3.0}),
        SeparationUnit("shaking_table", {"deck_slope_deg": 5.5}),   # plus sélective
        SeparationUnit("spiral"),
        SeparationUnit("falcon", {"rotation_g": 250}),
    ]

    for unit in machines:
        d50, ep = gravity_cutpoint(unit)
        reco = gravity_recovery(flux, d50=d50, ep=ep)
        conc, rejet = separate(flux, reco)
        label = f"{unit.unit_type}"
        if unit.unit_type == "shaking_table":
            label += f" (pente {unit.settings['deck_slope_deg']}°)"
        print(f"{label:28s} d50={d50:.2f} Ep={ep:.2f} | "
              f"Fe conc={conc.assays['Fe']:.1f}% masse={conc.solids_tph:.1f}t/h | "
              f"Fe rejet={rejet.assays['Fe']:.1f}%")