"""
separation.py
Moteur de séparation : structure des unités et machinerie de partage d'un flux.

On sépare volontairement deux responsabilités, car elles reviennent dans les trois
voies : d'un côté la LOI (combien de chaque minéral part au concentré, propre à chaque
voie), de l'autre la MACHINERIE (comment on découpe le flux), identique partout. Ce
fichier pose la structure des unités et la machinerie ; les lois viendront ensuite.
"""

from dataclasses import dataclass, field

from data_models import Stream, LiberationState
from mineralogy import assays_from_modal


# --- Registre des paramètres de conduite par voie -----------------------------
# C'est de la DONNEE (bornes + défaut par paramètre), car elle sert à la fois à
# valider les entrées utilisateur et, plus tard, à générer une interface : ainsi
# ajouter une machine = ajouter une entrée, sans toucher au moteur.
SEPARATION_SPECS = {
    "shaking_table": {
        "deck_slope_deg": {"min": 1.5, "max": 6.0, "default": 3.0},
        "stroke_freq_hz": {"min": 4.0, "max": 7.0, "default": 5.5},
        "wash_water_lpm": {"min": 5.0, "max": 40.0, "default": 20.0},
        "pct_solids": {"min": 10.0, "max": 45.0, "default": 22.0},
        "conc_pct_solids": {"min": 10.0, "max": 80.0, "default": 40.0},   # Lot 2 (B9)
        "_d50_range": (2.9, 6.5),   # plage de densité de coupure accessible
        "_ep_base": 0.8,           # netteté nominale (bonne)
    },
    "spiral": {
        "feed_rate_tph": {"min": 1.0, "max": 6.0, "default": 3.0},
        "splitter_pos": {"min": 0.2, "max": 0.8, "default": 0.5},
        "pct_solids": {"min": 10.0, "max": 45.0, "default": 22.0},
        "conc_pct_solids": {"min": 10.0, "max": 80.0, "default": 45.0},   # Lot 2 (B9)
        "_d50_range": (3.2, 5.0),   # coupe plus haut, plus grossier
        "_ep_base": 0.55,           # tri moins net qu'une table
    },
    "falcon": {
        "rotation_g": {"min": 50.0, "max": 300.0, "default": 150.0},
        "fluid_water_lpm": {"min": 2.0, "max": 20.0, "default": 8.0},
        "pct_solids": {"min": 10.0, "max": 45.0, "default": 22.0},
        "conc_pct_solids": {"min": 10.0, "max": 80.0, "default": 50.0},   # Lot 2 (B9)
        "_d50_range": (2.7, 4.0),   # la force G permet de couper plus bas (ultrafines)
        "_ep_base": 0.50,           # centrifuge : tri correct mais large
    },
    "magnetic": {
        "mode": {"choices": ["LIMS_wet", "LIMS_dry", "WHIMS_wet", "WHIMS_dry"],
                 "default": "WHIMS_wet"},
        "field_tesla": {"min": 0.05, "max": 2.0, "default": 1.0},
        "drum_speed_rpm": {"min": 10.0, "max": 120.0, "default": 60.0},
        "pct_solids": {"min": 10.0, "max": 50.0, "default": 35.0},
        "conc_pct_solids": {"min": 10.0, "max": 80.0, "default": 55.0},   # Lot 2 (B9)
    },
    "flotation": {
        "collector_type": {"choices": ["xanthate_SIBX", "PAX", "amine_inverse"],
                           "default": "xanthate_SIBX"},
        "collector_gpt": {"min": 10.0, "max": 300.0, "default": 80.0},
        "frother_gpt": {"min": 5.0, "max": 60.0, "default": 25.0},
        "pulp_ph": {"min": 6.0, "max": 12.0, "default": 9.0},
        "residence_min": {"min": 2.0, "max": 20.0, "default": 8.0},
        "rotor_speed_rpm": {"min": 800.0, "max": 1800.0, "default": 1200.0},
        # Modele de cellule (Lot 2, B6) : essai batch (labo) ou banc continu de N cellules.
        "cell_model": {"choices": ["batch", "continu"], "default": "batch"},
        "n_cells": {"min": 1.0, "max": 20.0, "default": 4.0},
        "pct_solids": {"min": 10.0, "max": 50.0, "default": 32.0},
        "conc_pct_solids": {"min": 10.0, "max": 60.0, "default": 30.0},   # Lot 2 (B9)
        "depressed_minerals": {"default": []},
        "activated_minerals": {"default": []},
    },
       "ball_mill": {
        "work_index": {"min": 5.0, "max": 25.0, "default": 15.0},
        "energy_kwht": {"min": 5.0, "max": 30.0, "default": 10.0},
        "mode": {"choices": ["humide", "sec"], "default": "humide"},
        "pct_solids": {"min": 30.0, "max": 80.0, "default": 75.0},
        "filling_pct": {"min": 20.0, "max": 50.0, "default": 37.0},
        "comblement_u": {"min": 0.4, "max": 1.6, "default": 1.0},
        "modele_broyage": {"choices": ["bond", "population"], "default": "bond"},
        "materiau": {"choices": ["personnalise", "marbre", "quartz", "coke"],
                     "default": "personnalise"},
        # Lot 2 (B5) : energie specifique imposee, ou puissance du broyeur (kW) divisee par le
        # debit REEL qui le traverse (charge circulante comprise).
        "energy_mode": {"choices": ["energie_specifique", "puissance"],
                        "default": "energie_specifique"},
        "power_kw": {"min": 10.0, "max": 20000.0, "default": 1000.0},
    },
        "hydrocyclone": {
        "diameter_cm": {"min": 5.0, "max": 50.0, "default": 15.0},
        "pressure_kpa": {"min": 20.0, "max": 300.0, "default": 100.0},
        "pct_solids": {"min": 10.0, "max": 60.0, "default": 50.0},
        "continue_flux": {"choices": ["overflow", "underflow"], "default": "overflow"},
        "underflow_pct_solids": {"min": 50.0, "max": 80.0, "default": 70.0},   # Lot 2 (B9)
    },
}

@dataclass
class SeparationUnit:
    """
    Une unité de séparation = un type + ses réglages, car une machine ne se définit que
    par la voie qu'elle emploie et la façon dont on la conduit : ainsi on complète les
    réglages manquants par les défauts et on valide ceux fournis contre le registre.
    """
    unit_type: str
    settings: dict = field(default_factory=dict)

    def __post_init__(self):
        if self.unit_type not in SEPARATION_SPECS:
            raise ValueError(f"Type de séparation inconnu : {self.unit_type}. "
                             f"Choix : {list(SEPARATION_SPECS)}")
        spec = SEPARATION_SPECS[self.unit_type]
        # Complétion et validation, car un réglage aberrant doit être refusé tôt : ainsi
        # on remplit les défauts absents et on contrôle les bornes / choix des présents.
        for param, rule in spec.items():
            if param.startswith("_"):
                continue   # clé interne au modèle, pas un réglage utilisateur
            if param not in self.settings:
                self.settings[param] = rule["default"]
            else:
                self._validate(param, rule, self.settings[param])

    def _validate(self, param, rule, value):
        if "choices" in rule and value not in rule["choices"]:
            raise ValueError(f"{param} = {value} hors des choix {rule['choices']}")
        if "min" in rule and not (rule["min"] <= value <= rule["max"]):
            raise ValueError(f"{param} = {value} hors bornes "
                             f"[{rule['min']}, {rule['max']}]")


def separate(stream, recovery_by_mineral, gold_recovery=None,
             conc_name="concentre", tail_name="rejet", assay_func=None, bin_recovery=None,
             free_recovery=None):
    """
    Partage d'un flux en concentre + rejet a partir d'une recuperation par mineral, car
    c'est l'operation commune a toutes les voies : ainsi chaque mineral voit sa masse
    repartie selon son taux, puis on reconstruit entierement les deux flux de sortie.

    gold_recovery : float (meme taux pour tout l'or) ou dict par mode/sous-classe (voir
    gold.component_rates). Chaque composante d'or est transportee en GRAMMES, si bien que
    l'or total des produits egale toujours celui de l'alimentation.
    bin_recovery : {cle: np.ndarray} recuperation par classe de flottabilite (flottation),
    pour que les produits portent leur nouvel etat de flottabilite. Pour les autres voies,
    l'etat est transmis tel quel (le partage est suppose independant de la flottabilite).
    free_recovery : {mineral: recuperation de la seule part LIBEREE}. Les particules libres et
    mixtes ne se partagent pas de la meme facon : la liberation de chaque produit en decoule,
    L_conc = L * R_libre / R et L_rejet = L * (1 - R_libre) / (1 - R) (Lot 2, B3).
    Aucun arrondi ici : on arrondit a l'affichage seulement.
    """
    import numpy as np
    import gold as au

    minerals = list(stream.modal.keys())
    feed_mass = {m: stream.solids_tph * stream.modal[m] / 100.0 for m in minerals}
    conc_mass = {m: feed_mass[m] * recovery_by_mineral.get(m, 0.0) for m in minerals}
    tail_mass = {m: feed_mass[m] - conc_mass[m] for m in minerals}

    # Or : grammes par composante, repartis selon le taux de chaque composante.
    gold_present = au.has_gold(stream.assays)
    if gold_present:
        comp_feed_g = {c: v * stream.solids_tph for c, v in au.components(stream.assays).items()}
        rates = au.component_rates(gold_recovery, recovery_by_mineral, stream.modal)
        comp_conc_g = {c: comp_feed_g[c] * rates[c] for c in au.COMPONENTS}
        comp_tail_g = {c: comp_feed_g[c] - comp_conc_g[c] for c in au.COMPONENTS}
    else:
        comp_conc_g = comp_tail_g = None

    # Etat de flottabilite des produits.
    def split_bins(take_conc):
        src = stream.flot_bins or {}
        keys = set(src) | set(bin_recovery or {})
        if not keys:
            return None
        out = {}
        for k in keys:
            if k in src:
                b = np.asarray(src[k], dtype=float)
            else:
                b = np.full(len(bin_recovery[k]), 1.0 / len(bin_recovery[k]))
            if bin_recovery and k in bin_recovery:
                r = np.asarray(bin_recovery[k], dtype=float)
                b = b * (r if take_conc else (1.0 - r))
            tot = b.sum()
            out[k] = b / tot if tot > 1e-15 else np.full(len(b), 1.0 / len(b))
        return out

    def product_liberation(take_conc):
        degree = dict(stream.liberation.degree)
        if not free_recovery:
            return degree
        for m, lib in stream.liberation.degree.items():
            if m not in free_recovery:
                continue
            r = recovery_by_mineral.get(m, 0.0)
            rf = free_recovery[m]
            if take_conc:
                degree[m] = min(1.0, lib * rf / r) if r > 1e-12 else lib
            else:
                degree[m] = min(1.0, lib * (1.0 - rf) / (1.0 - r)) if r < 1.0 - 1e-12 else lib
        return degree

    def build(mass_dict, name, comp_g, take_conc):
        total = sum(mass_dict.values())
        if total <= 1e-12:
            modal = {m: 0.0 for m in minerals}
            assays = {}
        else:
            modal = {m: mass_dict[m] / total * 100.0 for m in minerals}
            assays = assay_func(modal) if assay_func is not None else assays_from_modal(modal)
            if comp_g is not None:
                au.write(assays, {c: comp_g[c] / total for c in au.COMPONENTS})
        lib = LiberationState(degree=product_liberation(take_conc),
                              classes=stream.liberation.classes,
                              associations=stream.liberation.associations)
        return Stream(
            name=f"{stream.name}_{name}",
            solids_tph=total,
            modal=modal,
            liberation=lib,
            p80_um=stream.p80_um,
            psd_curve=stream.psd_curve,
            pct_solids_mass=stream.pct_solids_mass,
            assays=assays,
            flot_bins=split_bins(take_conc),
            profile_name=stream.profile_name,
        )

    return (build(conc_mass, conc_name, comp_conc_g, True),
            build(tail_mass, tail_name, comp_tail_g, False))


if __name__ == "__main__":
    # Test de la machinerie avec une récupération FIXÉE À LA MAIN, car on veut valider
    # le partage AVANT d'avoir la moindre physique : ainsi on isole la machinerie.
    from feed_generator import generate_feed

    flux = generate_feed("iron_flotation", n_samples=1, seed=1)[0]
    print("ALIMENTATION")
    print(" ", flux.summary())
    print(f"  Fe alim. = {flux.assays['Fe']} %\n")

    # On envoie les oxydes de fer au concentré, le quartz au rejet, car c'est le
    # comportement attendu d'une séparation qui concentre le fer.
    reco = {"hematite": 0.92, "magnetite": 0.95, "quartz": 0.05}
    conc, rejet = separate(flux, reco)

    print("CONCENTRE"); print(" ", conc.summary()); print(f"  Fe conc. = {conc.assays['Fe']} %")
    print("REJET");     print(" ", rejet.summary()); print(f"  Fe rejet = {rejet.assays['Fe']} %")

    # Contrôle de conservation de la masse, car un bilan doit TOUJOURS boucler : ainsi
    # concentré + rejet doit égaler l'alimentation, à l'arrondi près.
    total = conc.solids_tph + rejet.solids_tph
    print(f"\nConservation masse : {conc.solids_tph} + {rejet.solids_tph} = {total} t/h "
          f"(alim. {flux.solids_tph})")