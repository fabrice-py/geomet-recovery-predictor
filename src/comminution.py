"""
Broyage (loi de Bond), car un broyeur ne separe pas mais TRANSFORME le flux : ainsi un
flux entre et ressort plus fin (P80 reduit) et mieux libere, sans changer sa masse ni sa
mineralogie globale. La loi de Bond relie l'energie specifique (kWh/t) a la reduction de
taille, ponderee par la durete du minerai (indice de travail Wi).
"""
import numpy as np
from size_classes import (make_psd_rosin_rammler, p80_from_psd, DEFAULT_GRID_UM,
                          class_representative_sizes)

# Facteur EF1 de Rowland (correction de Bond pour le broyage a sec).
DRY_GRINDING_FACTOR = 1.3


def solids_effect_grinding(pct_solids, mode, optimum=75.0):
    """Effet du % solides sur le broyage HUMIDE (phenomenologique), car la densite de pulpe
    conditionne le transfert d'energie des boulets aux particules :
    - trop dense (> optimum) : la pulpe amortit les impacts (les boulets 'pataugent').
    - trop dilue (< optimum) : moins de particules entre boulet et blindage (contacts perdus).
    Hors optimum, l'energie UTILE au broyage baisse -> moins de reduction de P80.
    Ne s'applique qu'en voie humide : en sec, pas de pulpe (facteur 1).
    Retour : facteur d'efficacite energetique (<= 1) qui module l'energie specifique."""
    if mode != "humide":
        # Broyage a sec : facteur EF1 de Rowland/Bond, le sec demande 1.3x l'energie du
        # broyage humide (le Wi de Bond est defini en humide), d'ou une efficacite de 1/1.3.
        return 1.0 / DRY_GRINDING_FACTOR
    ecart = abs(pct_solids - optimum)
    return max(0.5, 1.0 - 0.010 * ecart)

def filling_effect_grinding(filling_pct, optimum=37.0):
    """Effet du taux de remplissage en BOULETS (Jb) sur le broyage (phenomenologique), car la
    charge de corps broyants determine le nombre et la violence des impacts DISPONIBLES :
    - trop peu (< optimum) : peu de boulets, peu d'impacts -> energie de broyage faible.
    - trop plein (> optimum) : les boulets se genent, la cascade est etouffee.
    Cloche autour de ~37%. Retour : facteur d'efficacite (<= 1) sur l'energie disponible."""
    ecart = abs(filling_pct - optimum)
    return max(0.5, 1.0 - 0.012 * ecart)


def interstitial_effect_grinding(comblement_u, optimum=1.0):
    """Effet du comblement interstitiel (U = volume de pulpe / volume des vides entre boulets)
    sur le TRANSFERT de l'energie au minerai (phenomenologique) :
    - U < optimum : vides mal remplis -> les boulets frappent dans le vide ou entre eux,
      l'energie n'atteint pas le minerai (gaspillage, usure).
    - U > optimum : charge noyee -> la pulpe deborde et amortit les impacts (boulets qui
      'flottent').
    Optimum ~1.0 (vides juste combles). Retour : facteur d'efficacite (<= 1) sur l'energie
    reellement transmise au minerai. Distinct de Jb (energie disponible) et du % solides
    (rheologie) : ainsi les trois causes se cumulent sans doublon."""
    ecart = abs(comblement_u - optimum)
    return max(0.4, 1.0 - 0.40 * ecart)   # sensible : U s'ecarte sur une plage etroite (0.5-1.5)

def bond_product_p80(f80, work_index, energy_kwht):
    """
    P80 de sortie (um) d'un broyage, car la loi de Bond donne l'energie pour une reduction :
    ainsi on l'inverse pour trouver la finesse atteinte avec l'energie appliquee.
    W = 10 * Wi * (1/sqrt(P80) - 1/sqrt(F80))  ->  P80 = 1 / (W/(10 Wi) + 1/sqrt(F80))^2
    """
    f80 = max(float(f80), 1.0)
    wi = max(float(work_index), 1.0)
    w = max(float(energy_kwht), 0.0)
    inv_sqrt_p80 = w / (10.0 * wi) + 1.0 / np.sqrt(f80)
    p80 = 1.0 / (inv_sqrt_p80 ** 2)
    # On ne "grossit" jamais : un broyeur ne peut que reduire (securite numerique).
    return float(min(p80, f80))


def grind_stream(stream, work_index, energy_kwht, grid=None, apply_p80_func=None,
                 pct_solids=75.0, mode="humide", filling_pct=37.0, comblement_u=1.0,
                 modele="bond", ball_distribution=None, materiau="personnalise",
                 energy_mode="energie_specifique", power_kw=None):
    """
    Applique un broyage a un flux (en place) : P80 de sortie par Bond (energie effective),
    PSD de sortie (Rosin-Rammler en mode Bond, bilan de population en mode population), puis
    mise a jour de la liberation et de l'or A PARTIR DE L'ETAT REEL du flux (regrind_update :
    associations MEB conservees, or conserve par famille), et remise a neuf de l'etat de
    flottabilite (surfaces fraiches).
    materiau : preset de broyage ; son Wi (s'il est publie) remplace work_index, et ses
    constantes de selection sont passees explicitement (aucun etat global modifie).
    energy_mode : "energie_specifique" (energy_kwht impose, par tonne de debit broyeur) ou
    "puissance" (Lot 2, B5) : energie = power_kw / debit REEL du broyeur, charge circulante
    comprise, si bien qu'une charge circulante elevee dilue l'energie au lieu d'en creer.
    pct_solids : consigne de densite de pulpe ; l'alimentation est diluee jusqu'a la consigne
    (jamais epaissie) et le broyeur travaille a la densite EFFECTIVE ; en voie seche la pulpe
    est sechee. L'eau ajoutee/retiree est notee dans stream.water_added_tph (Lot 2, B9).
    L'energie specifique effectivement appliquee est notee dans stream.specific_energy_kwht.
    apply_p80_func : conserve pour compatibilite, n'est plus utilise.
    Retour : le flux modifie.
    """
    from feed_generator import regrind_update
    import population_grinding as pg
    if grid is None:
        grid = DEFAULT_GRID_UM
    if stream.psd_curve is not None:
        f80 = p80_from_psd(grid, stream.psd_curve)
    else:
        f80 = stream.p80_um
    from water import condition_feed, set_water
    conditioned, added, pct_eff = condition_feed(stream, pct_solids, dry=(mode != "humide"))
    set_water(stream, conditioned.water_tph)
    stream.water_added_tph = added
    pct_solids = pct_eff if mode == "humide" else pct_solids
    if energy_mode == "puissance" and power_kw is not None and stream.solids_tph > 1e-9:
        energy_kwht = float(power_kw) / stream.solids_tph
    stream.specific_energy_kwht = float(energy_kwht)
    params = pg.material_params(materiau)
    wi_preset = pg.material_work_index(materiau)
    if wi_preset is not None:
        work_index = wi_preset
    # Efficacite globale = produit de trois facteurs (energie disponible, transfert, rheologie).
    eff = (solids_effect_grinding(pct_solids, mode)
           * filling_effect_grinding(filling_pct)
           * interstitial_effect_grinding(comblement_u))
    p80_bond = bond_product_p80(f80, work_index, energy_kwht * eff)

    import texture as tx
    sizes = class_representative_sizes(grid)
    old_sizes = tx.stream_sizes(stream) if stream.psd_curve is not None else np.asarray(sizes)
    old_classes = {m: tx.class_liberation(stream, m) for m in stream.modal}
    old_mpsd = {m: tx.mineral_psd(stream, m) for m in stream.modal} if stream.psd_curve is not None else {}
    had_classes = stream.psd_curve is not None and bool(stream.liberation.texture)

    if modele == "population" and stream.psd_curve is not None:
        # Bilan de population PAR MINERAL (Lot 3) : le nombre de pas est cale sur la PSD totale
        # (energie de Bond), puis le meme operateur S+B est applique a la PSD de chaque mineral,
        # si bien que les mineraux concentres dans les grossiers (sousverse) sont broyes comme tels.
        from population_grinding import (grind_psd_energy_based, DEFAULT_BALL_DISTRIBUTION,
                                         _step_operator, apply_steps)
        dist = ball_distribution if ball_distribution else DEFAULT_BALL_DISTRIBUTION
        psd_out, _, n_eff = grind_psd_energy_based(stream.psd_curve, sizes, grid, dist, p80_bond,
                                                   params=params)
        M = _step_operator(sizes, dist, 0.05, params)
        stream.mineral_psd = {m: apply_steps(M, old_mpsd[m], n_eff) for m in stream.modal}
        stream.psd_curve = psd_out
    else:
        # Loi de Bond : PSD Rosin-Rammler du P80 de Bond, commune a tous les mineraux.
        stream.psd_curve = make_psd_rosin_rammler(grid, p80_bond, m=1.0)
        stream.mineral_psd = None
    stream.size_grid = list(grid)
    p80_out = min(p80_from_psd(grid, stream.psd_curve), f80)
    if had_classes:
        tx.regrind_classes(stream, old_sizes, old_classes, old_mpsd)
        regrind_update(stream, f80, p80_out, grid=grid, liberation=False)
    else:
        regrind_update(stream, f80, p80_out, grid=grid)
    stream.p80_um = round(p80_out, 1)
    stream.flot_bins = None
    return stream
