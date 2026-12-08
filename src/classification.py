"""
Classification hydraulique (hydrocyclone), car un cyclone ne trie pas par densite ni par
magnetisme mais par TAILLE : ainsi un flux entre et ressort en deux (overflow fin,
underflow grossier), chaque classe granulometrique etant partagee selon sa taille vs le
d50 de coupure. C'est le premier separateur qui exploite reellement la PSD.

Version initiale : partage par taille PURE (la mineralogie ne joue pas encore). Raffinements
prevus : effet de densite (les denses vont a l'underflow meme fins), apex et vortex finder.
"""
import copy

import numpy as np
from size_classes import class_representative_sizes, p80_from_psd, DEFAULT_GRID_UM


# Valeurs calees sur la correlation de Plitt (1976) : les exposants retrouvés par le module de
# calibration correspondent aux valeurs publiees (diametre 0.66, pression 0.28), car ta forme de
# modele est structurellement celle de Plitt : ainsi le cyclone est desormais fidele au standard.
# K = 13.27 cale a rho_s=2.65, CV=10% (absorbe le terme densite/CV de Plitt a ces conditions).
CYCLONE_K = 13.27       # echelle globale du d50 (Plitt : 11.93 * terme densite/CV)
CYCLONE_EXP_D = 0.66    # exposant du diametre (Plitt 1976)
CYCLONE_EXP_P = 0.28    # exposant de la pression (Plitt 1976)


def cyclone_cutpoint(diameter_cm, pressure_kpa, sharpness=3.0, pct_solids=50.0):
    """
    d50 de coupure (um) d'un hydrocyclone, car l'utilisateur regle un diametre et une
    pression, pas un d50 : ainsi une correlation simplifiee (type Plitt) donne d50 ~
    Dc^0.5 / P^0.25 -> gros cyclone coupe grossier, forte pression coupe fin.
    Le % solides decale le d50 (pulpe dense -> classification genee -> d50 plus grossier).
    Retour : (d50_um, sharpness).
    """
    dc = max(float(diameter_cm), 1.0)
    p = max(float(pressure_kpa), 1.0)
    # Correlation type Plitt avec constantes de module (calibrables) : gros cyclone coupe
    # grossier (exposant diametre), forte pression coupe fin (exposant pression negatif).
    d50 = CYCLONE_K * (dc ** CYCLONE_EXP_D) / (p ** CYCLONE_EXP_P)
    d50 *= solids_effect_cyclone(pct_solids)   # decalage du a la densite de pulpe
    return round(d50, 2), sharpness

def solids_effect_cyclone(pct_solids, reference=50.0, rho_s=2.65):
    """Effet du % solides sur le d50 d'un hydrocyclone, via le POLYNOME de Plitt (1976), car une
    pulpe dense gene la classification (viscosite -> le d50 grossit ; au-dela d'un seuil le
    cyclone rope et ne classe plus) : ainsi on reproduit la vraie forme de Plitt, non lineaire,
    qui s'incurve fortement a haute densite. Plitt travaille en concentration VOLUMIQUE CV ; on
    convertit donc le % solides massique via rho_s. Le facteur est NORMALISE a 1.0 a la reference
    (50% masse) et PLAFONNE a 3.0, car au-dela le polynome explose vers des valeurs absurdes
    (hors domaine de validite) alors que physiquement le cyclone est simplement bouche/rope.
    reference = % solides massique ou le d50 nominal s'applique."""
    def _cv(pct_mass):
        # Fraction volumique solide (%) a partir du % massique, car Plitt raisonne en volume :
        # v_solide / (v_solide + v_eau), avec rho_eau = 1.0.
        v_solide = pct_mass / rho_s
        v_eau = (100.0 - pct_mass) / 1.0
        return 100.0 * v_solide / (v_solide + v_eau)

    def _poly(cv):
        # Polynome exponentiel de Plitt (1976) : effet de la concentration volumique sur le d50.
        return np.exp(-0.301 + 0.0945 * cv - 0.00356 * cv ** 2 + 0.0000684 * cv ** 3)

    cv = _cv(pct_solids)
    cv_ref = _cv(reference)
    facteur = _poly(cv) / _poly(cv_ref)   # normalise a 1.0 a la reference
    # Plafond : au-dela, le cyclone rope (classification effondree), le polynome n'est plus valide.
    return float(min(facteur, 3.0))

def cyclone_partition(size_um, d50, sharpness):
    """Probabilite qu'une particule de taille donnee parte a l'UNDERFLOW (grossier), car la
    coupure n'est pas nette : ainsi P = x^k / (x^k + d50^k) (fines -> overflow, grosses ->
    underflow, transition autour du d50)."""
    x = max(float(size_um), 1e-6)
    return (x ** sharpness) / (x ** sharpness + d50 ** sharpness)


def classify_stream(stream, diameter_cm, pressure_kpa, grid=None,
                    sharpness=3.0, apply_p80_func=None, pct_solids=50.0,
                    underflow_pct_solids=70.0, prop_lookup=None, assay_func=None):
    """
    Partage un flux en overflow (fin) + underflow (grossier), PAR MINERAL ET PAR CLASSE
    granulometrique (Lot 3, B4) :
    - effet de densite : chaque type de particule a son propre d50,
      d50_p = d50 * sqrt((rho_s - 1) / (rho_p - 1)) (Plitt : d50 ~ (rho - 1)^-0.5), rho_s etant
      la densite du solide d'alimentation ; les mineraux denses coupent plus fin et partent
      davantage a la sousverse (sur-broyage classique des denses en circuit ferme) ; les
      particules mixtes prennent leur densite de melange ;
    - court-circuit : une fraction Rf de chaque classe suit l'eau vers la sousverse sans etre
      classee, P_sousverse = Rf + (1 - Rf) * Pc(x) ; Rf = part de l'eau d'alimentation qui part
      a la sousverse, determinee (iterativement) par le % solides cible de la sousverse.
    Eau : dilution au puisard jusqu'a la consigne, d50 de Plitt a la densite effective.
    Retour : (overflow, underflow), deux Stream.
    """
    import numpy as np
    import texture as tx
    from water import condition_feed, split_water, water_of
    from separation import separate
    from liberation_physics import mixed_density, locked_partners, others_density
    from mineral_properties import MINERAL_PROPERTIES

    if stream.psd_curve is None:
        raise ValueError("classify_stream exige une PSD sur le flux (psd_curve).")
    if grid is not None and stream.size_grid is None:
        stream = copy.deepcopy(stream)
        stream.size_grid = list(grid)
    stream, added, pct_eff = condition_feed(stream, pct_solids)
    sizes = tx.stream_sizes(stream)
    d50, sharp = cyclone_cutpoint(diameter_cm, pressure_kpa, sharpness, pct_solids=pct_eff)

    def dens(m):
        if prop_lookup and m in prop_lookup:
            return float(prop_lookup[m].get("density", 2.65))
        return float(MINERAL_PROPERTIES.get(m, {}).get("density", 2.65))
    rho_s = 1.0 / sum(stream.modal[m] / 100.0 / dens(m) for m in stream.modal if stream.modal[m] > 0)
    associations = stream.liberation.associations

    def pc(rho):
        d50_p = d50 * np.sqrt((rho_s - 1.0) / max(rho - 1.0, 0.05))
        return sizes ** sharp / (sizes ** sharp + d50_p ** sharp)

    pc_free, pc_tot = {}, {}
    for m in stream.modal:
        L = tx.class_liberation(stream, m)
        partners = locked_partners(m, associations, stream.modal, dens, mean_func=others_density)
        p_free = pc(dens(m))
        p_lock = sum(f * pc(mixed_density(dens(m), rb)) for f, rb in partners) if partners else p_free
        pc_free[m] = p_free
        pc_tot[m] = L * p_free + (1.0 - L) * p_lock

    w_feed = water_of(stream)
    feed_c = {m: stream.solids_tph * stream.modal[m] / 100.0 * tx.mineral_psd(stream, m)
              for m in stream.modal}
    rf = 0.0
    for _ in range(50):
        under_solids = sum((feed_c[m] * (rf + (1 - rf) * pc_tot[m])).sum() for m in stream.modal)
        w_under = under_solids * (100.0 / underflow_pct_solids - 1.0)
        rf_new = min(0.9, w_under / w_feed) if w_feed > 1e-12 else 0.0
        if abs(rf_new - rf) < 1e-10:
            rf = rf_new
            break
        rf = rf_new

    rec = {m: rf + (1 - rf) * pc_tot[m] for m in stream.modal}
    free = {m: rf + (1 - rf) * pc_free[m] for m in stream.modal}

    # Or : grains d'or libre a leur taille typique, a leur densite ; or des sulfures avec ses
    # hotes ; or de gangue enferme avec la gangue (gold.component_rates).
    gold = None
    if stream.assays.get("Au_gt", 0) > 0:
        x_au = tx.gold_particle_size(stream)

        def p_au(rho):
            d50_p = d50 * np.sqrt((rho_s - 1.0) / (rho - 1.0))
            return rf + (1 - rf) * x_au ** sharp / (x_au ** sharp + d50_p ** sharp)
        hosts = [h for h in ("pyrite_co", "arsenopyrite") if stream.modal.get(h, 0) > 0]
        host_rec = (sum(tx.overall(stream, h, rec[h]) * stream.modal[h] for h in hosts)
                    / sum(stream.modal[h] for h in hosts)) if hosts else 0.0
        gold = {"sulfide": host_rec, "native_liberated": p_au(19.0), "native_medium": p_au(11.0),
                "native_locked": p_au(7.0), "native": p_au(11.0), "gangue": p_au(11.0)}

    under, over = separate(stream, rec, gold_recovery=gold, conc_name="underflow",
                           tail_name="overflow", assay_func=assay_func, free_recovery=free)
    split_water(w_feed, under, over, underflow_pct_solids)
    over.water_added_tph = added
    under.water_added_tph = 0.0
    over.cyclone_d50_um = under.cyclone_d50_um = d50
    over.cyclone_rf = under.cyclone_rf = rf
    return over, under
