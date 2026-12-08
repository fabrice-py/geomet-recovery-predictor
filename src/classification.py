"""
Classification hydraulique (hydrocyclone) : un flux est partage en overflow (fin) et underflow
(grossier) selon la TAILLE et la DENSITE de chaque particule, par mineral et par classe
granulometrique (effet de densite, court-circuit lie a l'eau : voir classify_stream).

d50 de coupure corrige (d50c) : correlation de Plitt (1976) sous la forme standard reprise dans
AMIT 145 (University of Alaska Fairbanks), en unites metriques :
    d50c (um) = 11.93 * Dc^0.66 / ( P^0.28 * (rho_p - 1)^0.5 ) * exp(f(CV))
    f(CV) = -0.301 + 0.0945 CV - 0.00356 CV^2 + 0.0000684 CV^3
Dc : diametre du cyclone (cm) ; P : pression d'alimentation (kPa) ; rho_p : densite de la
particule (g/cm3) ; CV : concentration VOLUMIQUE de solides de l'alimentation (%).
La correlation s'applique telle quelle (aucune normalisation) : la constante 11.93 est celle
publiee, le terme de densite s'applique a chaque type de particule, le terme CV a la densite
de pulpe effective. Precision typique de Plitt : +/- 20-30 % face aux mesures.
"""
import copy

import numpy as np
from size_classes import class_representative_sizes, p80_from_psd, DEFAULT_GRID_UM


CYCLONE_K = 11.93       # constante publiee (Plitt 1976 / AMIT 145, unites metriques)
CYCLONE_EXP_D = 0.66    # exposant du diametre
CYCLONE_EXP_P = 0.28    # exposant de la pression
RHO_REF = 2.65          # densite de reference pour le d50 affiche (silice)
CV_MAX = 40.0           # au-dela, le cyclone "rope" : le polynome sort de son domaine


def cv_from_mass(pct_solids, rho_s=RHO_REF):
    """Concentration volumique de solides (%) a partir du % solides massique."""
    pct = min(max(float(pct_solids), 0.0), 99.9)
    v_s = pct / rho_s
    return 100.0 * v_s / (v_s + (100.0 - pct))


def mass_from_cv(cv, rho_s=RHO_REF):
    """% solides massique a partir de la concentration volumique (%)."""
    m_s = cv * rho_s
    return 100.0 * m_s / (m_s + (100.0 - cv))


def solids_effect_cyclone(pct_solids, rho_s=RHO_REF):
    """Terme de concentration de Plitt, exp(f(CV)), ABSOLU (non normalise) : une pulpe dense
    gene la classification et grossit le d50. CV est borne a CV_MAX (roping au-dela)."""
    cv = min(cv_from_mass(pct_solids, rho_s), CV_MAX)
    return float(np.exp(-0.301 + 0.0945 * cv - 0.00356 * cv ** 2 + 0.0000684 * cv ** 3))


def d50_for_density(d50_ref, rho_p, rho_ref=RHO_REF):
    """d50 d'un type de particule de densite rho_p, a partir du d50 de reference (silice) :
    Plitt, d50 ~ (rho_p - 1)^-0.5 ; une particule dense coupe plus fin."""
    return d50_ref * np.sqrt((rho_ref - 1.0) / max(rho_p - 1.0, 0.05))


def cyclone_cutpoint(diameter_cm, pressure_kpa, sharpness=3.0, pct_solids=50.0, rho_s=RHO_REF):
    """
    d50 corrige (um) d'un hydrocyclone pour des particules de SILICE (rho 2.65), avec la
    correlation de Plitt complete (voir l'en-tete du module) : gros cyclone -> coupe grossiere,
    forte pression -> coupe fine, pulpe dense -> coupe grossiere. pct_solids est le % solides
    massique de l'alimentation et rho_s la densite moyenne de ses solides (conversion en CV).
    Le d50 d'une particule d'une autre densite s'obtient par d50_for_density.
    Retour : (d50_um, sharpness).
    """
    dc = max(float(diameter_cm), 1.0)
    p = max(float(pressure_kpa), 1.0)
    d50 = (CYCLONE_K * dc ** CYCLONE_EXP_D / (p ** CYCLONE_EXP_P * (RHO_REF - 1.0) ** 0.5)
           * solids_effect_cyclone(pct_solids, rho_s))
    return round(d50, 2), sharpness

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
    - effet de densite : chaque type de particule a son propre d50 (Plitt, d50 ~ (rho_p - 1)^-0.5,
      d50_for_density) ; les mineraux denses coupent plus fin et partent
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

    def dens(m):
        if prop_lookup and m in prop_lookup:
            return float(prop_lookup[m].get("density", 2.65))
        return float(MINERAL_PROPERTIES.get(m, {}).get("density", 2.65))
    rho_s = 1.0 / sum(stream.modal[m] / 100.0 / dens(m) for m in stream.modal if stream.modal[m] > 0)
    # d50 de reference (silice) a la densite de pulpe effective, CV calcule avec la densite
    # reelle des solides ; chaque type de particule prend ensuite son propre d50.
    d50, sharp = cyclone_cutpoint(diameter_cm, pressure_kpa, sharpness, pct_solids=pct_eff,
                                  rho_s=rho_s)
    associations = stream.liberation.associations

    def pc(rho):
        d50_p = d50_for_density(d50, rho)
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
            d50_p = d50_for_density(d50, rho)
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
