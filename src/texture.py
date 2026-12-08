"""
Texture du minerai et liberation PAR CLASSE GRANULOMETRIQUE (Lot 3, B2), car la liberation
d'un mineral depend du rapport entre la taille de la particule et la taille de ses grains :
une particule bien plus petite que les grains est presque toujours pure, une particule bien
plus grosse est presque toujours mixte.

Loi retenue (phenomenologique, de type Gaudin, valeurs TYPES a caler sur MLA/QEMSCAN) :
    L_m(x) = 1 / (1 + (x / x50_m)^BETA)
    x50_m  = grain_m * (1 + ABUNDANCE_COEF * v_m)
- grain_m : taille de grain typique du mineral (mineral_properties.grain_um) ;
- v_m : fraction VOLUMIQUE du mineral dans le minerai, car un mineral abondant (la gangue)
  forme des particules pures meme grossieres, alors qu'un mineral disperse reste accole.
x50 est une propriete de la TEXTURE : elle est fixee a la definition de l'alimentation et
reste invariante au broyage ; c'est la PSD qui change, et donc la liberation moyenne.

Utilitaires par classe : tailles representatives d'un flux, PSD propre a chaque mineral,
liberation moyenne derivee des classes.
"""
import numpy as np

from size_classes import class_representative_sizes, DEFAULT_GRID_UM

BETA = 1.5               # raideur de la transition libre -> mixte (a caler)
ABUNDANCE_COEF = 4.0     # effet de l'abondance volumique sur la taille de liberation (a caler)


# ---------------------------------------------------------------- utilitaires par classe

def stream_grid(stream):
    if stream.size_grid is not None:
        return list(stream.size_grid)
    if stream.psd_curve is not None and len(stream.psd_curve) == len(DEFAULT_GRID_UM) + 1:
        return list(DEFAULT_GRID_UM)
    return None


def stream_sizes(stream):
    """Tailles representatives des classes du flux (um). Sans PSD : une classe unique a la
    taille mediane approchee (P80 / 2)."""
    grid = stream_grid(stream)
    if grid is None or stream.psd_curve is None:
        return np.array([max(stream.p80_um, 1.0) / 2.0])
    return np.asarray(class_representative_sizes(grid), dtype=float)


def n_classes(stream):
    return len(stream_sizes(stream))


def total_psd(stream):
    if stream.psd_curve is None:
        return np.array([1.0])
    return np.asarray(stream.psd_curve, dtype=float)


def mineral_psd(stream, mineral):
    """Distribution granulometrique propre au mineral (somme 1)."""
    if stream.mineral_psd and mineral in stream.mineral_psd:
        return np.asarray(stream.mineral_psd[mineral], dtype=float)
    return total_psd(stream)


def class_liberation(stream, mineral):
    """Liberation du mineral par classe (tableau). A defaut de classes : degre scalaire."""
    nc = n_classes(stream)
    cls = (stream.liberation.classes or {}).get(mineral)
    if cls is not None and len(cls) == nc:
        return np.asarray(cls, dtype=float)
    return np.full(nc, float(stream.liberation.degree.get(mineral, 1.0)))


def refresh_degree(stream):
    """Recalcule le degre de liberation scalaire (moyenne massique des classes)."""
    if not stream.liberation.classes:
        return stream
    for m in stream.modal:
        if m in stream.liberation.classes:
            w = mineral_psd(stream, m)
            L = class_liberation(stream, m)
            tot = w.sum()
            stream.liberation.degree[m] = float(np.dot(w, L) / tot) if tot > 0 else float(L.mean())
    return stream


# ---------------------------------------------------------------- loi de texture

def law(sizes, x50):
    return 1.0 / (1.0 + (np.asarray(sizes, dtype=float) / max(x50, 1e-6)) ** BETA)


def build_texture(modal, densities, grains, noise=None, rng=None):
    """Tailles de liberation x50 par mineral pour une mineralogie donnee.
    densities, grains : fonctions mineral -> densite / taille de grain.
    noise : ecart-type relatif (lognormal) optionnel, pour la variabilite des gisements."""
    vol = {m: p / densities(m) for m, p in modal.items() if p > 0}
    vtot = sum(vol.values()) or 1.0
    tex = {}
    for m in modal:
        v = vol.get(m, 0.0) / vtot
        x50 = grains(m) * (1.0 + ABUNDANCE_COEF * v)
        if noise and rng is not None:
            x50 *= float(np.exp(rng.normal(0.0, noise)))
        tex[m] = x50
    return tex


def apply_texture(stream):
    """Liberation par classe deduite de la texture (loi pure), puis degre moyen."""
    tex = stream.liberation.texture or {}
    sizes = stream_sizes(stream)
    stream.liberation.classes = {m: law(sizes, tex[m]) for m in stream.modal if m in tex}
    return refresh_degree(stream)


def calibrate_mineral(stream, mineral, target):
    """Ajuste la taille de liberation d'un mineral pour que sa liberation moyenne egale une
    mesure (MEB), car la mesure est plus fiable que la valeur type : ainsi la forme de la loi
    par classe est conservee et seule l'echelle x50 est calee (bissection sur log x50)."""
    target = float(np.clip(target, 1e-4, 1.0 - 1e-4))
    sizes = stream_sizes(stream)
    w = mineral_psd(stream, mineral)
    w = w / w.sum() if w.sum() > 0 else np.full(len(w), 1.0 / len(w))
    lo, hi = np.log(1e-2), np.log(1e7)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if np.dot(w, law(sizes, np.exp(mid))) < target:
            lo = mid
        else:
            hi = mid
    stream.liberation.texture = dict(stream.liberation.texture or {})
    stream.liberation.texture[mineral] = float(np.exp(0.5 * (lo + hi)))
    classes = dict(stream.liberation.classes or {})
    classes[mineral] = law(sizes, stream.liberation.texture[mineral])
    stream.liberation.classes = classes
    return refresh_degree(stream)


def regrind_classes(stream, old_sizes, old_classes, old_mpsd):
    """Liberation par classe apres broyage d'un flux deja en circuit : la loi de texture
    donne la liberation a chaque nouvelle taille, et l'on conserve l'ENRICHISSEMENT acquis
    (un concentre est plus libere que la loi) dans le rapport des parts non liberees :
    1 - L_new(x) = (1 - law(x)) * r, r = (1 - L_moy_avant) / (1 - law_moy_avant), r <= 1."""
    tex = stream.liberation.texture or {}
    sizes = stream_sizes(stream)
    classes = {}
    for m in stream.modal:
        if m not in tex:
            continue
        w_old = np.asarray(old_mpsd.get(m), dtype=float) if old_mpsd.get(m) is not None else None
        L_old = old_classes.get(m)
        law_old = law(old_sizes, tex[m])
        if w_old is None or L_old is None or w_old.sum() <= 0 or len(L_old) != len(law_old):
            r = 1.0
        else:
            w_old = w_old / w_old.sum()
            un_l = 1.0 - float(np.dot(w_old, L_old))
            un_law = 1.0 - float(np.dot(w_old, law_old))
            r = min(1.0, un_l / un_law) if un_law > 1e-12 else 1.0
        classes[m] = 1.0 - (1.0 - law(sizes, tex[m])) * r
    stream.liberation.classes = classes
    return refresh_degree(stream)


def overall(stream, mineral, per_class):
    """Valeur globale d'un taux par classe, ponderee par la PSD du mineral."""
    a = np.asarray(per_class, dtype=float)
    if a.ndim == 0:
        return float(a)
    w = mineral_psd(stream, mineral)
    tot = w.sum()
    return float(np.dot(w, a) / tot) if tot > 0 else float(a.mean())


def median_size(stream):
    """Taille mediane (P50, um) du flux, interpolee en log sur les tailles representatives."""
    sizes = stream_sizes(stream)
    if len(sizes) == 1:
        return float(sizes[0])
    psd = total_psd(stream)
    order = np.argsort(sizes)
    cum = np.cumsum(psd[order])
    return float(np.exp(np.interp(0.5, cum, np.log(sizes[order]))))


# Taille typique des grains d'or libre (um) : l'or natif libere est bien plus fin que la
# particule de minerai qui le contenait (valeur type, a caler).
AU_FREE_GRAIN_UM = 40.0


def gold_grain(stream):
    """Taille des grains d'or natif du flux (um), valeur type a defaut."""
    g = getattr(stream, "au_grain_um", None)
    return float(g) if g and g > 0 else AU_FREE_GRAIN_UM


def gold_particle_size(stream):
    """Taille d'une particule d'or libre : le grain, ou la particule si elle est plus petite."""
    return min(median_size(stream), gold_grain(stream))


def gold_liberation(stream):
    """Liberation moyenne de l'or natif : meme loi de texture que les mineraux, avec x50 = taille
    du grain d'or (l'or, tres minoritaire, n'a pas d'effet d'abondance), moyennee sur la
    granulometrie du flux. Pilote la repartition de l'or natif en classes de liberation et la
    part liberee de l'or de gangue."""
    sizes = stream_sizes(stream)
    w = total_psd(stream)
    w = w / w.sum() if w.sum() > 0 else np.full(len(w), 1.0 / len(w))
    return float(np.dot(w, law(sizes, gold_grain(stream))))


def set_uniform_liberation(stream, value, minerals=None):
    """Impose une liberation identique dans toutes les classes (tests, etudes de sensibilite)."""
    nc = n_classes(stream)
    classes = dict(stream.liberation.classes or {})
    for m in (minerals or stream.modal):
        classes[m] = np.full(nc, float(value))
        stream.liberation.degree[m] = float(value)
    stream.liberation.classes = classes
    return stream
