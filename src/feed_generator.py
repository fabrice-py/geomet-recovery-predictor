"""
feed_generator.py
Génération de flux d'alimentation synthétiques, car sans données nous devons
fabriquer nous-mêmes la matière première du modèle : ainsi le générateur part de la
minéralogie (tirée par une loi de Dirichlet qui garantit la fermeture à 100 %), puis
en déduit les teneurs par stœchiométrie, la libération et l'état de pulpe, avant
d'assembler le tout en objets Stream.

La logique reste séparée de la présentation, car c'est ce qui rend le cœur branchable
sur n'importe quelle interface : ainsi generate_feed renvoie des Stream, tandis que
streams_to_dataframe ne sert qu'à explorer.
"""

import numpy as np
import pandas as pd

from data_models import Stream, LiberationState
from mineralogy import ORE_PROFILES, assays_from_modal
from size_classes import DEFAULT_GRID_UM, make_psd_rosin_rammler, p80_from_psd
import gold as au
import texture as tx
from mineral_properties import MINERAL_PROPERTIES, DEFAULT_GRAIN_UM

# Bornes de l'echelle de finesse : P80 = P80_FINE_UM -> finesse 1 ; P80 = borne max de la grille
# -> finesse 0. Une SEULE loi pour le generateur, apply_p80, le rebroyage et les mineraux custom,
# car des echelles differentes donnaient des liberations differentes pour un meme P80.
P80_FINE_UM = 45.0


def _density(m, mineral_props=None):
    if mineral_props and m in mineral_props:
        return float(mineral_props[m].get("density", 2.65))
    return float(MINERAL_PROPERTIES.get(m, {}).get("density", 2.65))


def _grain(m, mineral_props=None):
    if mineral_props and m in mineral_props and mineral_props[m].get("grain_um"):
        return float(mineral_props[m]["grain_um"])
    return float(MINERAL_PROPERTIES.get(m, {}).get("grain_um", DEFAULT_GRAIN_UM))


def fineness_from_p80(p80, grid=None):
    """Finesse de broyage (0 grossier - 1 fin) normalisee sur la grille ETENDUE."""
    grid_max = max(grid if grid is not None else DEFAULT_GRID_UM)
    f = 1.0 - (float(p80) - P80_FINE_UM) / (grid_max - P80_FINE_UM)
    return float(np.clip(f, 0.0, 1.0))


def liberation_law(p80, grid=None):
    """Degre de liberation moyen predit par la finesse (loi commune a tout le code)."""
    return float(np.clip(0.55 + 0.35 * fineness_from_p80(p80, grid), 0.0, 1.0))

def generate_feed(profile_name="polymetallic_refractory_au", n_samples=500, seed=42, feed_tph=100.0, assay_noise_pct=0.0, grid=None):
    """
    Génération de n flux d'alimentation pour un profil donné, car chaque flux doit
    être un échantillon cohérent : ainsi on tire d'abord la minéralogie, puis on en
    dérive les teneurs, la libération et la pulpe.
    """
    # Grille granulometrique active, car l'utilisateur peut la redefinir : ainsi on genere
    # les PSD sur SA grille, en retombant sur la grille par defaut si rien n'est fourni.
    if grid is None:
        grid = DEFAULT_GRID_UM
    if profile_name not in ORE_PROFILES:
        raise ValueError(f"Profil inconnu : {profile_name}. "
                         f"Choix possibles : {list(ORE_PROFILES)}")

    profile = ORE_PROFILES[profile_name]
    minerals = profile["minerals"]
    rng = np.random.default_rng(seed)

    # Tirage de la finesse de broyage P80, car elle conditionne la libération : ainsi
    # un P80 faible (broyage fin) se traduira plus bas par une meilleure libération.
    p80 = np.clip(rng.normal(150, 45, n_samples), 45, 300)
    # Normalisation de 0 (grossier) a 1 (fin) sur la grille etendue (loi commune).
    fineness = np.array([fineness_from_p80(v, grid) for v in p80])

    # Tirage de la minéralogie modale par une loi de Dirichlet, car elle garantit
    # d'office que les proportions somment à 100 % (contrainte de fermeture).
    modal_matrix = rng.dirichlet(profile["modal_alpha"], size=n_samples) * 100.0

    # Variation réaliste du % solides de la pulpe autour d'une valeur d'alimentation.
    pct_solids = np.clip(rng.normal(35, 3, n_samples), 20, 50)

    # Préparation de l'or si le profil en contient, car sa part réfractaire dépendra
    # des sulfures hôtes : ainsi on repère leurs indices une fois pour toutes.
    gold = profile.get("gold_bearing", False)
    if gold:
        au_lo, au_hi = profile["au_gt_range"]
        au_gt = rng.uniform(au_lo, au_hi, n_samples)
        host_idx = [minerals.index(h) for h in profile["au_hosts"]]

    streams = []
    for i in range(n_samples):
        # Assemblage de la minéralogie modale de l'échantillon i sous forme de dict.
        modal = {m: float(modal_matrix[i, j])
                 for j, m in enumerate(minerals)}

        # Reconstruction des teneurs élémentaires par stœchiométrie (minéral -> élément).
        assays = assays_from_modal(modal)

        # Ajout d'un bruit analytique sur les teneurs, car aucune mesure XRF n'est
        # parfaite : ainsi on simule l'incertitude de l'instrument (bruit relatif,
        # gaussien) sans jamais toucher à la minéralogie, qui reste la vérité physique.
        if assay_noise_pct > 0:
            assays = {el: round(max(0.0, v * (1 + rng.normal(0, assay_noise_pct / 100))), 3)
                      for el, v in assays.items()}
            
        # Texture (Lot 3) : taille de liberation par mineral (taille de grain type x effet de
        # l'abondance), avec une variabilite lognormale de 10 % propre a chaque echantillon.
        texture = tx.build_texture(modal, _density, _grain, noise=0.10, rng=rng)
        liberation = LiberationState(degree={m: 1.0 for m in minerals}, texture=texture)

        # PSD initiale construite par Rosin-Rammler a partir du P80 tire, car la PSD est
        # desormais la verite granulometrique : ainsi le P80 stocke est DERIVE de la PSD
        # (coherence), et le broyeur/cyclone pourront manipuler la distribution.
        psd_i = make_psd_rosin_rammler(grid, float(p80[i]), m=1.0)
        p80_derived = p80_from_psd(grid, psd_i)
        stream = Stream(
            name=f"{profile_name}_feed_{i + 1}",
            solids_tph=feed_tph,
            modal=modal,
            liberation=liberation,
            p80_um=round(float(p80_derived), 1),
            psd_curve=psd_i,
            pct_solids_mass=round(float(pct_solids[i]), 1),
            assays=assays,
            size_grid=list(grid),
        )
        tx.apply_texture(stream)   # liberation par classe + degre moyen
# On memorise le profil dans le flux, car recalculer la liberation/l'or selon un
        # nouveau P80 (via apply_p80) exige de connaitre les hotes de l'or et les fractions :
        # ainsi le flux devient autonome.
        stream.profile_name = profile_name
        # Ajout de l'or réfractaire à part, car il ne provient pas de la stœchiométrie
        # des minéraux : ainsi sa part piégée croît avec les sulfures hôtes et avec un
        # broyage grossier, et le reste constitue l'or libre récupérable.
        
        if gold:
            host_modal = sum(modal_matrix[i, j] for j in host_idx)
            host_norm = np.clip(host_modal / 5.0, 0, 1)
            refractory = float(np.clip(
                0.25 + 0.50 * host_norm + 0.20 * (1 - fineness[i])
                + rng.normal(0, 0.05), 0, 0.95))
            total_au = float(au_gt[i])
            # Or dans les sulfures (part refractaire), car pige dans pyrite/arseno : ainsi
            # il suivra la flottation de ses hotes.
            au_sulfide = total_au * refractory
            # La part non-sulfures se scinde en natif (gravimetrie) et gangue (recuperable
            # seulement si le broyage libere), selon les fractions du profil.
            nf = profile.get("au_native_frac", 1.0)
            gf = profile.get("au_gangue_frac", 0.0)
            denom = nf + gf if (nf + gf) > 1e-9 else 1.0
            non_sulfide = total_au * (1 - refractory)
            au_native = non_sulfide * nf / denom
            au_gangue = non_sulfide * gf / denom
            # L'or de la gangue n'est effectivement recuperable qu'a hauteur de la finesse
            # de broyage, car il faut liberer le grain : ainsi broyage grossier -> ~0.
            # Liberation de l'or selon la taille de ses grains (texture), car un grain d'or ne
            # se libere qu'une fois la particule ramenee a sa taille.
            stream.au_grain_um = float(profile.get("au_grain_um", tx.AU_FREE_GRAIN_UM))
            l_au = tx.gold_liberation(stream)
            au_gangue_recoverable = au_gangue * l_au

            comp = {"sulfide": au_sulfide,
                    "gangue_recoverable": au_gangue_recoverable,
                    "gangue_locked": au_gangue - au_gangue_recoverable}
            # Distribution de LIBERATION de l'or natif (3 classes selon la finesse), car un
            # grain mal degage se recupere mal en gravite.
            comp.update(au.split_native(au_native, l_au))
            au.write(stream.assays, comp)

        streams.append(stream)

    return streams


def streams_to_dataframe(streams):
    """
    Mise à plat d'une liste de Stream en DataFrame, car les objets circulent bien mais
    s'explorent mal : ainsi ce tableau ne sert qu'aux statistiques et aux figures, et
    jamais au calcul lui-même.
    """
    rows = []
    for s in streams:
        row = {"name": s.name, "p80_um": s.p80_um, "pct_solids": s.pct_solids_mass,
               "liberation_moy": round(s.liberation.mean_liberation(), 3)}
        row.update(s.assays)
        rows.append(row)
    return pd.DataFrame(rows)

def apply_p80(stream, p80, grid=None, psd=None, mineral_props=None):
    """
    Definit la finesse d'une ALIMENTATION : PSD (Rosin-Rammler pour le P80 vise, ou PSD
    imposee `psd`), liberation PAR CLASSE deduite de la texture (construite depuis la
    mineralogie et les tailles de grain si absente), et, pour un profil aurifere, deportement
    de l'or selon le profil. Associations MEB et texture conservees. Modifie le flux en place.
    Pour un flux deja en circuit (rebroyage), le broyeur utilise texture.regrind_classes.
    """
    if grid is None:
        grid = DEFAULT_GRID_UM
    grid_max = max(grid)
    if psd is not None:
        stream.psd_curve = [float(v) for v in psd]
    else:
        p80 = float(np.clip(p80, 10, grid_max))
        stream.psd_curve = make_psd_rosin_rammler(grid, p80, m=1.0)
    stream.size_grid = list(grid)
    stream.mineral_psd = None          # alimentation : tous les mineraux suivent la PSD
    p80_eff = p80_from_psd(grid, stream.psd_curve)
    fineness = fineness_from_p80(p80_eff, grid)
    stream.p80_um = round(p80_eff, 1)

    texture = stream.liberation.texture
    if not texture or any(m not in texture for m in stream.modal):
        texture = tx.build_texture(stream.modal, lambda m: _density(m, mineral_props),
                                   lambda m: _grain(m, mineral_props))
    stream.liberation = LiberationState(degree={m: 1.0 for m in stream.modal},
                                        associations=stream.liberation.associations,
                                        texture=dict(texture))
    tx.apply_texture(stream)
    stream.flot_bins = None

    profile_name = getattr(stream, "profile_name", None)
    if profile_name is None or profile_name not in ORE_PROFILES:
        return stream
    profile = ORE_PROFILES[profile_name]
    if not profile.get("gold_bearing", False):
        return stream
    total_au = stream.assays.get("Au_gt", 0.0)
    if total_au <= 1e-9:
        return stream

    # Part refractaire selon les hotes et la finesse (deportement du PROFIL, alimentation).
    host_modal = sum(stream.modal.get(h, 0.0) for h in profile["au_hosts"])
    host_norm = float(np.clip(host_modal / 5.0, 0, 1))
    refractory = float(np.clip(0.25 + 0.50 * host_norm + 0.20 * (1 - fineness), 0, 0.95))
    nf = profile.get("au_native_frac", 1.0)
    gf = profile.get("au_gangue_frac", 0.0)
    denom = nf + gf if (nf + gf) > 1e-9 else 1.0
    non_sulfide = total_au * (1 - refractory)
    au_native = non_sulfide * nf / denom
    au_gangue = non_sulfide * gf / denom
    if not getattr(stream, "au_grain_um", None):
        stream.au_grain_um = float(profile.get("au_grain_um", tx.AU_FREE_GRAIN_UM))
    l_au = tx.gold_liberation(stream)
    comp = {"sulfide": total_au * refractory,
            "gangue_recoverable": au_gangue * l_au,
            "gangue_locked": au_gangue * (1 - l_au)}
    comp.update(au.split_native(au_native, l_au))
    au.write(stream.assays, comp)
    return stream


def regrind_update(stream, p80_old, p80_new, grid=None, liberation=True):
    """
    Met a jour liberation et or d'un flux DEJA en circuit apres broyage (la PSD a deja ete
    calculee par le broyeur), car il faut partir de l'etat REEL du flux et non du profil :
    - liberation : la part non liberee de chaque mineral decroit dans le rapport predit par la
      loi, 1-L_new = (1-L_old) * (1-law(p80_new)) / (1-law(p80_old)) ; ainsi les ecarts entre
      mineraux (mesures MEB, bruit) sont conserves et un broyeur ne fait que liberer ;
    - associations MEB conservees ;
    - or : totaux par famille conserves, re-repartition interne (gold.regrind).
    """
    if grid is None:
        grid = DEFAULT_GRID_UM
    if not liberation:   # liberation deja traitee par classe (texture) : seul l'or est mis a jour
        if au.has_gold(stream.assays):
            au.write(stream.assays, au.regrind(au.components(stream.assays),
                                               tx.gold_liberation(stream)))
        return stream
    law_old = liberation_law(p80_old, grid)
    law_new = liberation_law(p80_new, grid)
    ratio = (1.0 - law_new) / (1.0 - law_old) if law_old < 1.0 else 1.0
    ratio = min(1.0, ratio)
    degree = {m: float(np.clip(1.0 - (1.0 - stream.liberation.degree.get(m, law_old)) * ratio, 0, 1))
              for m in stream.modal}
    stream.liberation = LiberationState(degree=degree, classes=stream.liberation.classes,
                                        associations=stream.liberation.associations)
    if au.has_gold(stream.assays):
        comp = au.regrind(au.components(stream.assays), fineness_from_p80(p80_new, grid))
        au.write(stream.assays, comp)
    return stream


def liberation_from_p80(p80, grid=None):
    """Degre de liberation moyen deduit du P80 (meme loi que les profils, grille etendue)."""
    return round(liberation_law(float(np.clip(p80, 10, max(grid or DEFAULT_GRID_UM))), grid), 3)

if __name__ == "__main__":
    # Génération des deux profils, car on veut vérifier que l'architecture tient sur
    # le cas simple (fer) comme sur le cas complexe (polymétallique).
    for name in ORE_PROFILES:
        print(f"\n===== Profil : {name} =====")
        streams = generate_feed(profile_name=name, n_samples=500, assay_noise_pct=2.0)

        # Affichage de deux flux, car un contrôle à l'oeil complète les statistiques.
        for s in streams[:2]:
            print(s.summary())

        # Statistiques des teneurs, car c'est là qu'on juge le réalisme des ordres
        # de grandeur (Cu autour de 1 %, SiO2 dominant, etc.).
        df = streams_to_dataframe(streams)
        assay_cols = [c for c in df.columns
                      if c not in ("name", "p80_um", "pct_solids", "liberation_moy")]
        print("\nStatistiques des teneurs :")
        print(df[assay_cols].describe().round(2).to_string())