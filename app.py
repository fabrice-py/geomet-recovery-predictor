"""
app.py
Interface web du simulateur geometallurgique (Streamlit), multilingue FR/EN.

Un selecteur de langue en haut de la barre laterale bascule tous les textes via i18n.t().
Onglet unique : minerai (profil / base / mineraux custom), separation simple ou circuit,
tableau de performance (recuperations massique et metallurgique), puis courbes teneur-
recuperation et cinetique de flottation, coherentes avec le point simule.

L'interface habille la logique de src/ (principe logique/presentation separe).
"""

import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "src"))

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import streamlit as st

from i18n import t, LANGUAGES, param_label, option_label, route_label, profile_label
from feed_generator import generate_feed, apply_p80, liberation_from_p80
from mineralogy import ORE_PROFILES, MINERALS, assays_from_modal
from mineral_properties import MINERAL_PROPERTIES, DEFAULT_GRAIN_UM
from data_models import Stream, LiberationState
from separation import SeparationUnit, SEPARATION_SPECS, separate
from laws_gravity import gravity_recovery, gravity_cutpoint, gold_gravity_recovery
from laws_magnetic import magnetic_recovery, magnetic_cutpoint
from laws_flotation import flotation_recovery, gold_flotation_recovery
from circuit_cu_zn import run_differential_circuit
from flowsheet_diagram import collect_flowsheet_data, series_flowsheet_data
from geomet_curves import (performance_row, grade_recovery_simple, grade_recovery_circuit, kinetics_curve, metal_recovery)


XRF_ELEMENTS = [
    "Fe", "Cu", "Zn", "Pb", "Au", "Ag", "Ni", "Co", "Sn", "W", "Mn", "Ti", "Cr", "V",
    "U", "Mo", "SiO2", "Al2O3", "CaO", "MgO", "K", "Na", "P", "S", "As", "Sb", "Bi", "F",
]
import unicodedata

def _normalize_name(name):
    """Normalise un nom de phase pour la reconnaissance tolerante, car l'utilisateur peut
    ecrire 'Hematite', 'hematite' ou 'HEMATITE' : ainsi on compare sans casse ni accents."""
    s = str(name).strip().lower()
    # Retire les accents.
    s = "".join(c for c in unicodedata.normalize("NFD", s)
                if unicodedata.category(c) != "Mn")
    return s

def adaptive_step(vmin, vmax):
    """Pas de saisie adapte a l'etendue de la plage, car un champ de saisie a grande plage
    (energie, F80) merite un pas grossier tandis qu'une petite plage (pH, comblement) merite
    un pas fin : ainsi la saisie reste pratique quelle que soit l'echelle du parametre."""
    etendue = float(vmax) - float(vmin)
    if etendue <= 5.0:
        return 0.1
    if etendue <= 100.0:
        return 1.0
    return 10.0

# Table de correspondance nom normalise -> cle technique de la base, construite une fois.
_MINERAL_LOOKUP = {_normalize_name(k): k for k in MINERALS.keys()}

def recognize_phase(name):
    """Renvoie la cle technique d'une phase de la base si le nom saisi correspond (tolerant),
    sinon None. Le nom AFFICHE reste celui de l'utilisateur ; on ne s'en sert qu'en coulisse."""
    return _MINERAL_LOOKUP.get(_normalize_name(name))
MAGNETIC_CATEGORIES = ["ferromagnetique", "paramagnetique",
                       "paramagnetique_faible", "diamagnetique"]

CIRCUIT_TEMPLATES = {
    "Vierge (2 etages)": pd.DataFrame([
        {"name": "Etage 1", "collector_gpt": 100.0, "pulp_ph": 9.0,
         "depressed_minerals": "", "activated_minerals": ""},
        {"name": "Etage 2", "collector_gpt": 100.0, "pulp_ph": 10.0,
         "depressed_minerals": "", "activated_minerals": ""},
    ]),
    "Differentiel Cu -> Zn": pd.DataFrame([
        {"name": "Cu", "collector_gpt": 100.0, "pulp_ph": 9.0,
         "depressed_minerals": "sphalerite", "activated_minerals": ""},
        {"name": "Zn", "collector_gpt": 120.0, "pulp_ph": 10.5,
         "depressed_minerals": "", "activated_minerals": "sphalerite"},
    ]),
    "Differentiel Pb -> Cu -> Zn": pd.DataFrame([
        {"name": "Pb", "collector_gpt": 80.0, "pulp_ph": 8.5,
         "depressed_minerals": "sphalerite, chalcopyrite, pyrite_co", "activated_minerals": ""},
        {"name": "Cu", "collector_gpt": 100.0, "pulp_ph": 9.5,
         "depressed_minerals": "sphalerite, pyrite_co", "activated_minerals": ""},
        {"name": "Zn", "collector_gpt": 120.0, "pulp_ph": 10.5,
         "depressed_minerals": "", "activated_minerals": "sphalerite"},
    ]),
}

SWEEP_PARAMS = {
    "shaking_table": ["deck_slope_deg", "stroke_freq_hz", "wash_water_lpm"],
    "spiral": ["splitter_pos", "feed_rate_tph"],
    "falcon": ["rotation_g", "fluid_water_lpm"],
    "magnetic": ["field_tesla", "drum_speed_rpm"],
    "flotation": ["collector_gpt", "pulp_ph", "residence_min"],
}
GRAVITY_ROUTES = ("shaking_table", "spiral", "falcon")

st.set_page_config(page_title="Simulateur geometallurgique", layout="wide")

# ----- Selecteur de langue, tout en haut de la sidebar, car il pilote tous les textes :
# ainsi on lit la langue avant d'afficher quoi que ce soit d'autre. -----
lang_label = st.sidebar.selectbox("Language / Langue", options=list(LANGUAGES.keys()))
lang = LANGUAGES[lang_label]

st.title(t("app_title", lang))
st.caption(t("app_caption", lang))
# Grille granulometrique active du flowsheet, car l'utilisateur peut la redefinir : ainsi
# toutes les PSD sont generees sur SA grille (initialisee a la grille par defaut).
from size_classes import DEFAULT_GRID_UM
if "grid" not in st.session_state:
    st.session_state["grid"] = list(DEFAULT_GRID_UM)

def parse_associations(text):
    """Parse une saisie d'associations 'mineral:fraction, mineral:fraction' en dict pondere,
    car l'utilisateur decrit avec quoi un mineral est associe et dans quelles proportions :
    ainsi 'quartz:0.6, chalcopyrite:0.4' -> {'quartz': 0.6, 'chalcopyrite': 0.4}. Les
    fractions sont normalisees a 1 par la physique. Tolere aussi 'quartz' seul (-> 1.0)."""
    text = str(text).strip()
    if not text or text.lower() == "nan":
        return None
    result = {}
    for part in text.split(","):
        part = part.strip()
        if not part:
            continue
        if ":" in part:
            name, _, frac = part.partition(":")
            name = name.strip()
            try:
                result[name] = float(frac.strip())
            except (ValueError, TypeError):
                result[name] = 1.0   # fraction illisible -> poids par defaut
        else:
            result[part] = 1.0        # mineral seul sans fraction -> poids 1
    return result if result else None

# ============================ FONCTIONS PARTAGEES ============================
def apply_unit_ui(stream, unit, prop_lookup=None, assay_func=None,
                  direct_d50=None, direct_ep=None):
    """Separation pour l'interface : delegue a apply_unit (meme physique que les circuits :
    population de particules, etat de flottabilite, bilan eau), avec la coupure gravimetrique
    imposee si l'utilisateur l'a fixee directement."""
    from circuit import apply_unit
    cut = (direct_d50, direct_ep) if direct_d50 is not None else None
    return apply_unit(stream, unit, prop_lookup=prop_lookup, assay_func=assay_func,
                      cut_override=cut)


def parse_minerals(cell):
    if cell is None or (isinstance(cell, float) and pd.isna(cell)):
        return []
    return [m.strip() for m in str(cell).split(",") if m.strip()]


def editor_to_stage_configs(df):
    configs = []
    for _, r in df.iterrows():
        name = str(r.get("name", "")).strip()
        if not name:
            continue
        configs.append({
            "name": name,
            "collector_gpt": float(pd.to_numeric(r.get("collector_gpt"), errors="coerce") or 100.0),
            "pulp_ph": float(pd.to_numeric(r.get("pulp_ph"), errors="coerce") or 9.0),
            "depressed_minerals": parse_minerals(r.get("depressed_minerals")),
            "activated_minerals": parse_minerals(r.get("activated_minerals")),
        })
    return configs


def perf_table(feed, streams_named, element):
    rows = []
    for name, s in streams_named:
        r = performance_row(feed, s, element)
        # Maquillage des en-tetes : libelles lisibles, dynamiques selon le metal suivi, car
        # les cles techniques (teneur_Fe_%...) ne sont pas presentables : ainsi on affiche
        # des noms propres sans changer les valeurs.
        unite = "g/t" if element == "Au" else "%"
        rows.append({
            t("product", lang): name,
            t("perf_mass_tph", lang): r.get("masse_tph"),
            t("perf_mass_recovery", lang): r.get("recup_massique_%"),
            t("perf_grade", lang, el=element, u=unite): r.get(f"teneur_{element}_%"),
            t("perf_metal_recovery", lang, el=element): r.get(f"recup_metal_{element}_%"),
        })
    st.dataframe(rows, use_container_width=True)


def plot_grade_recovery(points, element, sweep_param, title, sweep_label=None):
    reco = [p["recup_metal_%"] for p in points]
    grade = [p["teneur_%"] for p in points]
    vals = [p["param"] for p in points]

    amp_reco = max(reco) - min(reco) if reco else 0.0
    amp_grade = max(grade) - min(grade) if grade else 0.0
    mean_reco = (sum(reco) / len(reco)) if reco else 1.0
    mean_grade = (sum(grade) / len(grade)) if grade else 1.0
    rel_reco = amp_reco / mean_reco if mean_reco > 1e-9 else 0.0
    rel_grade = amp_grade / mean_grade if mean_grade > 1e-9 else 0.0
    if rel_reco < 0.005 and rel_grade < 0.005:
        st.warning(t("flat_warning", lang, el=element, p=sweep_param,
                     ar=amp_reco, ag=amp_grade))

    fig, ax = plt.subplots(figsize=(6, 3.5))
    ax.plot(reco, grade, "o-", color="#C62828", lw=2, markersize=6)
    for r, g, v in zip(reco, grade, vals):
        ax.annotate(f"{v:.1f}", (r, g), fontsize=7, alpha=0.6,
                    textcoords="offset points", xytext=(4, 4))
    ax.set_xlabel(t("recovery_axis", lang, el=element))
    grade_unit = "g/t" if element == "Au" else "%"
    ax.set_ylabel(f"{t('grade_axis', lang, el=element)}".replace("(%)", f"({grade_unit})"))
    ax.set_title(title)
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    st.pyplot(fig)

    st.subheader(t("curve_points", lang))
    col_param = sweep_label if sweep_label else sweep_param
    st.dataframe([{col_param: p["param"], t("col_recov", lang): p["recup_metal_%"],
                   t("col_grade", lang): p["teneur_%"], t("col_mass", lang): p["recup_massique_%"]}
                  for p in points], use_container_width=True)

def plot_psd(grid, psd, p80, mode, lang):
    """Trace la PSD, car l'utilisateur doit VOIR la granulometrie : en mode 'freq' un
    histogramme (masse par classe, ou est la matiere), en mode 'cum' la courbe de passant
    cumule (representation standard ou l'on lit le P80)."""
    from size_classes import class_labels, class_representative_sizes
    labels = class_labels(grid)
    fig, ax = plt.subplots(figsize=(7, 5))
    if mode == "cum":
        # Passant cumule : somme des classes plus fines, en fonction de la taille.
        # On construit (taille de borne, passant sous cette borne).
        sizes = list(grid)
        passing = [sum(psd[i + 1:]) * 100.0 for i in range(len(grid))]
        # Trie par taille croissante pour une courbe lisible.
        pairs = sorted(zip(sizes, passing))
        xs = [p[0] for p in pairs]
        ys = [p[1] for p in pairs]
        ax.plot(xs, ys, "o-", color="#c0392b", linewidth=2)
        ax.axhline(80, color="gray", linestyle="--", linewidth=1)
        ax.axvline(p80, color="gray", linestyle="--", linewidth=1)
        ax.set_xscale("log")
        # Recadrage de l'axe X sur la plage utile, car les longs plateaux (0% cote grossier,
        # 100% cote fin) n'apportent rien : ainsi on limite l'axe aux tailles de grille reellement
        # concernees par de la matiere, sans toucher aux donnees (lecture du P80 preservee).
        seuil_c = 0.001
        # On borne sur les tailles de GRILLE (len = len(grid)) ou il reste de la masse au-dessus
        # ou en dessous : une taille de grille est "utile" si de la matiere existe autour d'elle.
        tailles_utiles = [grid[k] for k in range(len(grid))
                          if sum(psd[k + 1:]) > seuil_c and sum(psd[k + 1:]) < 1.0 - seuil_c]
        if tailles_utiles:
            ax.set_xlim(min(tailles_utiles) / 1.5, max(tailles_utiles) * 1.5)
        ax.set_xlabel(t("psd_size_axis", lang))
        ax.set_ylabel(t("psd_passing_axis", lang))
        ax.set_title(t("psd_cum_title", lang, p80=p80))
    else:
        # Histogramme frequentiel : % de masse par classe. Recadrage automatique sur les classes
        # REELLEMENT peuplees, car les classes vides (grosses tailles apres broyage fin, ou fines
        # absentes d'une alimentation grossiere) n'apportent aucune information et ecrasent la
        # partie utile : ainsi on rogne aux deux bouts en gardant une classe de marge.
        seuil = 0.001   # 0.1% : en dessous, la barre est invisible a l'oeil.
        peuplees = [k for k in range(len(psd)) if psd[k] > seuil]
        if peuplees:
            i_min = max(0, peuplees[0] - 1)               # une classe de marge cote grossier
            i_max = min(len(psd) - 1, peuplees[-1] + 1)   # une classe de marge cote fin
        else:
            i_min, i_max = 0, len(psd) - 1                # tout vide (cas limite) : garder tout
        pct = [x * 100.0 for x in psd[i_min:i_max + 1]]
        sub_labels = labels[i_min:i_max + 1]
        ax.bar(range(len(sub_labels)), pct, color="#c0392b")
        ax.set_xticks(range(len(sub_labels)))
        ax.set_xticklabels(sub_labels, rotation=45, ha="right", fontsize=8)
        ax.set_xlabel(t("psd_class_axis", lang))
        ax.set_ylabel(t("psd_massfrac_axis", lang))
        ax.set_title(t("psd_freq_title", lang, p80=p80))
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    st.pyplot(fig, use_container_width=False)
# ============================ SIDEBAR : MINERAI ============================
st.sidebar.header(t("ore_header", lang))
feed_tph = st.sidebar.number_input(t("feed_rate", lang),
                                   min_value=1.0, max_value=10000.0, value=100.0, step=10.0)
# % solides de l'alimentation (bilan eau, Lot 2) : une pulpe d'usine est a ~30-40 %, un minerai
# concasse qui alimente un broyeur a ~95-97 %. Les appareils diluent jusqu'a leur consigne mais
# ne peuvent pas epaissir : une alimentation trop diluee les fait travailler a sa densite reelle.
feed_pct_solids = st.sidebar.number_input(t("feed_pct_solids", lang), min_value=5.0,
                                          max_value=100.0, value=35.0, step=5.0,
                                          help=t("feed_pct_solids_help", lang))
mode_minerai = st.sidebar.radio(
    t("mode", lang),
    [t("mode_profile", lang), t("mode_base", lang), t("mode_custom", lang)])

profile_name = None
au_grain_um = None
custom_modal = None
use_custom_minerals = False

if mode_minerai == t("mode_profile", lang):
    # On affiche des libelles lisibles mais on garde la CLE technique pour le calcul, car la
    # logique du modele s'appuie sur la cle : ainsi presentation et technique restent decouplees.
    profile_keys = list(ORE_PROFILES.keys())
    profile_disp = [profile_label(k, lang) for k in profile_keys]
    picked_profile = st.sidebar.selectbox(t("profile", lang), options=profile_disp)
    profile_name = profile_keys[profile_disp.index(picked_profile)]
    # Taille des grains d'or natif (profils auriferes) : pilote la liberation de l'or et son
    # comportement en gravite, flottation et cyclone. Valeur type du profil par defaut.
    if ORE_PROFILES[profile_name].get("gold_bearing"):
        au_grain_um = st.sidebar.number_input(
            t("au_grain", lang), min_value=1.0, max_value=2000.0,
            value=float(ORE_PROFILES[profile_name].get("au_grain_um", 40.0)), step=5.0,
            help=t("au_grain_help", lang), key=f"au_grain_{profile_name}")

elif mode_minerai == t("mode_base", lang):
    st.sidebar.markdown("**" + t("compose_base", lang) + "**")
    custom_modal = {}
    for mineral in MINERALS.keys():
        pct = st.sidebar.number_input(mineral, min_value=0.0, max_value=100.0, value=0.0, step=0.5)
        if pct > 0:
            custom_modal[mineral] = pct
    total_saisi = sum(custom_modal.values())
    if total_saisi == 0:
        st.sidebar.warning(t("add_phase_warn", lang))
    elif abs(total_saisi - 100.0) < 0.01:
        st.sidebar.success(t("total_ok", lang, v=total_saisi))
    else:
        st.sidebar.info(t("total_renorm", lang, v=total_saisi))
else:
    use_custom_minerals = True
    st.sidebar.markdown("**" + t("custom_minerals_label", lang) + "**")
    st.sidebar.caption(t("custom_minerals_caption", lang))

p80 = st.sidebar.number_input(t("f80", lang), min_value=10.0, max_value=3000.0,
                              value=150.0, step=10.0)

# ============================ SIDEBAR : METAL D'INTERET ============================
st.sidebar.header(t("metal_header", lang))
# Le metal global n'a de sens qu'en separation simple (un seul etage, un seul metal). En
# flottation differentielle et en circuit multi-voies, plusieurs metaux sont vises (chaque
# etage/voie a son metal cible) : ainsi on grise le selecteur global dans ces deux modes pour
# lever l'ambiguite, tout en gardant une valeur de repli. On lit directement le radio via sa key
# (disponible des le rerun courant), ce qui evite tout decalage.
_mode_courant = st.session_state.get("traitement_radio", t("process_simple", lang))
_griser_metal = _mode_courant in (t("process_circuit", lang), t("process_multi", lang))
_metaux_opts = ["Fe", "Cu", "Zn", "Pb", "SiO2", "Au", "Ag", "Sn", "Ni", "Co", "As", "S"]
if _griser_metal:
    element = st.sidebar.selectbox(t("metal_followed", lang), options=_metaux_opts,
                                   disabled=True, help=t("metal_multi_help", lang))
    st.sidebar.caption(t("metal_multi_note", lang))
else:
    element = st.sidebar.selectbox(t("metal_followed", lang), options=_metaux_opts)

# ============================ SIDEBAR : TRAITEMENT ============================
st.sidebar.header(t("process_header", lang))
traitement = st.sidebar.radio(t("process_type", lang),
                              [t("process_simple", lang), t("process_circuit", lang),
                               t("process_multi", lang)], key="traitement_radio")
is_circuit = (traitement == t("process_circuit", lang))
is_multi = (traitement == t("process_multi", lang))
# On memorise le mode des maintenant (pas seulement au lancement), car le selecteur metal en
# haut de la sidebar lit cette valeur au cycle suivant pour se griser en multi-voies.
st.session_state["is_multi"] = is_multi

unit_type = None
settings = {}
template_name = None

if not is_circuit and not is_multi:
    st.sidebar.subheader(t("sep_route", lang))
    voies = ["shaking_table", "spiral", "falcon", "magnetic", "flotation", "ball_mill", "hydrocyclone"]
    display_voies = [route_label(v, lang) for v in voies]
    picked_voie = st.sidebar.selectbox(t("unit_type", lang), options=display_voies)
    unit_type = voies[display_voies.index(picked_voie)]
    st.sidebar.subheader(t("machine_settings", lang))
    cut_mode = "machine"   # par defaut : reglages machine
    direct_d50 = None
    direct_ep = None
    if unit_type in GRAVITY_ROUTES:
        # Choix du mode de reglage, car un concentrateur gravimetrique peut se piloter par
        # ses reglages machine OU par une coupure imposee : ainsi l'utilisateur choisit.
        cut_mode_label = st.sidebar.radio(
            t("cut_mode", lang),
            [t("cut_mode_machine", lang), t("cut_mode_direct", lang)])
        cut_mode = "direct" if cut_mode_label == t("cut_mode_direct", lang) else "machine"

    if cut_mode == "direct":
        # Coupure imposee : l'utilisateur fixe d50 (densite de partage) et Ep (nettete).
        direct_d50 = st.sidebar.number_input(t("d50_label", lang), min_value=1.5,
                                             max_value=20.0, value=5.0, step=0.1)
        direct_ep = st.sidebar.number_input(t("ep_label", lang), min_value=0.05,
                                            max_value=1.0, value=0.35, step=0.05)
    else:
        # Traitement special du broyeur : materiau lu en premier, Wi grise et cale sur le preset
        # (comme en multi-voies), car choisir un materiau impose sa durete. On collecte d'abord le
        # materiau, on affiche le Wi (desactive si preset), puis on genere le reste des reglages.
        if unit_type == "ball_mill":
            import population_grinding as pg
            mat_rule = SEPARATION_SPECS["ball_mill"]["materiau"]
            mat_choices = mat_rule["choices"]
            mat_disp = [option_label(c, lang) for c in mat_choices]
            idx_mat = mat_choices.index(mat_rule["default"])
            pick_mat = st.sidebar.selectbox(param_label("materiau", lang), options=mat_disp,
                                            index=idx_mat, key="simple_materiau")
            materiau_s = mat_choices[mat_disp.index(pick_mat)]
            settings["materiau"] = materiau_s
            wi_preset = pg.material_work_index(materiau_s)
            wi_rule = SEPARATION_SPECS["ball_mill"]["work_index"]
            if wi_preset is not None:
                st.sidebar.number_input(param_label("work_index", lang), value=float(wi_preset),
                                        disabled=True, key=f"simple_wi_locked_{materiau_s}",
                                        help=t("wi_locked_help", lang))
                settings["work_index"] = wi_preset
            else:
                vmin, vmax = float(wi_rule["min"]), float(wi_rule["max"])
                settings["work_index"] = st.sidebar.number_input(
                    param_label("work_index", lang), min_value=vmin, max_value=vmax,
                    value=float(wi_rule["default"]), step=adaptive_step(vmin, vmax),
                    key="simple_work_index")

        for param, rule in SEPARATION_SPECS[unit_type].items():
            if param.startswith("_"):
                continue
            # Materiau et work_index deja traites specialement pour le broyeur : on les saute.
            if unit_type == "ball_mill" and param in ("materiau", "work_index"):
                continue
            label = param_label(param, lang)
            if "choices" in rule:
                choices = rule["choices"]
                display = [option_label(c, lang) for c in choices]
                idx = choices.index(rule["default"])
                picked = st.sidebar.selectbox(label, options=display, index=idx)
                settings[param] = choices[display.index(picked)]
            elif "min" in rule:
                vmin, vmax = float(rule["min"]), float(rule["max"])
                settings[param] = st.sidebar.number_input(
                    label, min_value=vmin, max_value=vmax,
                    value=float(rule["default"]), step=adaptive_step(vmin, vmax))

        # Mineraux deprimes / actives pour la flottation (multi-selecteurs, comme en multi-voies).
        if unit_type == "flotation":
            mineraux_dispo = list(MINERALS.keys())
            settings["depressed_minerals"] = st.sidebar.multiselect(
                param_label("depressed_minerals", lang), options=mineraux_dispo,
                default=[], key="simple_depressed")
            settings["activated_minerals"] = st.sidebar.multiselect(
                param_label("activated_minerals", lang), options=mineraux_dispo,
                default=[], key="simple_activated")

        # Distribution de boulets si broyeur en mode population (tableau dedie).
        if unit_type == "ball_mill" and settings.get("modele_broyage") == "population":
            from population_grinding import DEFAULT_BALL_DISTRIBUTION
            st.sidebar.caption(t("ball_dist_hint", lang))
            default_balls = pd.DataFrame(
                [{"taille_mm": d, "proportion": p}
                 for d, p in DEFAULT_BALL_DISTRIBUTION.items()])
            balls_edited = st.sidebar.data_editor(
                default_balls, num_rows="dynamic", use_container_width=True,
                key="simple_balls",
                column_config={
                    "taille_mm": st.column_config.NumberColumn(t("ball_size_col", lang),
                                                               min_value=1.0, max_value=150.0),
                    "proportion": st.column_config.NumberColumn(t("ball_prop_col", lang),
                                                                min_value=0.0)})
            balls_dict = {float(r["taille_mm"]): float(r["proportion"])
                          for _, r in balls_edited.iterrows()
                          if pd.notna(r["taille_mm"]) and pd.notna(r["proportion"])}
            if balls_dict:
                settings["ball_distribution"] = balls_dict
else:
    st.sidebar.subheader(t("circuit_composed", lang))
    template_name = st.sidebar.selectbox(t("start_from_template", lang),
                                         options=list(CIRCUIT_TEMPLATES.keys()))
    st.sidebar.caption(t("circuit_edit_hint", lang))

lancer = st.sidebar.button(t("run", lang), type="primary")


# ============================ ZONE PRINCIPALE : SAISIE ============================
custom_props = None
custom_chem = None
# ---- Grille granulometrique (commune a tout le flowsheet) ----
with st.expander(t("grid_section", lang), expanded=False):
    st.caption(t("grid_caption", lang))
    grid_df = pd.DataFrame({"borne_um": st.session_state["grid"]})
    grid_edited = st.data_editor(grid_df, num_rows="dynamic",
                                 use_container_width=True, key="grid_editor")
    try:
        new_grid = sorted([float(x) for x in grid_edited["borne_um"].dropna()
                           if float(x) > 0], reverse=True)
        if len(new_grid) >= 2:
            st.session_state["grid"] = new_grid
        else:
            st.warning(t("grid_min_warning", lang))
    except (ValueError, TypeError):
        st.warning(t("grid_invalid_warning", lang))
        # ---- Mode PSD : generee (Rosin-Rammler depuis le P80) ou manuelle (saisie) ----
    st.markdown("**" + t("psd_mode_label", lang) + "**")
    # ---- Chargement d'une PSD depuis un CSV (tamisage reel) ----
    st.markdown("**" + t("psd_csv_label", lang) + "**")
    st.caption(t("psd_csv_caption", lang))
    # CSV modele a telecharger, car la convention (borne inf par classe, 0 = fines) doit
    # etre claire : ainsi l'utilisateur part d'un exemple correct.
    modele_csv = ("Taille (um);Pourcentage massique (%)\n"
                  "150;10\n75;30\n38;40\n0;20\n")
    st.download_button(t("psd_csv_template", lang), data=modele_csv,
                       file_name="modele_psd.csv", mime="text/csv", key="psd_csv_tmpl")
    psd_csv = st.file_uploader(t("psd_csv_upload", lang), type=["csv"], key="psd_csv_uploader")
    if psd_csv is not None:
        try:
             # Detection automatique du separateur (virgule, point-virgule, tab), car Excel
            # varie selon la region : ainsi le fichier se lit quel que soit son separateur.
            df_csv = pd.read_csv(psd_csv, sep=None, engine="python")
            cols = {c.lower().strip(): c for c in df_csv.columns}
            # Tolerance large sur les intitules, car l'utilisateur peut renommer : ainsi on
            # reconnait taille/classe/borne pour la 1re colonne, et pourcentage/masse pour la 2e.
            def find_col(candidates):
                for k in cols:
                    kn = k.replace(" ", "").replace("(um)", "").replace("(%)", "").replace("_", "")
                    for cand in candidates:
                        if cand in kn:
                            return cols[k]
                return None
            borne_col = find_col(["taille", "classe", "borne", "size", "um"])
            pct_col = find_col(["pourcentage", "masse", "pct", "mass", "percent"])
            if borne_col is None or pct_col is None:
                st.error(t("psd_csv_cols_err", lang))
            else:
                bornes = pd.to_numeric(df_csv[borne_col], errors="coerce")
                pcts = pd.to_numeric(df_csv[pct_col], errors="coerce")
                valid = bornes.notna() & pcts.notna() & (bornes >= 0)
                bornes = bornes[valid].tolist()
                pcts = [max(0.0, p) for p in pcts[valid].tolist()]
                if len(bornes) < 2:
                    st.error(t("psd_csv_few_err", lang))
                else:
                    # Trier par borne decroissante (grossier -> fin), la classe fines (0) en dernier.
                    pairs = sorted(zip(bornes, pcts), key=lambda x: x[0], reverse=True)
                    sorted_bornes = [p[0] for p in pairs]
                    sorted_pcts = [p[1] for p in pairs]
                    total = sum(sorted_pcts)
                    if total <= 1e-9:
                        st.error(t("psd_csv_empty_err", lang))
                    else:
                        # La grille = les bornes strictement positives (K lignes -> K-1 bornes).
                        new_grid = [b for b in sorted_bornes if b > 0]
                        if len(new_grid) != len(sorted_bornes) - 1:
                            # Pas exactement une classe fines a 0 : on tolere en prenant les
                            # bornes > 0 comme grille, la derniere classe etant les fines.
                            new_grid = sorted_bornes[:-1] if sorted_bornes[-1] <= 1e-9 else sorted_bornes
                        st.session_state["grid"] = new_grid
                        st.session_state["psd_manual_values"] = [round(v, 2) for v in sorted_pcts]
                        st.session_state["psd_manual_curve"] = [round(v / total, 6) for v in sorted_pcts]
                        st.session_state["psd_manual_active"] = True
                        from size_classes import p80_from_psd
                        p80_csv = p80_from_psd(new_grid, st.session_state["psd_manual_curve"])
                        st.success(t("psd_csv_ok", lang, n=len(new_grid) + 1, p80=p80_csv))
        except Exception as e:
            st.error(t("psd_csv_parse_err", lang, err=str(e)))
    psd_mode = st.radio(t("psd_mode_label", lang),
                        [t("psd_mode_auto", lang), t("psd_mode_manual", lang)],
                        horizontal=True, key="psd_mode", label_visibility="collapsed")
    st.session_state["psd_manual_active"] = (psd_mode == t("psd_mode_manual", lang))
    if st.session_state["psd_manual_active"]:
        from size_classes import class_labels, p80_from_psd
        grid_now = st.session_state["grid"]
        labels_now = class_labels(grid_now)
        # Tableau de saisie : une ligne par classe, % de masse editable.
        # On initialise avec la PSD courante si compatible, sinon reparti uniformement.
        prev = st.session_state.get("psd_manual_values")
        if prev is None or len(prev) != len(labels_now):
            prev = [round(100.0 / len(labels_now), 2)] * len(labels_now)
        psd_df = pd.DataFrame({"classe": labels_now, "pct_masse": prev})
        psd_edited = st.data_editor(
            psd_df, use_container_width=True, key="psd_manual_editor",
            disabled=["classe"],       # la colonne classe n'est pas editable
            column_config={"classe": t("psd_class_col", lang),
                           "pct_masse": t("psd_pct_col", lang)})
        try:
            vals = [max(0.0, float(x)) for x in psd_edited["pct_masse"].fillna(0.0)]
            total_pct = sum(vals)
            if total_pct > 1e-9:
                psd_frac = [v / total_pct for v in vals]           # normalisation a 1
                st.session_state["psd_manual_values"] = [round(v, 2) for v in vals]
                st.session_state["psd_manual_curve"] = [round(f, 6) for f in psd_frac]
                p80_manual = p80_from_psd(grid_now, psd_frac)
                st.caption(t("psd_manual_info", lang, p80=p80_manual,
                             tot=round(total_pct, 1)))
            else:
                st.warning(t("psd_manual_empty", lang))
        except (ValueError, TypeError):
            st.warning(t("psd_manual_invalid", lang))
        except (ValueError, TypeError):
            st.warning(t("psd_manual_invalid", lang))

# ============================ XRF (composition chimique globale mesuree) ============================
with st.expander(t("xrf_section", lang), expanded=False):
    st.caption(t("xrf_caption", lang))
    xrf_choice = st.radio(t("xrf_mode_label", lang),
                          [t("xrf_none", lang), t("xrf_manual", lang), t("xrf_csv", lang)],
                          horizontal=True, key="xrf_mode", label_visibility="collapsed")

    if xrf_choice == t("xrf_none", lang):
        st.session_state["xrf_data"] = None

    elif xrf_choice == t("xrf_manual", lang):
        prev = st.session_state.get("xrf_manual_df")
        if prev is None:
            prev = pd.DataFrame({"element": XRF_ELEMENTS, "teneur_%": [0.0] * len(XRF_ELEMENTS)})
        xrf_edited = st.data_editor(
            prev, num_rows="dynamic", use_container_width=True, key="xrf_manual_editor",
            column_config={
                "element": st.column_config.TextColumn(t("xrf_col_element", lang)),
                "teneur_%": st.column_config.NumberColumn(t("xrf_col_grade", lang)),
            })
        st.session_state["xrf_manual_df"] = xrf_edited
        xrf_data = {}
        for _, row in xrf_edited.iterrows():
            el = str(row["element"]).strip()
            try:
                v = float(row["teneur_%"])
            except (ValueError, TypeError):
                continue
            if el and el.lower() != "nan" and v > 0:
                xrf_data[el] = v
        st.session_state["xrf_data"] = xrf_data if xrf_data else None
        if xrf_data:
            st.caption(t("xrf_loaded_info", lang, n=len(xrf_data), tot=round(sum(xrf_data.values()), 1)))

    elif xrf_choice == t("xrf_csv", lang):
        st.caption(t("xrf_csv_caption", lang))
        modele_xrf = "Element;Teneur (%)\nFe;12.5\nCu;3.2\nZn;8.1\nSiO2;45.0\n"
        st.download_button(t("xrf_template", lang), data=modele_xrf,
                           file_name="modele_xrf.csv", mime="text/csv", key="xrf_tmpl")
        xrf_file = st.file_uploader(t("xrf_upload", lang), type=["csv"], key="xrf_uploader")
        if xrf_file is not None:
            try:
                df_xrf = pd.read_csv(xrf_file, sep=None, engine="python")
                cols = {c.lower().strip(): c for c in df_xrf.columns}
                def find_cx(cands):
                    for k in cols:
                        kn = k.replace(" ", "").replace("(%)", "").replace("_", "")
                        for cand in cands:
                            if cand in kn:
                                return cols[k]
                    return None
                el_col = find_cx(["element", "elem", "oxyde", "espece"])
                ten_col = find_cx(["teneur", "pct", "pourcentage", "masse", "percent", "valeur"])
                if el_col is None or ten_col is None:
                    st.error(t("xrf_cols_err", lang))
                else:
                    xrf_data = {}
                    unknown = []
                    for _, row in df_xrf.iterrows():
                        el = str(row[el_col]).strip()
                        try:
                            v = float(row[ten_col])
                        except (ValueError, TypeError):
                            continue
                        if el and el.lower() != "nan":
                            xrf_data[el] = v
                            if el not in XRF_ELEMENTS:
                                unknown.append(el)
                    if xrf_data:
                        st.session_state["xrf_data"] = xrf_data
                        msg = t("xrf_ok", lang, n=len(xrf_data))
                        if unknown:
                            msg += " " + t("xrf_unknown_ok", lang, u=", ".join(unknown))
                        st.success(msg)
                    else:
                        st.error(t("xrf_empty_err", lang))
            except Exception as e:
                st.error(t("xrf_parse_err", lang, err=str(e)))

# ============================ MEB (liberation mesuree + associations) ============================
with st.expander(t("meb_section", lang), expanded=False):
    st.caption(t("meb_caption", lang))
    meb_choice = st.radio(t("meb_mode_label", lang),
                          [t("meb_none", lang), t("meb_manual", lang), t("meb_csv", lang)],
                          horizontal=True, key="meb_mode", label_visibility="collapsed")

    if meb_choice == t("meb_none", lang):
        st.session_state["meb_liberation"] = None
        st.session_state["meb_associations"] = None

    elif meb_choice == t("meb_manual", lang):
        # Ajout guide d'un mineral (selection base OU saisie libre), comme pour les phases.
        base_min = list(MINERALS.keys())
        AUTRE_MEB = t("add_phase_other", lang)
        mc1, mc2 = st.columns([3, 1])
        meb_pick = mc1.selectbox(t("meb_add_select", lang), options=base_min + [AUTRE_MEB],
                                 key="meb_phase_pick")
        meb_libre = ""
        if meb_pick == AUTRE_MEB:
            meb_libre = mc1.text_input(t("add_phase_freename", lang), key="meb_free_name")
        mc2.markdown("<div style='height:1.8em'></div>", unsafe_allow_html=True)
        if mc2.button(t("add_phase_btn", lang), key="meb_add_btn"):
            if "meb_rows" not in st.session_state:
                st.session_state["meb_rows"] = []
            nom = meb_libre.strip() if meb_pick == AUTRE_MEB else meb_pick
            if nom:
                st.session_state["meb_rows"].append(
                    {"mineral": nom, "liberation_0_1": 0.0, "association": ""})

        # Tableau : demarre vide, editable, lignes supprimables (num_rows dynamic).
        meb_source = st.session_state.get("meb_rows", [])
        if meb_source:
            prev = pd.DataFrame(meb_source)
        else:
            prev = pd.DataFrame(columns=["mineral", "liberation_0_1", "association"])
            st.info(t("meb_empty_hint", lang))
        meb_edited = st.data_editor(
            prev, num_rows="dynamic", use_container_width=True, key="meb_manual_editor",
            column_config={
                "mineral": st.column_config.TextColumn(t("col_mineral", lang)),
                "liberation_0_1": st.column_config.NumberColumn(t("meb_col_lib", lang),
                                                                min_value=0.0, max_value=1.0),
                "association": st.column_config.TextColumn(t("meb_col_assoc", lang)),
            })
        # On resauve pour que ajouts (bouton) et editions/suppressions (tableau) coexistent.
        st.session_state["meb_rows"] = meb_edited.to_dict("records")
        st.session_state["meb_manual_df"] = meb_edited
        meb_lib = {}
        meb_assoc = {}
        for _, row in meb_edited.iterrows():
            m = str(row["mineral"]).strip()
            if not m or m.lower() == "nan":
                continue
            try:
                lib_v = float(row["liberation_0_1"])
            except (ValueError, TypeError):
                continue
            if lib_v > 0:
                meb_lib[m] = lib_v
            assoc_parsed = parse_associations(row.get("association", ""))
            if assoc_parsed:
                meb_assoc[m] = assoc_parsed
        st.session_state["meb_liberation"] = meb_lib if meb_lib else None
        st.session_state["meb_associations"] = meb_assoc if meb_assoc else None
        if meb_lib:
            st.caption(t("meb_loaded_info", lang, n=len(meb_lib)))
        if meb_assoc:
            st.info(t("meb_assoc_note", lang))

    elif meb_choice == t("meb_csv", lang):
        st.caption(t("meb_csv_caption", lang))
        modele_meb = ("Mineral;Liberation (0-1);Association\n"
                      "pyrite_co;0.75;quartz\nchalcopyrite;0.60;pyrite_co\n")
        st.download_button(t("meb_template", lang), data=modele_meb,
                           file_name="modele_meb.csv", mime="text/csv", key="meb_tmpl")
        meb_file = st.file_uploader(t("meb_upload", lang), type=["csv"], key="meb_uploader")
        if meb_file is not None:
            try:
                df_meb = pd.read_csv(meb_file, sep=None, engine="python")
                cols = {c.lower().strip(): c for c in df_meb.columns}
                def find_cm(cands):
                    for k in cols:
                        kn = k.replace(" ", "").replace("(0-1)", "").replace("_", "")
                        for cand in cands:
                            if cand in kn:
                                return cols[k]
                    return None
                min_col = find_cm(["mineral", "phase"])
                lib_col = find_cm(["liberation", "liber"])
                assoc_col = find_cm(["association", "assoc"])
                if min_col is None or lib_col is None:
                    st.error(t("meb_cols_err", lang))
                else:
                    meb_lib = {}
                    meb_assoc = {}
                    for _, row in df_meb.iterrows():
                        m = str(row[min_col]).strip()
                        if not m or m.lower() == "nan":
                            continue
                        try:
                            meb_lib[m] = float(row[lib_col])
                        except (ValueError, TypeError):
                            pass
                        if assoc_col is not None:
                            a_parsed = parse_associations(row[assoc_col])
                            if a_parsed:
                                meb_assoc[m] = a_parsed
                    if meb_lib:
                        st.session_state["meb_liberation"] = meb_lib
                        st.session_state["meb_associations"] = meb_assoc if meb_assoc else None
                        st.success(t("meb_ok", lang, n=len(meb_lib)))
                        if meb_assoc:
                            st.info(t("meb_assoc_note", lang))
                    else:
                        st.error(t("meb_empty_err", lang))
            except Exception as e:
                st.error(t("meb_parse_err", lang, err=str(e)))

if use_custom_minerals:
    st.header(t("custom_def_header", lang))

    # Import DRX : un CSV (mineral, proportion_%) pre-remplit les phases et leurs teneurs,
    # car une DRX donne la mineralogie mesuree : ainsi l'utilisateur charge ses phases, puis
    # COMPLETE OBLIGATOIREMENT les proprietes intrinseques (densite, magnetisme, flottabilite)
    # que la DRX ne fournit pas, tant que notre base ne couvre pas ces mineraux.
    st.markdown("**" + t("drx_import_title", lang) + "**")
    st.caption(t("drx_import_caption", lang))
    modele_drx = "Mineral;Proportion (%)\nphase_1;40\nphase_2;25\ngangue;35\n"
    st.download_button(t("drx_template", lang), data=modele_drx,
                       file_name="modele_drx.csv", mime="text/csv", key="drx_tmpl")
    drx_csv = st.file_uploader(t("drx_upload", lang), type=["csv"], key="drx_uploader")
    if drx_csv is not None:
        try:
            df_drx = pd.read_csv(drx_csv, sep=None, engine="python")
            cols = {c.lower().strip(): c for c in df_drx.columns}
            def find_c(cands):
                for k in cols:
                    kn = k.replace(" ", "").replace("(%)", "").replace("_", "")
                    for cand in cands:
                        if cand in kn:
                            return cols[k]
                return None
            min_col = find_c(["mineral", "phase", "espece"])
            pct_col = find_c(["proportion", "pct", "pourcentage", "masse", "percent", "teneur"])
            if min_col is None or pct_col is None:
                st.error(t("drx_cols_err", lang))
            else:
                rows = []
                for _, row in df_drx.iterrows():
                    name = str(row[min_col]).strip()
                    try:
                        val = float(row[pct_col])
                    except (ValueError, TypeError):
                        continue
                    if name and name.lower() != "nan":
                        rows.append({"mineral": name, "proportion_%": val,
                                     "densite_g_cm3": None, "magnetique": "diamagnetique",
                                     "flottabilite_0_1": None, "taille_grain_um": None})
                if rows:
                    st.session_state["drx_rows"] = rows
                    st.success(t("drx_ok", lang, n=len(rows)))
                    st.warning(t("drx_complete_props", lang))
                else:
                    st.error(t("drx_none_known", lang))
        except Exception as e:
            st.error(t("drx_parse_err", lang, err=str(e)))

    # ---- Ajout guide d'une phase : selection dans la base (pre-remplie) OU saisie libre ----
    st.markdown("**" + t("add_phase_title", lang) + "**")
    base_phases = list(MINERALS.keys())
    AUTRE = t("add_phase_other", lang)
    ac1, ac2 = st.columns([3, 1])
    phase_choice = ac1.selectbox(t("add_phase_select", lang), options=base_phases + [AUTRE],
                                 key="phase_choice")
    libre_nom = ""
    if phase_choice == AUTRE:
        libre_nom = ac1.text_input(t("add_phase_freename", lang), key="phase_free_name")
    ac2.markdown("<div style='height:1.8em'></div>", unsafe_allow_html=True)  # aligne le bouton sous le selectbox
    if ac2.button(t("add_phase_btn", lang), key="add_phase_btn"):
        # Initialise la liste des phases si absente.
        if "custom_rows" not in st.session_state:
            st.session_state["custom_rows"] = []
        if phase_choice == AUTRE:
            nom = libre_nom.strip()
            if nom:
                st.session_state["custom_rows"].append({
                    "mineral": nom, "proportion_%": 0.0,
                    "densite_g_cm3": 2.65, "magnetique": "diamagnetique",
                    "flottabilite_0_1": 0.1, "taille_grain_um": DEFAULT_GRAIN_UM})
        else:
            # Phase connue : proprietes pre-remplies depuis la base.
            props = MINERAL_PROPERTIES.get(phase_choice, {})
            st.session_state["custom_rows"].append({
                "mineral": phase_choice, "proportion_%": 0.0,
                "densite_g_cm3": props.get("density", 2.65),
                "magnetique": props.get("magnetic", "diamagnetique"),
                "flottabilite_0_1": props.get("floatability", 0.1),
                "taille_grain_um": props.get("grain_um", DEFAULT_GRAIN_UM)})

    st.markdown("**" + t("table1_props", lang) + "**")
    # Source du tableau : les phases ajoutees (session) ou la DRX chargee. On demarre VIDE
    # (une colonne definie mais aucune ligne) car l'utilisateur compose ses phases via le
    # selecteur "Ajouter une phase" : ainsi pas d'exemple fictif a supprimer.
    if st.session_state.get("custom_rows"):
        default_props = pd.DataFrame(st.session_state["custom_rows"])
    elif st.session_state.get("drx_rows"):
        default_props = pd.DataFrame(st.session_state["drx_rows"])
    else:
        default_props = pd.DataFrame(
            columns=["mineral", "proportion_%", "densite_g_cm3", "magnetique", "flottabilite_0_1",
                     "taille_grain_um"])
    # Colonne taille de grain (Lot 3) : garantie meme pour des phases saisies avant son ajout.
    if "taille_grain_um" not in default_props.columns:
        default_props["taille_grain_um"] = None
    if default_props.empty:
        st.info(t("add_phase_empty", lang))
    custom_props = st.data_editor(
        default_props, num_rows="dynamic", use_container_width=True,
        column_config={
            "mineral": st.column_config.TextColumn(t("col_mineral", lang)),
            "proportion_%": st.column_config.NumberColumn(t("col_proportion", lang)),
            "densite_g_cm3": st.column_config.NumberColumn(t("col_density", lang)),
            "magnetique": st.column_config.SelectboxColumn(t("col_magnetic", lang),
                                                           options=MAGNETIC_CATEGORIES),
            "flottabilite_0_1": st.column_config.NumberColumn(t("col_floatability", lang),
                                                              min_value=0.0, max_value=1.0),
            "taille_grain_um": st.column_config.NumberColumn(t("col_grain", lang),
                                                             min_value=1.0, max_value=5000.0,
                                                             help=t("col_grain_help", lang)),
        }, key="props_editor")
    # On resauve les editions de l'utilisateur, car le tableau est la source de verite des
    # valeurs : ainsi les ajouts (bouton) et les editions manuelles coexistent proprement.
    # Reconnaissance des phases tapees : si le nom correspond a une phase de la base (tolerant)
    # ET que ses proprietes sont vides, on les complete depuis la base, SANS changer le nom
    # affiche (option b, mapping en coulisse) : ainsi taper "Hematite" remplit ses proprietes.
    filled = custom_props.to_dict("records")
    for row in filled:
        key = recognize_phase(row.get("mineral", ""))
        if key is not None:
            props = MINERAL_PROPERTIES.get(key, {})
            # densite : completer si vide/nulle
            d = row.get("densite_g_cm3")
            if d is None or (isinstance(d, float) and (pd.isna(d) or d == 0.0)):
                row["densite_g_cm3"] = props.get("density", 2.65)
            # magnetisme : completer si vide
            mg = row.get("magnetique")
            if mg is None or str(mg).strip() == "" or (isinstance(mg, float) and pd.isna(mg)):
                row["magnetique"] = props.get("magnetic", "diamagnetique")
            # flottabilite : completer si vide/nulle
            fl = row.get("flottabilite_0_1")
            if fl is None or (isinstance(fl, float) and (pd.isna(fl) or fl == 0.0)):
                row["flottabilite_0_1"] = props.get("floatability", 0.1)
            # taille de grain : completer si vide/nulle
            g = row.get("taille_grain_um")
            if g is None or (isinstance(g, float) and (pd.isna(g) or g == 0.0)):
                row["taille_grain_um"] = props.get("grain_um", DEFAULT_GRAIN_UM)
    st.session_state["custom_rows"] = filled
    # Bouton pour repartir de zero (vider les phases), car l'utilisateur peut vouloir
    # recommencer sa composition.
    if st.button(t("add_phase_clear", lang), key="clear_phases"):
        st.session_state["custom_rows"] = []
        st.rerun()
    st.markdown("**" + t("table2_chem", lang) + "**")
    minerals_list = [m for m in custom_props["mineral"].tolist() if str(m).strip()]
    # Pre-remplissage de la chimie : pour une phase CONNUE de la base, on ecrit sa
    # stoechiometrie (MINERALS donne des fractions -> x100 pour des %), car on connait sa
    # composition : ainsi l'utilisateur ne resaisit que la chimie des phases inconnues.
    chem_rows = []
    for m in minerals_list:
        row = {"mineral": m}
        key = recognize_phase(m)                 # reconnaissance tolerante
        stoech = MINERALS.get(key, {}) if key else {}   # stoechio si phase reconnue
        for el in XRF_ELEMENTS:
            frac = stoech.get(el, 0.0)
            row[el] = round(frac * 100.0, 3)   # fraction -> % massique
        chem_rows.append(row)
    if chem_rows:
        chem_init = pd.DataFrame(chem_rows)
    else:
        chem_init = pd.DataFrame(columns=["mineral"] + XRF_ELEMENTS)
    custom_chem = st.data_editor(
        chem_init, use_container_width=True, key="chem_editor",
        column_config={"mineral": st.column_config.TextColumn(t("col_mineral", lang))})

circuit_editor = None
if is_circuit:
    st.header(t("circuit_compo_header", lang))
    st.markdown(t("circuit_compo_hint", lang))
    st.caption(t("base_minerals", lang) + ", ".join(MINERALS.keys()))
    circuit_editor = st.data_editor(
        CIRCUIT_TEMPLATES[template_name], num_rows="dynamic",
        use_container_width=True, key="circuit_editor",
        column_config={
            "name": st.column_config.TextColumn(t("col_stage_name", lang)),
            "collector_gpt": st.column_config.NumberColumn(t("col_collector_gpt", lang)),
            "pulp_ph": st.column_config.NumberColumn(t("col_pulp_ph", lang)),
            "depressed_minerals": st.column_config.TextColumn(t("col_depressed", lang)),
            "activated_minerals": st.column_config.TextColumn(t("col_activated", lang)),
        })
# ---- Composition d'un circuit multi-voies (etages heterogenes) ----
multi_stages = []
if is_multi:
    st.header(t("process_multi", lang))
    st.caption("Composez un circuit ou chaque etage peut etre d'une voie differente "
               "(gravite, magnetique, flottation). Le rejet d'un etage alimente le suivant.")
    n_stages = st.number_input(t("n_stages", lang), min_value=1, max_value=6, value=2, step=1)
    voies_multi = ["shaking_table", "spiral", "falcon", "magnetic", "flotation", "ball_mill", "hydrocyclone"]

    for i in range(int(n_stages)):
        with st.expander(f"{t('stage_n', lang)} {i+1}", expanded=(i == 0)):
            name = st.text_input(t("stage_name", lang), value=f"Etage {i+1}",
                                 key=f"ms_name_{i}")
            voie_disp = [route_label(v, lang) for v in voies_multi]
            picked = st.selectbox(t("stage_route", lang), options=voie_disp, key=f"ms_route_{i}")
            unit_type_i = voies_multi[voie_disp.index(picked)]
            # Metal d'interet propre a cet etage, car chaque etage vise souvent un metal
            # different (Cu dans l'etage Cu, Fe dans l'etage magnetique...) : ainsi le suivi
            # se fait par etage.
            metals = ["Fe", "Cu", "Zn", "Pb", "SiO2", "Au", "Ag", "Sn", "Ni", "Co", "As", "S"]
            metal_i = st.selectbox(t("metal_followed", lang), options=metals, key=f"ms_metal_{i}")
            # Reglages de la voie choisie, generes depuis SEPARATION_SPECS, disposes par rangees
            # de 4 colonnes pour une interface compacte (ergonomie) : ainsi les parametres
            # simples tiennent sur une ligne au lieu de s'empiler verticalement.
            settings_i = {}
            simple_params = [(p, r) for p, r in SEPARATION_SPECS[unit_type_i].items()
                             if not p.startswith("_") and ("choices" in r or "min" in r)]
            # Pour le broyeur, on place materiau et work_index EN TETE de la liste (dans cet
            # ordre), car le materiau est le choix amont qui impose la durete (Wi) : ainsi les 8
            # parametres restent dans la meme grille 4 colonnes, materiau et Wi en premiere ligne.
            if unit_type_i == "ball_mill":
                ordre = ["materiau", "work_index"]
                tete = [(p, dict(SEPARATION_SPECS["ball_mill"][p])) for p in ordre]
                reste = [(p, r) for p, r in simple_params if p not in ordre]
                simple_params = tete + reste
            for row_start in range(0, len(simple_params), 4):
                cols = st.columns(4)
                for col_idx, (param, rule) in enumerate(simple_params[row_start:row_start + 4]):
                    with cols[col_idx]:
                        label = param_label(param, lang)
                        # Cas special du Wi pour un broyeur : grise et cale sur le preset si un
                        # materiau est choisi (le preset ecrase la saisie), sinon curseur normal.
                        if unit_type_i == "ball_mill" and param == "work_index":
                            import population_grinding as pg
                            wi_preset = pg.material_work_index(settings_i.get("materiau",
                                                                             "personnalise"))
                            if wi_preset is not None:
                                st.number_input(label, value=float(wi_preset), disabled=True,
                                                key=f"ms_{i}_wi_locked_"
                                                    f"{settings_i.get('materiau')}",
                                                help=t("wi_locked_help", lang))
                                settings_i["work_index"] = wi_preset
                            else:
                                vmin, vmax = float(rule["min"]), float(rule["max"])
                                settings_i["work_index"] = st.number_input(
                                    label, min_value=vmin, max_value=vmax,
                                    value=float(rule["default"]),
                                    step=adaptive_step(vmin, vmax), key=f"ms_{i}_work_index")
                        elif "choices" in rule:
                            choices = rule["choices"]
                            disp = [option_label(c, lang) for c in choices]
                            idx = choices.index(rule["default"])
                            pick = st.selectbox(label, options=disp, index=idx,
                                                key=f"ms_{i}_{param}")
                            settings_i[param] = choices[disp.index(pick)]
                        elif "min" in rule:
                            vmin, vmax = float(rule["min"]), float(rule["max"])
                            settings_i[param] = st.number_input(
                                label, min_value=vmin, max_value=vmax,
                                value=float(rule["default"]),
                                step=adaptive_step(vmin, vmax), key=f"ms_{i}_{param}")
            # Mineraux deprimes / actives pour la flottation, car la flottation differentielle
            # polymetallique repose sur la depression selective (deprimer un mineral pour en
            # flotter un autre) : ainsi chaque etage cible reellement son metal. Multi-selecteurs
            # (pas de saisie libre) pour eviter les fautes sur les noms de mineraux.
            if unit_type_i == "flotation":
                mineraux_dispo = list(MINERALS.keys())
                settings_i["depressed_minerals"] = st.multiselect(
                    param_label("depressed_minerals", lang), options=mineraux_dispo,
                    default=[], key=f"ms_{i}_depressed")
                settings_i["activated_minerals"] = st.multiselect(
                    param_label("activated_minerals", lang), options=mineraux_dispo,
                    default=[], key=f"ms_{i}_activated")
            # Distribution de boulets : tableau dedie, affiche seulement pour un broyeur en mode
            # "population", car la charge de boulets faconne la PSD dans ce modele : ainsi
            # l'utilisateur compose ses tailles de boulets et leurs proportions.
            if (unit_type_i == "ball_mill"
                    and settings_i.get("modele_broyage") == "population"):
                from population_grinding import DEFAULT_BALL_DISTRIBUTION
                st.caption(t("ball_dist_hint", lang))
                default_balls = pd.DataFrame(
                    [{"taille_mm": d, "proportion": p}
                     for d, p in DEFAULT_BALL_DISTRIBUTION.items()])
                balls_edited = st.data_editor(
                    default_balls, num_rows="dynamic", use_container_width=True,
                    key=f"ms_{i}_balls",
                    column_config={
                        "taille_mm": st.column_config.NumberColumn(t("ball_size_col", lang),
                                                                   min_value=1.0, max_value=150.0),
                        "proportion": st.column_config.NumberColumn(t("ball_prop_col", lang),
                                                                    min_value=0.0),
                    })
                # Parse le tableau en dict {taille: proportion}, en ignorant les lignes vides.
                dist = {}
                for _, row in balls_edited.iterrows():
                    try:
                        taille = float(row["taille_mm"])
                        prop = float(row["proportion"])
                    except (ValueError, TypeError):
                        continue
                    if taille > 0 and prop > 0:
                        dist[taille] = prop
                if dist:
                    settings_i["ball_distribution"] = dist
            multi_stages.append({"name": name, "unit_type": unit_type_i, "settings": settings_i, "metal": metal_i})
# ---- Retours (charge circulante) ----
    st.subheader(t("returns_section", lang))
    st.caption(t("returns_caption", lang))
    from flowsheet import outputs_of
    stage_names_multi = [s["name"] for s in multi_stages]
    multi_returns = []
    if len(multi_stages) >= 2:
        n_returns = st.number_input(t("n_returns", lang), min_value=0, max_value=3,
                                    value=0, step=1)
        for r in range(int(n_returns)):
            st.markdown(f"**{t('return_n', lang)} {r+1}**")
            rc1, rc2, rc3 = st.columns(3)
            # Etage source
            src_stage = rc1.selectbox(t("return_from_stage", lang), options=stage_names_multi,
                                      key=f"ret_src_{r}")
            # Sortie de l'etage source (depend de son type)
            src_unit_type = next(s["unit_type"] for s in multi_stages if s["name"] == src_stage)
            src_outs = outputs_of(src_unit_type)
            src_out = rc2.selectbox(t("return_output", lang),
                                    options=[option_label(o, lang) if o in ("overflow", "underflow") else o for o in src_outs],
                                    key=f"ret_out_{r}")
            # Retrouver la cle technique de la sortie choisie
            src_out_key = src_outs[[option_label(o, lang) if o in ("overflow", "underflow") else o for o in src_outs].index(src_out)]
            # Etage destination
            dst_stage = rc3.selectbox(t("return_to_stage", lang), options=stage_names_multi,
                                      key=f"ret_dst_{r}")
            multi_returns.append({"from_stage": src_stage, "from_output": src_out_key,
                                  "to_stage": dst_stage})
    else:
        st.info(t("returns_need_two", lang))

def plot_partition_curve(grid, d50, sharpness, lang):
    """Trace la courbe de partage (Tromp) d'un hydrocyclone, car c'est sa signature : ainsi
    on montre, pour chaque taille, la probabilite d'aller a la sousverse (grossiers), avec
    le d50 (taille de coupure a 50%) marque."""
    from size_classes import class_representative_sizes
    from classification import cyclone_partition
    sizes = class_representative_sizes(grid)
    # Courbe lisse sur une plage de tailles (pas seulement les classes).
    xs = np.logspace(np.log10(min(sizes) * 0.5), np.log10(max(sizes) * 1.5), 100)
    ys = [cyclone_partition(x, d50, sharpness) * 100.0 for x in xs]
    fig, ax = plt.subplots(figsize=(6, 3.5))
    ax.plot(xs, ys, "-", color="#c0392b", linewidth=2)
    ax.axhline(50, color="gray", linestyle="--", linewidth=1)
    ax.axvline(d50, color="gray", linestyle="--", linewidth=1)
    ax.annotate(f"d50 = {d50:.0f} um", (d50, 50), fontsize=8,
                textcoords="offset points", xytext=(6, 6))
    ax.set_xscale("log")
    ax.set_xlabel(t("partition_size_axis", lang))
    ax.set_ylabel(t("partition_yaxis", lang))
    ax.set_title(t("partition_title", lang))
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    st.pyplot(fig, use_container_width=False)

def flowsheet_to_dot(flowsheet, lang):
    """Genere le code DOT (Graphviz) d'un flowsheet, car le moteur raisonne en graphe : ainsi
    on dessine les unites (boites) et les flux (fleches), y compris les boucles de charge
    circulante, reflet exact de ce que le solveur resout."""
    from flowsheet import FEED_NODE, FINAL_SINK
    out = ["digraph flowsheet {", "  rankdir=LR;",
           '  node [shape=box, style="rounded,filled", fillcolor="#eef2f7", fontname="Arial", fontsize=11];',
           '  edge [fontname="Arial", fontsize=9, color="#555555"];',
           f'  "{FEED_NODE}" [label="{t("feed_node_label", lang)}", shape=ellipse, fillcolor="#d4edda"];']
    for node_id, node in flowsheet["nodes"].items():
        route = route_label(node["unit_type"], lang)
        out.append(f'  "{node_id}" [label="{node_id}\\n({route})"];')
    sink_count = 0
    for c in flowsheet["connections"]:
        src_node, src_out = c["from"]
        dst = c["to"]
        if dst == FINAL_SINK:
            sink_count += 1
            sink_id = f"__final_{sink_count}"
            out.append(f'  "{sink_id}" [label="{t("final_node_label", lang)}", shape=ellipse, fillcolor="#f8d7da"];')
            out.append(f'  "{src_node}" -> "{sink_id}" [label="{src_out}"];')
        else:
            out.append(f'  "{src_node}" -> "{dst}" [label="{src_out}"];')
    out.append("}")
    return "\n".join(out)

def apply_meb_liberation(feed):
    """Applique la liberation mesuree au MEB, car elle est plus fiable que celle derivee du
    P80 : ainsi on ECRASE, mineral par mineral, le degre de liberation pour les mineraux
    fournis (les autres gardent la valeur derivee). L'or multi-modes n'est pas touche.
    Applique AUSSI les associations mineralogiques (chemin 2), qui influencent les trois voies
    de separation via la physique des particules mixtes."""
    meb = st.session_state.get("meb_liberation")
    if meb:
        # Lot 3 : la mesure CALE la taille de liberation du mineral (texture) ; la forme de la
        # loi par classe granulometrique est conservee, sa moyenne egale la mesure.
        from texture import calibrate_mineral
        for mineral, degre in meb.items():
            if mineral in feed.liberation.degree:
                calibrate_mineral(feed, mineral, float(degre))
    # Associations : posees sur le feed pour que gravite/magnetique/flottation les exploitent.
    assoc = st.session_state.get("meb_associations")
    if assoc:
        feed.liberation.associations = assoc
    return feed
    
def _appliquer_finesse(feed, mineral_props=None):
    """PSD (P80 du curseur ou PSD manuelle) et texture/liberation par classe (Lot 3), pour que
    les minerais 'base' et 'personnalise' aient une granulometrie comme les profils."""
    from size_classes import p80_from_psd
    grid = st.session_state["grid"]
    if st.session_state.get("psd_manual_active") and st.session_state.get("psd_manual_curve"):
        psd_manual = list(st.session_state["psd_manual_curve"])
        apply_p80(feed, p80_from_psd(grid, psd_manual), grid=grid, psd=psd_manual,
                  mineral_props=mineral_props)
    else:
        apply_p80(feed, p80, grid=grid, mineral_props=mineral_props)
    return feed


def build_feed():
    prop_lookup = None
    assay_func = None
    if profile_name is not None:
        feed = generate_feed(profile_name, n_samples=1, seed=42, feed_tph=feed_tph, grid=st.session_state["grid"])[0]
        if au_grain_um is not None:
            feed.au_grain_um = float(au_grain_um)   # repris par apply_p80 pour l'or
        if st.session_state.get("psd_manual_active") and st.session_state.get("psd_manual_curve"):
            # PSD imposee par l'utilisateur : on l'applique, on en derive le P80, puis on
            # recalcule liberation et or sur ce P80 effectif (coherence PSD -> P80 -> modele).
            from size_classes import p80_from_psd
            psd_manual = list(st.session_state["psd_manual_curve"])
            p80_eff = p80_from_psd(st.session_state["grid"], psd_manual)
            apply_p80(feed, p80_eff, grid=st.session_state["grid"], psd=psd_manual)
        else:
            # Recalcule liberation ET distribution de l'or selon le P80 du curseur.
           apply_p80(feed, p80, grid=st.session_state["grid"])
        apply_meb_liberation(feed)
        feed.pct_solids_mass = feed_pct_solids
        return feed, prop_lookup, assay_func
    if custom_modal is not None:
        total = sum(custom_modal.values())
        if total == 0:
            st.error(t("err_add_phase", lang))
            st.stop()
        modal = {m: round(v / total * 100, 3) for m, v in custom_modal.items()}
        assays = assays_from_modal(modal)
        lib = LiberationState(degree={m: liberation_from_p80(p80, st.session_state["grid"]) for m in modal})
        feed = Stream(name="minerai_base", solids_tph=feed_tph, modal=modal,
                      liberation=lib, p80_um=p80, assays=assays)
        _appliquer_finesse(feed)
        apply_meb_liberation(feed)
        feed.pct_solids_mass = feed_pct_solids
        return feed, prop_lookup, assay_func
    props = custom_props.copy()
    props = props[props["mineral"].astype(str).str.strip() != ""]
    props["proportion_%"] = pd.to_numeric(props["proportion_%"], errors="coerce").fillna(0.0)
    props["densite_g_cm3"] = pd.to_numeric(props["densite_g_cm3"], errors="coerce").fillna(2.65)
    props["flottabilite_0_1"] = pd.to_numeric(props["flottabilite_0_1"], errors="coerce").fillna(0.1)
    if "taille_grain_um" not in props.columns:
        props["taille_grain_um"] = None
    props["taille_grain_um"] = pd.to_numeric(props["taille_grain_um"], errors="coerce")
    props["taille_grain_um"] = props["taille_grain_um"].where(props["taille_grain_um"] > 0,
                                                              DEFAULT_GRAIN_UM)
    props = props[props["proportion_%"] > 0]
    if len(props) == 0:
        st.error(t("err_define_mineral", lang))
        st.stop()
    total = props["proportion_%"].sum()
    modal = {r["mineral"]: round(r["proportion_%"] / total * 100, 3) for _, r in props.iterrows()}
    prop_lookup = {}
    for _, r in props.iterrows():
        prop_lookup[r["mineral"]] = {
            "density": float(r["densite_g_cm3"]),
            "magnetic": r["magnetique"],
            "floatability": float(r["flottabilite_0_1"]),
            "grain_um": float(r["taille_grain_um"]),   # pilote la liberation par classe
        }
    chem_indexed = custom_chem.set_index("mineral")

    def caf(modal_dict):
        out = {}
        for mineral, pct in modal_dict.items():
            if mineral in chem_indexed.index:
                for el in XRF_ELEMENTS:
                    val = chem_indexed.loc[mineral, el]
                    frac = (float(val) if pd.notna(val) else 0.0) / 100.0
                    if frac > 0:
                        out[el] = out.get(el, 0.0) + pct * frac
        return {el: round(v, 3) for el, v in out.items()}

    assays = caf(modal)
    lib = LiberationState(degree={m: liberation_from_p80(p80, st.session_state["grid"]) for m in modal})
    feed = Stream(name="minerai_custom", solids_tph=feed_tph, modal=modal,
                  liberation=lib, p80_um=p80, assays=assays)
    _appliquer_finesse(feed, prop_lookup)
    feed.pct_solids_mass = feed_pct_solids
    return feed, prop_lookup, caf
def afficher_bloc_rapport(lang):
    """Affiche le bloc de generation du rapport PDF (selecteurs format/langue, boutons Generer /
    Previsualiser, telechargement, apercu), a partir de st.session_state['donnees_rapport'] deja
    rempli par le mode courant : ainsi le meme bloc sert au multi-voies ET a la separation simple,
    sans duplication."""
    if not st.session_state.get("donnees_rapport"):
        return
    st.markdown("---")
    st.subheader(t("report_section", lang))
    rc1, rc2 = st.columns(2)
    psd_choix = rc1.radio(t("report_psd_format", lang),
                          [t("psd_view_freq", lang), t("psd_view_cum", lang)],
                          horizontal=True, key="report_psd_mode")
    psd_mode_rapport = "cum" if psd_choix == t("psd_view_cum", lang) else "freq"
    lang_choix = rc2.radio(t("report_lang", lang), ["Francais", "English"],
                           horizontal=True, key="report_lang_choice")
    lang_rapport = "en" if lang_choix == "English" else "fr"

    bg1, bg2 = st.columns(2)
    if bg1.button(t("report_generate", lang), type="primary", key="btn_report"):
        from reporting import generer_rapport
        donnees = dict(st.session_state["donnees_rapport"])
        donnees["psd_mode"] = psd_mode_rapport
        st.session_state["pdf_rapport"] = generer_rapport(donnees=donnees, lang=lang_rapport)
        st.session_state.pop("apercu_rapport", None)
    if bg2.button(t("report_preview", lang), key="btn_preview"):
        from reporting import generer_rapport, pdf_vers_images
        donnees = dict(st.session_state["donnees_rapport"])
        donnees["psd_mode"] = psd_mode_rapport
        pdf_bytes = generer_rapport(donnees=donnees, lang=lang_rapport)
        st.session_state["pdf_rapport"] = pdf_bytes
        st.session_state["apercu_rapport"] = pdf_vers_images(pdf_bytes)

    if st.session_state.get("pdf_rapport"):
        from datetime import datetime
        nom_fichier = f"rapport_geomet_{datetime.now().strftime('%Y%m%d_%H%M')}.pdf"
        st.download_button(t("report_download", lang), data=st.session_state["pdf_rapport"],
                           file_name=nom_fichier, mime="application/pdf", key="dl_report")

    if st.session_state.get("apercu_rapport"):
        st.markdown("---")
        st.caption(t("report_preview_caption", lang))
        for img_png in st.session_state["apercu_rapport"]:
            st.image(img_png, use_container_width=True)

# ============================ LANCEMENT : stockage en session ============================
if lancer:
    feed, prop_lookup, assay_func = build_feed()
    apply_meb_liberation(feed)   # ecrase la liberation par les mesures MEB si fournies
    st.session_state["feed"] = feed
    st.session_state["prop_lookup"] = prop_lookup
    st.session_state["assay_func"] = assay_func
    st.session_state["element"] = element
    st.session_state["is_circuit"] = is_circuit
    st.session_state["is_multi"] = is_multi
    st.session_state["has_result"] = True
    # On fige le MODE au moment du lancement (distinct du mode courant de la sidebar), car
    # l'affichage des resultats doit refleter la simulation qui les a produits, pas le mode
    # eventuellement change depuis dans la sidebar : ainsi on evite d'executer le bloc multi-voies
    # sur des resultats de separation simple (et le KeyError sur multi_stages).
    st.session_state["result_is_circuit"] = is_circuit
    st.session_state["result_is_multi"] = is_multi
    if is_multi:
        st.session_state["multi_stages"] = multi_stages
        st.session_state["multi_returns"] = multi_returns
    elif is_circuit:
        st.session_state["stage_configs"] = editor_to_stage_configs(circuit_editor)
    else:
        st.session_state["unit_type"] = unit_type
        st.session_state["settings"] = dict(settings)


# ============================ AFFICHAGE DES RESULTATS ============================
if st.session_state.get("has_result"):
    feed = st.session_state["feed"]
    prop_lookup = st.session_state["prop_lookup"]
    assay_func = st.session_state["assay_func"]
    element = st.session_state["element"]
    res_is_circuit = st.session_state.get("result_is_circuit", False)
    res_is_multi = st.session_state.get("result_is_multi", False)
    st.header(t("results", lang))
    st.subheader(t("feed_mineralogy", lang))
    st.dataframe([{t("mineral", lang): m, "%": round(v, 2)} for m, v in feed.modal.items()],
                 use_container_width=True)
    # Comparaison XRF (chimie mesuree) vs chimie reconstruite depuis la mineralogie, car une
    # XRF chargee permet de VALIDER la mineralogie : ainsi un ecart faible confirme la
    # coherence, un ecart fort signale une mineralogie ou stoechiometrie a revoir.
    xrf_data = st.session_state.get("xrf_data")
    if xrf_data:
        st.subheader(t("xrf_compare_title", lang))
        st.caption(t("xrf_compare_caption", lang))
        rows = []
        hors_modele = []
        for el, mesure in xrf_data.items():
            # On compare les elements chimiques majeurs (en %). L'or et les sous-cles d'or
            # (Au_gt...) ne sont pas compares ici, car une XRF ne dose pas l'or (pyroanalyse) :
            # ainsi un "Au" saisi dans la XRF est traite comme hors modele plutot que converti.
            if el in feed.assays and not el.startswith("Au"):
                reconstruit = feed.assays.get(el, 0.0)
                rows.append({
                    t("xrf_element", lang): f"{el} (%)",
                    t("xrf_measured", lang): round(mesure, 3),
                    t("xrf_reconstructed", lang): round(reconstruit, 3),
                    t("xrf_gap", lang): round(mesure - reconstruit, 3),
                })
            else:
                hors_modele.append(f"{el} ({mesure})")
        if rows:
            st.dataframe(rows, use_container_width=True)
        if hors_modele:
            st.caption(t("xrf_out_of_model", lang, u=", ".join(hors_modele)))
# Granulometrie de l'alimentation, car la PSD est desormais une donnee de premier plan :
    # ainsi l'utilisateur voit la distribution et le P80 qui en derive.
    if feed.psd_curve is not None:
        st.subheader(t("psd_section", lang))
        from size_classes import DEFAULT_GRID_UM, class_labels
        grid = st.session_state["grid"]
        labels = class_labels(grid)
        view = st.radio(t("psd_view", lang),
                        [t("psd_view_freq", lang), t("psd_view_cum", lang)],
                        horizontal=True, key="psd_view_feed")
        mode = "cum" if view == t("psd_view_cum", lang) else "freq"
        plot_psd(grid, feed.psd_curve, feed.p80_um, mode, lang)
    if res_is_multi:
        # Circuit multi-voies : execution via le moteur GRAPHE (gere serie ET boucles).
        from flowsheet import run_series_as_graph
        stages = st.session_state["multi_stages"]
        returns = st.session_state.get("multi_returns", [])
        result = run_series_as_graph(feed, stages, prop_lookup=prop_lookup,
                                     assay_func=assay_func, grid=st.session_state["grid"],
                                     apply_p80_func=apply_p80, returns=returns)
        concentrates = result["concentrates"]
        tail = result["final_tail"]
        stage_feeds = result["stage_feeds"]
        circ = result["circulating"]
        # Affichage de la charge circulante si boucle(s).
        if circ["n_tears"] > 0:
            if circ["status"] == "converged":
                st.success(t("cc_converged", lang, n=circ["n_iter"],
                             load=round(sum(circ["tear_debits"]), 1)))
            elif circ["status"] == "diverged":
                st.error(t("cc_diverged", lang))
            elif circ["status"] == "circulating_load_too_high":
                st.error(t("cc_too_high", lang))
            else:
                st.warning(t("cc_max_iter", lang, n=circ["n_iter"]))

        # Schema visuel du circuit, car le moteur raisonne en graphe : ainsi l'utilisateur
        # VOIT son flowsheet (unites, flux, et boucles de charge circulante) tel qu'il est resolu.
        if result.get("flowsheet"):
            st.subheader(t("flowsheet_diagram", lang))
            st.graphviz_chart(flowsheet_to_dot(result["flowsheet"], lang))

        # Un bloc de resultats par etage, car chaque etage a sa voie et son metal suivi :
        # ainsi on lit la performance de chaque etage sur SON metal d'interet.
        mill_outputs = result.get("mill_outputs", {})
        for s in stages:
            name = s["name"]
            metal_i = s.get("metal", element)
            # Cas broyeur : pas de concentre, mais on montre l'effet du broyage (P80 avant/apres).
            if s["unit_type"] == "ball_mill":
                st.markdown(f"### {t('stage_n', lang)} : {name} "
                            f"({route_label('ball_mill', lang)})")
                feed_in = stage_feeds.get(name)
                ground = mill_outputs.get(name)
                if feed_in is not None and ground is not None:
                    st.write(t("mill_result", lang,
                               p_in=round(feed_in.p80_um, 1),
                               p_out=round(ground.p80_um, 1),
                               e=round(getattr(ground, "specific_energy_kwht",
                                               s["settings"].get("energy_kwht", 0)), 2),
                               wi=s["settings"].get("work_index", 0)))
                    # Granulometrie apres broyage
                    view_m = st.radio(t("psd_view", lang),
                                      [t("psd_view_freq", lang), t("psd_view_cum", lang)],
                                      horizontal=True, key=f"psdview_mill_{name}")
                    mode_m = "cum" if view_m == t("psd_view_cum", lang) else "freq"
                    plot_psd(st.session_state["grid"], ground.psd_curve, ground.p80_um, mode_m, lang)
                st.markdown("---")
                continue
            # Cas hydrocyclone : deux flux (overflow fin, underflow grossier).
            if s["unit_type"] == "hydrocyclone":
                st.markdown(f"### {t('stage_n', lang)} : {name} "
                            f"({route_label('hydrocyclone', lang)})")
                cyc = result.get("cyclone_outputs", {}).get(name)
                if cyc is not None:
                    over, under = cyc["overflow"], cyc["underflow"]
                    st.write(t("cyclone_result", lang,
                               m_over=round(over.solids_tph, 1), p_over=round(over.p80_um, 1),
                               m_under=round(under.solids_tph, 1), p_under=round(under.p80_um, 1),
                               cont=option_label(s["settings"].get("continue_flux", "overflow"), lang)))
                    # Courbe de partage (Tromp), signature de l'hydrocyclone.
                    from classification import cyclone_cutpoint
                    d50_cyc, sharp_cyc = cyclone_cutpoint(
                        s["settings"].get("diameter_cm", 15.0),
                        s["settings"].get("pressure_kpa", 100.0))
                    plot_partition_curve(st.session_state["grid"], d50_cyc, sharp_cyc, lang)
                st.markdown("---")
                continue
            conc = concentrates.get(name)
            if conc is None:
                continue
            st.markdown(f"### {t('stage_n', lang)} : {name} "
                        f"({route_label(s['unit_type'], lang)})")
            perf_table(feed, [(f"{t('concentrate', lang)} {name}", conc)], metal_i)
# Courbe locale de l'etage, car on veut le compromis teneur-recuperation de CET
            # etage sur le flux qu'il recoit : ainsi on balaye un parametre de l'etage sur
            # son alimentation reelle (rejet de l'etage precedent).
            stage_feed = stage_feeds.get(name, feed)
            params_i = SWEEP_PARAMS.get(s["unit_type"], [])
            if params_i:
                disp_i = [param_label(p, lang) for p in params_i]
                pick_i = st.selectbox(t("sweep_param", lang), options=disp_i,
                                      key=f"msweep_{name}")
                csweep_i = params_i[disp_i.index(pick_i)]
                rule_i = SEPARATION_SPECS[s["unit_type"]].get(csweep_i, {})
                vmin_i = float(rule_i.get("min", 0.0))
                vmax_i = float(rule_i.get("max", 1.0))
                cc1, cc2 = st.columns(2)
                lo_i = cc1.number_input(t("min_val", lang), value=vmin_i, key=f"mlo_{name}_{csweep_i}")
                hi_i = cc2.number_input(t("max_val", lang), value=vmax_i, key=f"mhi_{name}_{csweep_i}")
                # Persistance : un clic MEMORISE la demande de courbe pour cet etage, car
                # Streamlit reexecute tout le script a chaque clic : ainsi les courbes des
                # autres etages ne disparaissent plus (on les reaffiche depuis la session).
                if st.button(t("trace_curve", lang), key=f"mtrace_{name}"):
                    st.session_state[f"curve_{name}"] = {
                        "sweep": csweep_i, "lo": lo_i, "hi": hi_i, "metal": metal_i}
                curve_req = st.session_state.get(f"curve_{name}")
                if curve_req is not None:
                    pts_i = grade_recovery_simple(
                        stage_feed, s["unit_type"], s["settings"], curve_req["sweep"],
                        np.linspace(curve_req["lo"], curve_req["hi"], 12), curve_req["metal"],
                        prop_lookup=prop_lookup, assay_func=assay_func)
                    plot_grade_recovery(pts_i, curve_req["metal"], curve_req["sweep"],
                                        t("gr_title_simple", lang, el=curve_req["metal"],
                                          p=param_label(curve_req["sweep"], lang)),
                                        sweep_label=param_label(curve_req["sweep"], lang))
            st.markdown("---")
        st.markdown(f"### {t('final_tail', lang)}")
        # Rejet final affiche sur chaque metal cible du circuit (pas sur le metal global grise),
        # pour coherence avec le rapport : ainsi on voit ce qui echappe de chaque metal vise.
        _metaux_aff = []
        for s in stages:
            if s["unit_type"] in ("shaking_table", "spiral", "falcon", "magnetic", "flotation"):
                mm = s.get("metal", element)
                if mm not in _metaux_aff:
                    _metaux_aff.append(mm)
        if not _metaux_aff:
            _metaux_aff = [element]
        for mm in _metaux_aff:
            perf_table(feed, [(f"{t('final_tail', lang)} ({mm})", tail)], mm)
        total_out = sum(c.solids_tph for c in concentrates.values()) + tail.solids_tph
        st.caption(f"Conservation masse : {total_out:.1f} t/h (alim {feed.solids_tph:.0f} t/h)")
        # ---- Collecte des donnees pour le rapport PDF (mode multi-voies) ----
        # On reconstruit un dictionnaire a partir des variables deja calculees (stages, result,
        # feed), sans toucher a l'affichage : ainsi le bouton "Generer le rapport" y accede via
        # session_state sans relancer la simulation (Streamlit reexecute tout a chaque clic).
        from geomet_curves import performance_row
        unit_teneur = "g/t" if element == "Au" else "%"
        etages_rapport = []
         # Nommage des etages par leur voie, numerotee UNIQUEMENT si la voie se repete, car en
        # multi-voies "Etage 1/2/3" est moins parlant que "Flottation 1", "Flottation 2" : ainsi
        # le rapport nomme chaque etage par sa fonction. Voie unique -> pas de numero.
        from collections import Counter
        compteur_voies = Counter(s["unit_type"] for s in stages)
        rangs_voies = {}
        node_outputs = result.get("node_outputs", {})
        # Metaux cibles distincts du circuit (pour evaluer le rejet final sur chacun), en
        # preservant l'ordre d'apparition, car un circuit polymetallique cible plusieurs metaux.
        metaux_cibles = []
        for s in stages:
            if s["unit_type"] in ("shaking_table", "spiral", "falcon", "magnetic", "flotation"):
                m = s.get("metal", element)
                if m not in metaux_cibles:
                    metaux_cibles.append(m)
        lignes_perf = []          # lignes du tableau (etage, flux, metal, perfs)
        stages_sep = [s for s in stages
                      if s["unit_type"] in ("shaking_table", "spiral", "falcon",
                                            "magnetic", "flotation")]
        for s in stages:
            nom = s["name"]
            voie = s["unit_type"]
            reglages = dict(s.get("settings", {}))
            # Nom affiche : voie traduite, + numero de rang si la voie se repete dans le circuit.
            label_voie = route_label(voie, lang)
            if compteur_voies[voie] > 1:
                rangs_voies[voie] = rangs_voies.get(voie, 0) + 1
                nom_affiche = f"{label_voie} {rangs_voies[voie]}"
            else:
                nom_affiche = label_voie
            etage = {"nom": nom_affiche, "voie": voie, "reglages": reglages}
            if voie == "ball_mill":
                feed_in = stage_feeds.get(nom)
                ground = mill_outputs.get(nom)
                if feed_in is not None and ground is not None:
                    etage["resultat"] = {"type": "broyage",
                                         "p80_in": round(feed_in.p80_um, 1),
                                         "p80_out": round(ground.p80_um, 1)}
                    etage["courbes"] = {"psd_out": list(ground.psd_curve),
                                        "p80_out": round(ground.p80_um, 1)}
            elif voie == "hydrocyclone":
                cyc = result.get("cyclone_outputs", {}).get(nom)
                if cyc is not None:
                    over, under = cyc["overflow"], cyc["underflow"]
                    etage["resultat"] = {"type": "cyclone",
                                         "p80_over": round(over.p80_um, 1),
                                         "p80_under": round(under.p80_um, 1)}
                    from classification import cyclone_cutpoint
                    d50_c, sharp_c = cyclone_cutpoint(
                        s["settings"].get("diameter_cm", 15.0),
                        s["settings"].get("pressure_kpa", 100.0),
                        pct_solids=s["settings"].get("pct_solids", 50.0))
                    etage["courbes"] = {"d50": d50_c, "sharpness": sharp_c}
            else:
                # Separateur : on lit concentre ET rejet depuis node_outputs, evalues sur le
                # metal cible de CET etage, par rapport a son alimentation reelle (performance
                # locale physique). Le dernier separateur donne "Produit final" (concentre) et
                # "Rejet final" (rejet) ; les autres "Concentre" et "Rejet".
                metal_i = s.get("metal", element)
                stage_feed_i = stage_feeds.get(nom, feed)
                u_i = "g/t" if metal_i == "Au" else "%"
                outs_i = node_outputs.get(nom, {})
                conc = outs_i.get("concentre")
                rej = outs_i.get("rejet")
                est_dernier = (s is stages_sep[-1]) if stages_sep else False
                if conc is not None:
                    rc = performance_row(stage_feed_i, conc, metal_i)
                    etage["resultat"] = {
                        "type": "concentre", "metal": metal_i,
                        "recuperation": rc.get(f"recup_metal_{metal_i}_%", 0) / 100.0,
                        "teneur": f"{rc.get(f'teneur_{metal_i}_{u_i}', '-')} {u_i} {metal_i}"}
                    lignes_perf.append({
                        "etage": nom_affiche,
                        "flux": ("Produit final" if est_dernier else "Concentre"),
                        "metal": metal_i, "masse": rc.get("masse_tph", "-"),
                        "recup_masse": rc.get("recup_massique_%", "-"),
                        "teneur": rc.get(f"teneur_{metal_i}_{u_i}", "-"), "unite": u_i,
                        "recup_metal": rc.get(f"recup_metal_{metal_i}_%", "-")})
                if rej is not None:
                    # Rejet LOCAL de l'etage (par rapport a son alimentation). Meme pour le
                    # dernier etage on garde "Rejet" (local) : le rejet final GLOBAL est traite
                    # a part (tableau multi-metal) pour eviter le doublon local/global.
                    rr = performance_row(stage_feed_i, rej, metal_i)
                    lignes_perf.append({
                        "etage": nom_affiche, "flux": "Rejet",
                        "metal": metal_i, "masse": rr.get("masse_tph", "-"),
                        "recup_masse": rr.get("recup_massique_%", "-"),
                        "teneur": rr.get(f"teneur_{metal_i}_{u_i}", "-"), "unite": u_i,
                        "recup_metal": rr.get(f"recup_metal_{metal_i}_%", "-")})
            etages_rapport.append(etage)
                # Performance GLOBALE par metal : recuperation du concentre de chaque etage rapportee a
        # l'ALIMENTATION du circuit (pas a l'alimentation locale de l'etage), car c'est le vrai
        # bilan de valorisation d'ensemble : ainsi on voit quelle part de chaque metal present
        # dans le minerai brut finit dans son concentre.
        perf_globale = []
        for s in stages_sep:
            m = s.get("metal", element)
            outs_m = node_outputs.get(s["name"], {})
            conc_m = outs_m.get("concentre")
            if conc_m is not None:
                u_m = "g/t" if m == "Au" else "%"
                rg = performance_row(feed, conc_m, m)   # reference = alimentation GLOBALE
                perf_globale.append({
                    "metal": m, "masse": rg.get("masse_tph", "-"),
                    "teneur": rg.get(f"teneur_{m}_{u_m}", "-"), "unite": u_m,
                    "recup_metal": rg.get(f"recup_metal_{m}_%", "-")})
                # Bilan matiere : la somme des masses sortantes (concentres de chaque etage + rejet final)
        # doit egaler l'alimentation, car la masse se conserve : ainsi on verifie le bouclage.
        masse_concentres = sum(c.solids_tph for c in concentrates.values())
        masse_rejet_final = tail.solids_tph if tail is not None else 0.0
        masse_totale_sortie = masse_concentres + masse_rejet_final
                # Bilan metal complet : ventilation de CHAQUE metal cible sur TOUS les flux de sortie
        # (concentre de chaque etage + rejet final), car un concentre emporte aussi une part des
        # metaux non cibles (dispersion) : ainsi la somme par metal boucle a ~100% et montre ou
        # va reellement chaque metal (diagonale = selectivite, hors-diagonale = dispersion).
        # Colonnes = flux de sortie ; on prend les concentres de chaque separateur + le rejet final.
        flux_sortie = []
        for s in stages_sep:
            outs_s = node_outputs.get(s["name"], {})
            conc_s = outs_s.get("concentre")
            if conc_s is not None:
                flux_sortie.append((s["name"], conc_s))
        if tail is not None:
            flux_sortie.append(("__rejet_final__", tail))

        bilan_croise = {"flux_labels": [], "lignes": []}
        # Labels de colonnes : nom affiche de chaque etage + "Rejet final".
        # On reconstruit les noms affiches en reparcourant stages_sep avec le meme comptage.
        from collections import Counter as _C
        _cnt = _C(s["unit_type"] for s in stages)
        _rangs = {}
        labels_flux = []
        for s in stages_sep:
            v = s["unit_type"]
            lv = route_label(v, lang)
            if _cnt[v] > 1:
                _rangs[v] = _rangs.get(v, 0) + 1
                labels_flux.append(f"{lv} {_rangs[v]}")
            else:
                labels_flux.append(lv)
        labels_flux.append("__rejet_final__")   # traduit a l'affichage
        bilan_croise["flux_labels"] = labels_flux

        for m in metaux_cibles:
            ligne = {"metal": m, "valeurs": [], "total": 0.0}
            for (_, stream) in flux_sortie:
                rec = metal_recovery(feed, stream, m)   # % vs alimentation globale
                ligne["valeurs"].append(round(rec, 2))
                ligne["total"] += rec
            ligne["total"] = round(ligne["total"], 2)
            bilan_croise["lignes"].append(ligne)
        bilan_matiere = {
            "alimentation": round(feed.solids_tph, 2),
            "somme_concentres": round(masse_concentres, 2),
            "rejet_final": round(masse_rejet_final, 2),
            "total_sortie": round(masse_totale_sortie, 2),
            "ecart_pct": round(100.0 * (masse_totale_sortie - feed.solids_tph)
                               / feed.solids_tph, 2) if feed.solids_tph else 0.0,
        }
        # Rejet final evalue sur CHAQUE metal cible du circuit, car en polymetallique le rejet
        # terminal contient les residus de tous les metaux vises : ainsi on voit ce qui a echappe
        # de chaque metal. Evalue par rapport a l'alimentation GLOBALE (recuperation d'ensemble).
        rejet_final_multi = []
        if tail is not None:
            for m in metaux_cibles:
                u_m = "g/t" if m == "Au" else "%"
                rf = performance_row(feed, tail, m)
                rejet_final_multi.append({
                    "metal": m, "masse": rf.get("masse_tph", "-"),
                    "recup_masse": rf.get("recup_massique_%", "-"),
                    "teneur": rf.get(f"teneur_{m}_{u_m}", "-"), "unite": u_m,
                    "recup_metal": rf.get(f"recup_metal_{m}_%", "-")})
        donnees_rapport = {
            "lang": lang, "minerai": profile_name or "-",
            "metal_suivi": ", ".join(metaux_cibles) if metaux_cibles else element,
            "f80_um": round(feed.p80_um, 1), "mode": "multi",
            "grid": list(st.session_state["grid"]),
            "psd_entree": list(feed.psd_curve),
            "psd_mode": "freq",
            "etages": etages_rapport,
            "perf_polymetal": {"lignes": lignes_perf,
                               "rejet_final_multimetal": rejet_final_multi,
                               "perf_globale": perf_globale,
                               "bilan_matiere": bilan_matiere,
                               "bilan_croise": bilan_croise},
            # Flowsheet du rapport : schema, tableau des flux, grandeurs des equipements et
            # charge circulante, lus sur le circuit RESOLU (boucles comprises).
            "flowsheet": collect_flowsheet_data(
                stages, result["flowsheet"]["connections"], node_outputs, stage_feeds, feed,
                circulating=circ),
        }
        st.session_state["donnees_rapport"] = donnees_rapport
        afficher_bloc_rapport(lang)

    elif not res_is_circuit:
        unit_type = st.session_state["unit_type"]
        settings = st.session_state["settings"]
        grid_s = st.session_state["grid"]

        # Aiguillage selon la voie : broyeur et hydrocyclone ne produisent pas concentre/rejet.
        if unit_type == "ball_mill":
            # Broyeur seul : on applique le preset materiau puis on broie, et on montre l'effet
            # sur la granulometrie (P80 avant/apres + PSD), car un broyeur ne separe pas mais
            # reduit la taille.
            import copy as _copy
            import population_grinding as pg
            from comminution import grind_stream
            mat_s = settings.get("materiau", "personnalise")
            wi_eff = pg.material_work_index(mat_s)
            if wi_eff is None:
                wi_eff = settings.get("work_index", 15.0)
            ground = _copy.deepcopy(feed)
            grind_stream(ground, work_index=wi_eff,
                         energy_kwht=settings.get("energy_kwht", 10.0),
                         grid=grid_s, apply_p80_func=apply_p80,
                         pct_solids=settings.get("pct_solids", 75.0),
                         mode=settings.get("mode", "humide"),
                         filling_pct=settings.get("filling_pct", 37.0),
                         comblement_u=settings.get("comblement_u", 1.0),
                         modele=settings.get("modele_broyage", "bond"),
                         ball_distribution=settings.get("ball_distribution"),
                         materiau=mat_s,
                         energy_mode=settings.get("energy_mode", "energie_specifique"),
                         power_kw=settings.get("power_kw"))
            st.subheader(t("performance", lang, el=element))
            st.write(t("mill_result", lang, p_in=round(feed.p80_um, 1),
                       p_out=round(ground.p80_um, 1),
                       e=round(getattr(ground, "specific_energy_kwht",
                                       settings.get("energy_kwht", 0)), 2), wi=wi_eff))
            view_s = st.radio(t("psd_view", lang),
                              [t("psd_view_freq", lang), t("psd_view_cum", lang)],
                              horizontal=True, key="psdview_simple_mill")
            mode_s = "cum" if view_s == t("psd_view_cum", lang) else "freq"
            plot_psd(grid_s, ground.psd_curve, ground.p80_um, mode_s, lang)
            st.session_state["simple_result"] = {"type": "broyage", "ground": ground}
            # Collecte pour le rapport (mode simple, broyeur seul).
            st.session_state["donnees_rapport"] = {
                "lang": lang, "minerai": profile_name or "-", "metal_suivi": element,
                "f80_um": round(feed.p80_um, 1), "mode": "simple",
                "grid": list(grid_s), "psd_entree": list(feed.psd_curve), "psd_mode": "freq",
                "etages": [{"nom": route_label("ball_mill", lang), "voie": "ball_mill",
                            "reglages": dict(settings),
                            "resultat": {"type": "broyage", "p80_in": round(feed.p80_um, 1),
                                         "p80_out": round(ground.p80_um, 1)},
                            "courbes": {"psd_out": list(ground.psd_curve),
                                        "p80_out": round(ground.p80_um, 1)}}],
                "flowsheet": series_flowsheet_data(
                    feed, [{"name": "S1", "unit_type": "ball_mill", "settings": dict(settings)}],
                    {"S1": {"out": ground}}, {"S1": feed}),
            }
            st.markdown("---")
            afficher_bloc_rapport(lang)
            st.stop()

        if unit_type == "hydrocyclone":
            # Hydrocyclone seul : classification en deux flux (surverse/souverse) + courbe de
            # partage, car un cyclone trie par taille sans notion de concentre metal.
            from classification import classify_stream, cyclone_cutpoint
            over, under = classify_stream(
                feed, diameter_cm=settings.get("diameter_cm", 15.0),
                pressure_kpa=settings.get("pressure_kpa", 100.0), grid=grid_s,
                apply_p80_func=apply_p80, pct_solids=settings.get("pct_solids", 50.0),
                underflow_pct_solids=settings.get("underflow_pct_solids", 70.0),
                prop_lookup=prop_lookup, assay_func=assay_func)
            st.subheader(t("performance", lang, el=element))
            st.write(t("cyclone_result", lang,
                       m_over=round(over.solids_tph, 1), p_over=round(over.p80_um, 1),
                       m_under=round(under.solids_tph, 1), p_under=round(under.p80_um, 1),
                       cont=option_label(settings.get("continue_flux", "overflow"), lang)))
            d50_s, sharp_s = cyclone_cutpoint(
                settings.get("diameter_cm", 15.0), settings.get("pressure_kpa", 100.0),
                pct_solids=settings.get("pct_solids", 50.0))
            plot_partition_curve(grid_s, d50_s, sharp_s, lang)
            st.session_state["simple_result"] = {"type": "cyclone", "over": over,
                                                 "under": under, "d50": d50_s,
                                                 "sharpness": sharp_s}
            # Collecte pour le rapport (mode simple, hydrocyclone seul).
            st.session_state["donnees_rapport"] = {
                "lang": lang, "minerai": profile_name or "-", "metal_suivi": element,
                "f80_um": round(feed.p80_um, 1), "mode": "simple",
                "grid": list(grid_s), "psd_entree": list(feed.psd_curve), "psd_mode": "freq",
                "etages": [{"nom": route_label("hydrocyclone", lang), "voie": "hydrocyclone",
                            "reglages": dict(settings),
                            "resultat": {"type": "cyclone",
                                         "p80_over": round(over.p80_um, 1),
                                         "p80_under": round(under.p80_um, 1)},
                            "courbes": {"d50": d50_s, "sharpness": sharp_s}}],
                "flowsheet": series_flowsheet_data(
                    feed, [{"name": "S1", "unit_type": "hydrocyclone",
                            "settings": dict(settings)}],
                    {"S1": {"overflow": over, "underflow": under}}, {"S1": feed}),
            }
            st.markdown("---")
            afficher_bloc_rapport(lang)
            st.stop()

        # Separateurs classiques (gravite, magnetique, flottation) : concentre / rejet.
        unit = SeparationUnit(unit_type, settings)
        conc, rejet = apply_unit_ui(feed, unit, prop_lookup=prop_lookup, assay_func=assay_func,
                                    direct_d50=st.session_state.get("direct_d50"),
                                    direct_ep=st.session_state.get("direct_ep"))

        st.subheader(t("performance", lang, el=element))
        perf_table(feed, [(t("concentrate", lang), conc), (t("tailings", lang), rejet)], element)

        # Collecte pour le rapport (mode simple, separateur seul) : concentre + rejet sur le
        # metal suivi global (un seul etage, un seul metal).
        _u = "g/t" if element == "Au" else "%"
        _rc = performance_row(feed, conc, element)
        _rr = performance_row(feed, rejet, element)
        st.session_state["donnees_rapport"] = {
            "lang": lang, "minerai": profile_name or "-", "metal_suivi": element,
            "f80_um": round(feed.p80_um, 1), "mode": "simple",
            "grid": list(grid_s), "psd_entree": list(feed.psd_curve), "psd_mode": "freq",
            "etages": [{"nom": route_label(unit_type, lang), "voie": unit_type,
                        "reglages": dict(settings),
                        "resultat": {"type": "concentre", "metal": element,
                                     "recuperation": _rc.get(f"recup_metal_{element}_%", 0) / 100.0,
                                     "teneur": f"{_rc.get(f'teneur_{element}_{_u}', '-')} {_u} {element}"}}],
            "perf_polymetal": {"lignes": [
                {"etage": route_label(unit_type, lang), "flux": "Produit final", "metal": element,
                 "masse": _rc.get("masse_tph", "-"), "recup_masse": _rc.get("recup_massique_%", "-"),
                 "teneur": _rc.get(f"teneur_{element}_{_u}", "-"), "unite": _u,
                 "recup_metal": _rc.get(f"recup_metal_{element}_%", "-")},
                {"etage": route_label(unit_type, lang), "flux": "Rejet final", "metal": element,
                 "masse": _rr.get("masse_tph", "-"), "recup_masse": _rr.get("recup_massique_%", "-"),
                 "teneur": _rr.get(f"teneur_{element}_{_u}", "-"), "unite": _u,
                 "recup_metal": _rr.get(f"recup_metal_{element}_%", "-")}]},
            "flowsheet": series_flowsheet_data(
                feed, [{"name": "S1", "unit_type": unit_type, "settings": dict(settings),
                        "metal": element}],
                {"S1": {"concentre": conc, "rejet": rejet}}, {"S1": feed}),
        }

        st.markdown("---")
        st.subheader(t("gr_curve_title", lang))
        st.caption(t("gr_curve_simple_caption", lang))
        params = SWEEP_PARAMS.get(unit_type, [])
        if not params:
            st.info(t("no_sweep_param", lang))
        else:
           # On affiche les libelles traduits mais 'csweep' reste la cle technique, car
            # SEPARATION_SPECS et la fonction de courbe l'attendent : ainsi on traduit a
            # l'affichage seulement.
            csweep_display = [param_label(p, lang) for p in params]
            csweep_picked = st.selectbox(t("sweep_param", lang), options=csweep_display,
                                         key="sweep_simple")
            csweep = params[csweep_display.index(csweep_picked)]
            rule = SEPARATION_SPECS[unit_type].get(csweep, {})
            vmin = float(rule.get("min", 0.0))
            vmax = float(rule.get("max", 1.0))
            c1, c2 = st.columns(2)
            lo = c1.number_input(t("min_val", lang), value=vmin, key=f"lo_s_{csweep}")
            hi = c2.number_input(t("max_val", lang), value=vmax, key=f"hi_s_{csweep}")
            if st.button(t("trace_curve", lang), key="trace_simple"):
                pts = grade_recovery_simple(
                    feed, unit_type, settings, csweep, np.linspace(lo, hi, 12),
                    element, prop_lookup=prop_lookup, assay_func=assay_func)
                plot_grade_recovery(pts, element, csweep,
                                    t("gr_title_simple", lang, el=element, p=param_label(csweep, lang)),
                                    sweep_label=param_label(csweep, lang))

        if unit_type == "flotation":
            st.markdown("---")
            st.subheader(t("kinetics_title", lang))
            st.caption(t("kinetics_caption", lang))
            if st.button(t("trace_kinetics", lang), key="trace_kinetics"):
                unit_k = SeparationUnit(unit_type, settings)
                curves = kinetics_curve(feed, unit_k, mineral_props=prop_lookup)
                fig, ax = plt.subplots(figsize=(7, 5))
                for mineral, (times, recs) in curves.items():
                    ax.plot(times, recs, "-", lw=2, label=mineral)
                ax.set_xlabel(t("time_axis", lang))
                ax.set_ylabel(t("recovery_pct", lang))
                ax.set_title(t("kinetics_plot_title", lang))
                ax.grid(True, alpha=0.3)
                ax.legend(fontsize=8)
                ax.set_ylim(0, 100)
                fig.tight_layout()
                st.pyplot(fig)
                st.caption(t("kinetics_foot", lang, t=settings.get("residence_min", 0)))

        afficher_bloc_rapport(lang)

    else:  # Circuit
        stage_configs = st.session_state["stage_configs"]
        if len(stage_configs) == 0:
            st.error(t("define_stage_err", lang))
            st.stop()
        result = run_differential_circuit(feed, stage_configs,
                                          prop_lookup=prop_lookup, assay_func=assay_func)
        concentrates = result["concentrates"]
        tail = result["final_tail"]

        st.subheader(t("performance", lang, el=element))
        # Metaux valorisables presents dans le minerai (pas le metal global grise), pour afficher
        # les performances de façon coherente avec le rapport : ainsi chaque flux est evalue sur
        # les metaux reellement vises.
        _metaux_diff = []
        for mm in ["Cu", "Zn", "Pb", "Au", "Ag", "Fe", "Ni", "Co", "Sn"]:
            teneur = feed.assays.get(mm, feed.assays.get(f"{mm}_gt", 0))
            if teneur and teneur > 0.01:
                _metaux_diff.append(mm)
        if not _metaux_diff:
            _metaux_diff = [element]
        # Un tableau de performances par metal suivi : concentres + rejet final evalues sur ce metal.
        streams_named = [(f"{t('concentrate', lang)} {name}", c)
                         for name, c in concentrates.items()]
        streams_named.append((t("final_tail", lang), tail))
        for mm in _metaux_diff:
            st.markdown(f"**{mm}**")
            perf_table(feed, streams_named, mm)

        st.markdown("---")
        st.subheader(t("gr_curve_title", lang))
        st.caption(t("gr_curve_circuit_caption", lang))
        conc_names = list(concentrates.keys())
        stage_names = [c["name"] for c in stage_configs]
        c1, c2, c3 = st.columns(3)
        target_conc = c1.selectbox(t("tracked_conc", lang), options=conc_names, key="tc")
        stage_lbl = c2.selectbox(t("stage_to_set", lang), options=stage_names, key="stg")
        # Libelles traduits, cle technique conservee pour le calcul.
        sweep_p_keys = ["pulp_ph", "collector_gpt"]
        sweep_p_display = [param_label(k, lang) for k in sweep_p_keys]
        sweep_p_picked = c3.selectbox(t("parameter", lang), options=sweep_p_display, key="sp")
        sweep_p = sweep_p_keys[sweep_p_display.index(sweep_p_picked)]
        stage_index = stage_names.index(stage_lbl)
        d1, d2 = st.columns(2)
        default_min = 7.0 if sweep_p == "pulp_ph" else 20.0
        default_max = 11.5 if sweep_p == "pulp_ph" else 300.0
        lo = d1.number_input(t("min_val", lang), value=default_min, key=f"lo_c_{sweep_p}")
        hi = d2.number_input(t("max_val", lang), value=default_max, key=f"hi_c_{sweep_p}")
        if st.button(t("trace_curve", lang), key="trace_circuit"):
            pts = grade_recovery_circuit(
                feed, stage_configs, stage_index, sweep_p, np.linspace(lo, hi, 12),
                element, target_conc, prop_lookup=prop_lookup, assay_func=assay_func)
            plot_grade_recovery(
                pts, element, sweep_p,
                t("gr_title_circuit", lang, el=element, c=target_conc, p=sweep_p, s=stage_lbl),
                sweep_label=param_label(sweep_p, lang))

        # Collecte pour le rapport (flottation differentielle) : meme detail que le multi-voies
        # (concentres par etage, bilan croise metaux x flux, bilan matiere), mais sans metal cible
        # par etage : on suit TOUS les metaux valorisables presents dans le minerai (option 3).
        metaux_suivis = []
        for mm in ["Cu", "Zn", "Pb", "Au", "Ag", "Fe", "Ni", "Co", "Sn"]:
            teneur = feed.assays.get(mm, feed.assays.get(f"{mm}_gt", 0))
            if teneur and teneur > 0.01:
                metaux_suivis.append(mm)
        flux_sortie = [(name, c) for name, c in concentrates.items()]
        flux_sortie.append(("__rejet_final__", tail))
        labels_flux = list(concentrates.keys()) + ["__rejet_final__"]
        etages_diff = []
        for name, conc in concentrates.items():
            cfg = next((c for c in stage_configs if c["name"] == name), {})
            etages_diff.append({
                "nom": name, "voie": "flotation",
                "reglages": {k: v for k, v in cfg.items() if k != "name"},
                "resultat": {"type": "concentre_diff"}})
        # Flowsheet differentiel : etages de flottation en serie, le rejet de chacun alimente le
        # suivant (son rejet = l'alimentation de l'etage suivant, ou le rejet final).
        _noms_diff = [c["name"] for c in stage_configs]
        _fs_stages_diff = [{"name": c["name"], "unit_type": "flotation",
                            "settings": {k: v for k, v in c.items() if k != "name"}}
                           for c in stage_configs]
        _sf = result.get("stage_feeds", {})
        _fs_outs_diff = {}
        for _i, _n in enumerate(_noms_diff):
            _rej = _sf.get(_noms_diff[_i + 1]) if _i + 1 < len(_noms_diff) else tail
            _fs_outs_diff[_n] = {"concentre": concentrates.get(_n), "rejet": _rej}
        bilan_croise = {"flux_labels": labels_flux, "lignes": []}
        for m in metaux_suivis:
            ligne = {"metal": m, "valeurs": [], "total": 0.0}
            for (_, stream) in flux_sortie:
                rec = metal_recovery(feed, stream, m)
                ligne["valeurs"].append(round(rec, 2))
                ligne["total"] += rec
            ligne["total"] = round(ligne["total"], 2)
            bilan_croise["lignes"].append(ligne)
        masse_conc = sum(c.solids_tph for c in concentrates.values())
        masse_rej = tail.solids_tph if tail is not None else 0.0
        bilan_matiere = {
            "alimentation": round(feed.solids_tph, 2),
            "somme_concentres": round(masse_conc, 2),
            "rejet_final": round(masse_rej, 2),
            "total_sortie": round(masse_conc + masse_rej, 2),
            "ecart_pct": round(100.0 * (masse_conc + masse_rej - feed.solids_tph)
                               / feed.solids_tph, 2) if feed.solids_tph else 0.0,
        }
        rejet_final_multi = []
        for m in metaux_suivis:
            u_m = "g/t" if m in ("Au", "Ag") else "%"
            rf = performance_row(feed, tail, m)
            rejet_final_multi.append({
                "metal": m, "masse": rf.get("masse_tph", "-"),
                "recup_masse": rf.get("recup_massique_%", "-"),
                "teneur": rf.get(f"teneur_{m}_{u_m}", "-"), "unite": u_m,
                "recup_metal": rf.get(f"recup_metal_{m}_%", "-")})
        st.session_state["donnees_rapport"] = {
            "lang": lang, "minerai": profile_name or "-",
            "metal_suivi": ", ".join(metaux_suivis) if metaux_suivis else element,
            "f80_um": round(feed.p80_um, 1), "mode": "differentielle",
            "grid": list(st.session_state["grid"]),
            "psd_entree": list(feed.psd_curve), "psd_mode": "freq",
            "etages": etages_diff,
            "perf_polymetal": {"lignes": [], "rejet_final_multimetal": rejet_final_multi,
                               "perf_globale": [], "bilan_matiere": bilan_matiere,
                               "bilan_croise": bilan_croise},
            "flowsheet": series_flowsheet_data(feed, _fs_stages_diff, _fs_outs_diff,
                                               result.get("stage_feeds", {})),
        }
        afficher_bloc_rapport(lang)

else:
    if not use_custom_minerals and not is_circuit:
        st.info(t("info_configure", lang))
res_is_multi = st.session_state.get("is_multi", False)