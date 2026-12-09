"""
Generation de rapports PDF de simulation, car un outil professionnel doit produire un document
partageable resumant entrees, configuration, resultats et hypotheses : ainsi une simulation
devient un livrable. La logique PDF est isolee ici (testable sans Streamlit) ; l'interface ne
fait que declencher la generation et proposer le telechargement. Rapport bilingue (fr/en).
"""
import io
from datetime import datetime

from reportlab.lib.pagesizes import A4
from reportlab.lib.units import cm
from reportlab.lib import colors
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.platypus import (SimpleDocTemplate, Paragraph, Spacer, Table,
                                TableStyle, Image, KeepTogether)
from i18n import param_label, option_label, route_label, profile_label

import matplotlib
matplotlib.use("Agg")   # backend sans affichage, car on genere des images pour le PDF (pas d'ecran)
import matplotlib.pyplot as plt
import numpy as np

COULEUR_TITRE = colors.HexColor("#c0392b")
COULEUR_GRIS = colors.HexColor("#555555")

# Traductions du rapport, car l'utilisateur choisit la langue de generation : ainsi tous les
# libelles fixes du PDF sont centralises ici, comme dans i18n pour l'interface.
REPORT_TEXT = {
    "titre": {"fr": "Rapport de simulation géométallurgique",
              "en": "Geometallurgical simulation report"},
    "sous_titre": {"fr": "Simulateur de flowsheet", "en": "Flowsheet simulator"},
    "genere_le": {"fr": "généré le", "en": "generated on"},
    "en_construction": {"fr": "Rapport en construction", "en": "Report under construction"},
    "intro": {
        "fr": "Ce document est généré automatiquement à partir des résultats de la simulation. "
              "Les sections détaillées (paramètres d'entrée, configuration du circuit, résultats "
              "par étage, bilan global, courbes et hypothèses) seront ajoutées progressivement.",
        "en": "This document is generated automatically from the simulation results. The detailed "
              "sections (input parameters, circuit configuration, per-stage results, overall "
              "balance, curves and assumptions) will be added progressively.",
    },
        "sec_entrees": {"fr": "Paramètres d'entrée", "en": "Input parameters"},
    "sec_etages": {"fr": "Configuration et résultats par étage",
                   "en": "Per-stage configuration and results"},
    "sec_bilan": {"fr": "Bilan global", "en": "Overall balance"},
    "lbl_minerai": {"fr": "Minerai", "en": "Ore"},
    "lbl_metal": {"fr": "Métal suivi", "en": "Tracked metal"},
    "lbl_f80": {"fr": "F80 alimentation (µm)", "en": "Feed F80 (µm)"},
    "lbl_mode": {"fr": "Mode", "en": "Mode"},
    "mode_multi": {"fr": "Circuit multi-voies", "en": "Multi-route circuit"},
    "mode_simple": {"fr": "Séparation simple", "en": "Single separation"},
    "col_etage": {"fr": "Étage", "en": "Stage"},
    "col_voie": {"fr": "Voie", "en": "Route"},
    "col_reglages": {"fr": "Réglages principaux", "en": "Main settings"},
    "col_resultat": {"fr": "Résultat", "en": "Result"},
    "res_broyage": {"fr": "P80 : {p_in} -> {p_out} µm", "en": "P80: {p_in} -> {p_out} µm"},
    "res_cyclone": {"fr": "Surverse {p_over} µm / Souverse {p_under} µm",
                    "en": "Overflow {p_over} µm / Underflow {p_under} µm"},
    "res_concentre": {"fr": "Récup. {rec}% - Teneur {ten}",
                      "en": "Recovery {rec}% - Grade {ten}"},
    "bilan_recup": {"fr": "Récupération totale ({metal})", "en": "Total recovery ({metal})"},
    "bilan_teneur": {"fr": "Teneur finale du concentré", "en": "Final concentrate grade"},
    "sec_psd_entree": {"fr": "Distribution granulométrique d'entrée",
                       "en": "Feed particle size distribution"},
    "psd_entree_titre": {"fr": "PSD alimentation", "en": "Feed PSD"},
    "etage_bloc": {"fr": "Étage", "en": "Stage"},
    "psd_sortie_titre": {"fr": "PSD de sortie", "en": "Output PSD"},
    "lbl_reglages_bloc": {"fr": "Réglages", "en": "Settings"},
    "lbl_resultat_bloc": {"fr": "Résultat", "en": "Result"},
        "sec_hypotheses": {"fr": "Hypothèses et limites du modèle",
                       "en": "Model assumptions and limitations"},
    "hyp_texte": {
        "fr": "Ce rapport est produit par un modèle phénoménologique. Les résultats reflètent "
              "des tendances de variation et des ordres de grandeur cohérents avec la "
              "physique des procédés, non des prédictions certifiées. Les constantes du modèle "
              "sont partiellement calibrées sur des données publiées (broyage : Petrakis 2017, "
              "Nava 2020 ; hydrocyclone : corrélation de Plitt 1976), mais ne constituent pas "
              "une calibration de production pour un minerai spécifique. Toute décision "
              "industrielle doit s'appuyer sur des essais réels sur le minerai concerné.",
        "en": "This report is produced by a phenomenological model. The results reflect "
              "variation trends and orders of magnitude consistent with process physics, not "
              "certified predictions. The model constants are partially calibrated against "
              "published data (grinding: Petrakis 2017, Nava 2020; hydrocyclone: Plitt 1976 "
              "correlation), but do not constitute a production calibration for a specific ore. "
              "Any industrial decision must rely on actual test work on the ore concerned.",
    },
        "sec_performances": {"fr": "Performances par étage", "en": "Per-stage performance"},
    "perf_metal": {"fr": "Métal", "en": "Metal"},
    "perf_masse": {"fr": "Masse (t/h)", "en": "Mass (t/h)"},
    "perf_recup_masse": {"fr": "Récup. massique", "en": "Mass recovery"},
    "perf_teneur": {"fr": "Teneur", "en": "Grade"},
    "perf_recup_metal": {"fr": "Récup. métal", "en": "Metal recovery"},
    "produit_final": {"fr": "Produit final", "en": "Final product"},
    "col_flux": {"fr": "Flux", "en": "Stream"},
    "sec_rejet_multimetal": {"fr": "Rejet final par métal cible",
    "en": "Final tailings per target metal"},
    "sec_perf_globale": {"fr": "Performance globale par métal (vs alimentation)",
    "en": "Overall performance per metal (vs feed)"},
    "perf_recup_metal_glob": {"fr": "Récup. métal globale", "en": "Overall metal recovery"},
    "sec_bilan_matiere": {"fr": "Bilan matière (bouclage)", "en": "Mass balance (closure)"},
    "bm_alim": {"fr": "Alimentation", "en": "Feed"},
    "bm_conc": {"fr": "Somme des concentrés", "en": "Sum of concentrates"},
    "bm_rejet": {"fr": "Rejet final", "en": "Final tailings"},
    "bm_total": {"fr": "Total sortie (concentrés + rejet)", "en": "Total output (conc. + tails)"},
    "bm_ecart": {"fr": "Écart de bouclage", "en": "Closure error"},
    "sec_bilan_croise": {"fr": "Bilan métal complet (ventilation sur tous les flux)",
    "en": "Complete metal balance (split over all streams)"},
    "bilan_croise_note": {
        "fr": "Récupération de chaque métal dans chaque flux de sortie (vs alimentation). "
              "La diagonale reflète la sélectivité ; le total par métal doit avoisiner 100%.",
        "en": "Recovery of each metal in each output stream (vs feed). The diagonal reflects "
              "selectivity; the total per metal should approach 100%."},
    "bc_rejet_final": {"fr": "Rejet final", "en": "Final tails"},
    "bc_total": {"fr": "Total", "en": "Total"},
    "lbl_metaux": {"fr": "Métaux suivis", "en": "Tracked metals"},
    # --- Flowsheet ---
    "sec_flowsheet": {"fr": "Schéma du circuit (flowsheet)", "en": "Circuit flowsheet"},
    "fs_legende": {
        "fr": "Flux numérotés (débit de solides indiqué). Trait plein noir : ligne principale ; "
              "bleu : produits sortant du circuit ; rouge : rejet final ; tirets orange : "
              "recirculation, avec la charge circulante (CC) en % de l'alimentation fraîche.",
        "en": "Numbered streams (solids flow rate shown). Solid black: main line; blue: products "
              "leaving the circuit; red: final tailings; orange dashes: recycle, with the "
              "circulating load (CL) as % of fresh feed."},
    "sec_flux": {"fr": "Tableau des flux", "en": "Stream table"},
    "fx_no": {"fr": "N°", "en": "No."},
    "fx_de_vers": {"fr": "De → Vers", "en": "From → To"},
    "fx_solides": {"fr": "Solides (t/h)", "en": "Solids (t/h)"},
    "fx_eau": {"fr": "Eau (m³/h)", "en": "Water (m³/h)"},
    "fx_pct": {"fr": "% solides", "en": "% solids"},
    "fx_p80": {"fr": "P80 (µm)", "en": "P80 (µm)"},
    "fx_sortie": {"fr": "Sortie", "en": "Out"},
    "sec_equip": {"fr": "Caractéristiques des équipements", "en": "Equipment data"},
    "eq_col_equip": {"fr": "Équipement", "en": "Equipment"},
    "eq_col_carac": {"fr": "Grandeurs clés", "en": "Key figures"},
    "eq_debit": {"fr": "Débit traité", "en": "Throughput"},
    "eq_dont_recirc": {"fr": "recirculation comprise", "en": "incl. recycle"},
    "eq_puissance": {"fr": "Puissance absorbée", "en": "Power draw"},
    "eq_energie": {"fr": "Énergie spécifique", "en": "Specific energy"},
    "eq_wi": {"fr": "Bond Wi", "en": "Bond Wi"},
    "eq_rr": {"fr": "rapport de réduction", "en": "reduction ratio"},
    "eq_pct_sol": {"fr": "% solides", "en": "% solids"},
    "eq_remplissage": {"fr": "remplissage", "en": "filling"},
    "eq_diam": {"fr": "Diamètre", "en": "Diameter"},
    "eq_pression": {"fr": "pression", "en": "pressure"},
    "eq_split": {"fr": "Partage solides vers souverse", "en": "Solids split to underflow"},
    "eq_split_eau": {"fr": "eau vers souverse", "en": "water to underflow"},
    "eq_surverse": {"fr": "surverse", "en": "overflow"},
    "eq_souverse": {"fr": "souverse", "en": "underflow"},
    "eq_pull": {"fr": "Récupération massique", "en": "Mass pull"},
    "eq_recup": {"fr": "Récupération", "en": "Recovery"},
    "eq_vs_etage": {"fr": "vs alimentation de l'étage", "en": "vs stage feed"},
    "eq_vs_circuit": {"fr": "vs alimentation du circuit", "en": "vs circuit feed"},
    "eq_teneur_conc": {"fr": "teneur du concentré", "en": "concentrate grade"},
    "eq_puissance_tot": {"fr": "Puissance de broyage installée (somme)",
                         "en": "Total grinding power draw"},
    "cc_ligne": {"fr": "Charge circulante — flux {n} ({de} → {vers}) : {tph} t/h, soit {pct} % "
                       "de l'alimentation fraîche.",
                 "en": "Circulating load — stream {n} ({de} → {vers}): {tph} t/h, i.e. {pct} % "
                       "of fresh feed."},
    "cc_statut": {"fr": "Bouclage du circuit : {statut} ({n} itérations).",
                  "en": "Circuit closure: {statut} ({n} iterations)."},
    "cc_converged": {"fr": "convergé", "en": "converged"},
    "cc_diverged": {"fr": "divergent — chiffres non fiables", "en": "diverged — figures unreliable"},
    "cc_too_high": {"fr": "charge circulante trop élevée — chiffres non fiables",
                    "en": "circulating load too high — figures unreliable"},
    "cc_max_iter": {"fr": "non convergé (itérations maximales atteintes)",
                    "en": "not converged (iteration limit reached)"},
}

def pdf_vers_images(pdf_bytes, zoom=2.0):
    """Convertit chaque page d'un PDF (bytes) en image PNG (bytes), car Streamlit n'affiche pas
    un PDF nativement : ainsi on previsualise le rapport page par page dans l'app avant
    telechargement. zoom augmente la resolution de rendu (2.0 = 144 dpi, net a l'ecran).
    Renvoie une liste de bytes PNG, une par page."""
    import fitz  # pymupdf
    images = []
    doc = fitz.open(stream=pdf_bytes, filetype="pdf")
    try:
        matrice = fitz.Matrix(zoom, zoom)
        for page in doc:
            pix = page.get_pixmap(matrix=matrice)
            images.append(pix.tobytes("png"))
    finally:
        doc.close()
    return images

def _rt(cle, lang):
    """Renvoie le texte du rapport pour une cle et une langue, avec repli sur le francais si la
    langue est absente, car un libelle manquant ne doit jamais casser la generation."""
    entree = REPORT_TEXT.get(cle, {})
    return entree.get(lang, entree.get("fr", cle))


def _styles():
    """Feuille de styles du rapport, car reportlab a besoin de styles nommes pour les
    paragraphes : ainsi on centralise titres, sous-titres et corps de texte."""
    base = getSampleStyleSheet()
    styles = {}
    styles["titre"] = ParagraphStyle("titre", parent=base["Title"],
                                     textColor=COULEUR_TITRE, fontSize=20, spaceAfter=6)
    styles["soustitre"] = ParagraphStyle("soustitre", parent=base["Normal"],
                                         textColor=COULEUR_GRIS, fontSize=10, spaceAfter=14)
    styles["section"] = ParagraphStyle("section", parent=base["Heading2"],
                                       textColor=COULEUR_TITRE, fontSize=13, spaceBefore=12,
                                       spaceAfter=6)
    styles["corps"] = ParagraphStyle("corps", parent=base["Normal"], fontSize=10,
                                     spaceAfter=6, leading=14)
    return styles

def _table_style():
    """Style de tableau reutilisable (en-tete colore, lignes alternees), car les resultats sont
    plus lisibles en tableau : ainsi tous les tableaux du rapport ont la meme apparence."""
    return TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), COULEUR_TITRE),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
        ("FONTSIZE", (0, 0), (-1, -1), 9),
        ("GRID", (0, 0), (-1, -1), 0.5, colors.HexColor("#cccccc")),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f5f5f5")]),
        ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("TOPPADDING", (0, 0), (-1, -1), 4),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
    ])


def _section_entrees(donnees, styles, lang):
    """Construit la section 'parametres d'entree' : minerai, metal, F80, mode."""
    els = [Paragraph(_rt("sec_entrees", lang), styles["section"])]
    mode_txt = _rt("mode_multi" if donnees["mode"] == "multi" else "mode_simple", lang)
    lignes = [
        [_rt("lbl_minerai", lang), profile_label(donnees.get("minerai", "-"), lang)],
        [_rt("lbl_metaux" if donnees.get("mode") in ("multi", "differentielle") else "lbl_metal",
             lang), str(donnees.get("metal_suivi", "-"))],
        [_rt("lbl_f80", lang), str(donnees.get("f80_um", "-"))],
        [_rt("lbl_mode", lang), mode_txt],
    ]
    t = Table(lignes, colWidths=[6 * cm, 9 * cm])
    t.setStyle(_table_style())
    els.append(t)
    return els


def _resume_reglages(reglages, lang):
    """Resume compact des reglages d'un etage avec les LIBELLES traduits (pas les cles), car le
    rapport doit etre lisible comme l'interface : ainsi 'energy_kwht=10' devient 'Energie
    specifique (kWh/t) : 10'. Les valeurs qui sont des options (ex. materiau=quartz) sont aussi
    traduites via option_label. On limite a 4 reglages pour ne pas surcharger le tableau."""
    if not reglages:
        return "-"
    parties = []
    for k, v in list(reglages.items())[:4]:
        libelle = param_label(k, lang)
        # Si la valeur est une chaine (probablement une option), on tente sa traduction ;
        # sinon (nombre), on l'affiche telle quelle.
        if isinstance(v, str):
            valeur = option_label(v, lang)
        else:
            valeur = v
        parties.append(f"{libelle} : {valeur}")
    return " ; ".join(parties)


def _resultat_etage(etage, lang):
    """Formate le resultat d'un etage selon son type (broyage, cyclone, concentre), car chaque
    voie produit un resultat de nature differente : ainsi le tableau reste homogene."""
    r = etage.get("resultat", {})
    typ = r.get("type")
    if typ == "broyage":
        return _rt("res_broyage", lang).format(p_in=r.get("p80_in", "-"),
                                               p_out=r.get("p80_out", "-"))
    if typ == "cyclone":
        return _rt("res_cyclone", lang).format(p_over=r.get("p80_over", "-"),
                                              p_under=r.get("p80_under", "-"))
    if typ == "concentre":
        rec = round(r.get("recuperation", 0) * 100, 1)
        ten = r.get("teneur", "-")
        return _rt("res_concentre", lang).format(rec=rec, ten=ten)
    return "-"


def _section_etages(donnees, styles, lang):
    """Construit une FICHE par etage (petit tableau recap + courbe dessous si disponible), car
    afficher la courbe juste sous son etage donne le meilleur contexte de lecture : ainsi chaque
    etage forme un bloc autonome, plus parlant qu'un tableau global suivi de courbes isolees."""
    els = [Paragraph(_rt("sec_etages", lang), styles["section"])]
    for e in donnees.get("etages", []):
        # Titre de l'etage : "Etage X - Voie".
        titre_etage = str(e.get("nom", "-"))   # le nom contient deja la voie (+ numero si repetee)
        els.append(Paragraph(titre_etage, styles["corps"]))
        # Petit tableau recap : reglages | resultat.
        lignes = [[
            Paragraph(f"<b>{_rt('lbl_reglages_bloc', lang)}</b><br/>"
                      f"{_resume_reglages(e.get('reglages', {}), lang)}", styles["corps"]),
            Paragraph(f"<b>{_rt('lbl_resultat_bloc', lang)}</b><br/>"
                      f"{_resultat_etage(e, lang)}", styles["corps"]),
        ]]
        t = Table(lignes, colWidths=[9 * cm, 6 * cm])
        t.setStyle(TableStyle([
            ("GRID", (0, 0), (-1, -1), 0.5, colors.HexColor("#cccccc")),
            ("VALIGN", (0, 0), (-1, -1), "TOP"),
            ("TOPPADDING", (0, 0), (-1, -1), 5),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
            ("LEFTPADDING", (0, 0), (-1, -1), 6),
            ("BACKGROUND", (0, 0), (-1, -1), colors.HexColor("#f9f9f9")),
        ]))
        els.append(t)
        # Courbe sous l'etage selon le type : broyeur -> PSD de sortie ; hydrocyclone -> courbe
        # de partage (Tromp). On affiche la courbe juste sous sa fiche pour le meilleur contexte.
        courbes = e.get("courbes", {})
        grid = donnees.get("grid")
        if courbes.get("psd_out") and grid:
            psd_mode = donnees.get("psd_mode", "freq")
            img = _figure_psd_png(grid, courbes["psd_out"], courbes.get("p80_out", 0),
                                  _rt("psd_sortie_titre", lang), lang, psd_mode)
            els.append(Image(img, width=13 * cm, height=6.9 * cm))
        if courbes.get("d50") is not None and grid:
            img = _figure_partage_png(grid, courbes["d50"], courbes.get("sharpness", 3.0), lang)
            els.append(Image(img, width=13 * cm, height=6.9 * cm))
        els.append(Spacer(1, 0.4 * cm))
    return els


def _section_performances(donnees, styles, lang):
    """Tableau de performances polymetallique : pour chaque etage, concentre ET rejet evalues sur
    son metal cible ; le dernier etage donne 'Produit final' (concentre) et 'Rejet final' (rejet).
    Puis le rejet final est evalue sur CHAQUE metal cible du circuit, car en polymetallique le
    rejet terminal contient les residus de tous les metaux : ainsi on voit ce qui a echappe de
    chacun. Un bilan global rigoureux (metal aux produits / metal a l'alimentation) viendra plus
    tard."""
    perf = donnees.get("perf_polymetal")
    if not perf or not perf.get("lignes"):
        return []
    lang_flux = _traduire_flux  # helper local (defini plus bas)
    els = [Paragraph(_rt("sec_performances", lang), styles["section"])]

    entete = [_rt("col_etage", lang), _rt("col_flux", lang), _rt("perf_metal", lang),
              _rt("perf_masse", lang), _rt("perf_recup_masse", lang),
              _rt("perf_teneur", lang), _rt("perf_recup_metal", lang)]
    lignes = [entete]
    for l in perf["lignes"]:
        flux_txt = lang_flux(l["flux"], lang)
        # Les flux "finaux" sont mis en gras pour ressortir.
        est_final = l["flux"] in ("Produit final", "Rejet final")
        nom_cell = (Paragraph(f"<b>{l['etage']}</b>", styles["corps"]) if est_final
                    else Paragraph(str(l["etage"]), styles["corps"]))
        flux_cell = (Paragraph(f"<b>{flux_txt}</b>", styles["corps"]) if est_final
                     else Paragraph(flux_txt, styles["corps"]))
        lignes.append([
            nom_cell, flux_cell, str(l.get("metal", "-")),
            str(l.get("masse", "-")),
            f"{l.get('recup_masse', '-')} %",
            f"{l.get('teneur', '-')} {l.get('unite', '')}",
            f"{l.get('recup_metal', '-')} %",
        ])
    t = Table(lignes, colWidths=[2.7 * cm, 2.3 * cm, 1.4 * cm, 2 * cm, 2.4 * cm,
                                 2.4 * cm, 2.3 * cm])
    t.setStyle(_table_style())
    els.append(t)

    # Tableau du rejet final evalue sur chaque metal cible.
    rfm = perf.get("rejet_final_multimetal", [])
    if rfm:
        els.append(Spacer(1, 0.3 * cm))
        els.append(Paragraph(_rt("sec_rejet_multimetal", lang), styles["section"]))
        entete2 = [_rt("perf_metal", lang), _rt("perf_masse", lang),
                   _rt("perf_teneur", lang), _rt("perf_recup_metal", lang)]
        lignes2 = [entete2]
        for r in rfm:
            lignes2.append([
                str(r.get("metal", "-")), str(r.get("masse", "-")),
                f"{r.get('teneur', '-')} {r.get('unite', '')}",
                f"{r.get('recup_metal', '-')} %",
            ])
        t2 = Table(lignes2, colWidths=[3 * cm, 3.5 * cm, 4 * cm, 4 * cm])
        t2.setStyle(_table_style())
        els.append(t2)

    # Performance globale par metal : recuperation rapportee a l'alimentation du circuit.
    pg = perf.get("perf_globale", [])
    if pg:
        els.append(Spacer(1, 0.3 * cm))
        els.append(Paragraph(_rt("sec_perf_globale", lang), styles["section"]))
        entete3 = [_rt("perf_metal", lang), _rt("perf_masse", lang),
                   _rt("perf_teneur", lang), _rt("perf_recup_metal_glob", lang)]
        lignes3 = [entete3]
        for g in pg:
            lignes3.append([
                str(g.get("metal", "-")), str(g.get("masse", "-")),
                f"{g.get('teneur', '-')} {g.get('unite', '')}",
                f"{g.get('recup_metal', '-')} %",
            ])
        t3 = Table(lignes3, colWidths=[3 * cm, 3.5 * cm, 4 * cm, 4 * cm])
        t3.setStyle(_table_style())
        els.append(t3)

    # Bilan matiere : verification du bouclage (concentres + rejet final = alimentation).
    bm = perf.get("bilan_matiere")
    if bm:
        els.append(Spacer(1, 0.3 * cm))
        els.append(Paragraph(_rt("sec_bilan_matiere", lang), styles["section"]))
        lignes4 = [
            [_rt("bm_alim", lang), f"{bm.get('alimentation', '-')} t/h"],
            [_rt("bm_conc", lang), f"{bm.get('somme_concentres', '-')} t/h"],
            [_rt("bm_rejet", lang), f"{bm.get('rejet_final', '-')} t/h"],
            [_rt("bm_total", lang), f"{bm.get('total_sortie', '-')} t/h"],
            [_rt("bm_ecart", lang), f"{bm.get('ecart_pct', '-')} %"],
        ]
        t4 = Table(lignes4, colWidths=[9 * cm, 6 * cm])
        t4.setStyle(_table_style())
        els.append(t4)

    # Bilan metal complet : matrice croisee metaux x flux de sortie, avec colonne Total (~100%).
    bc = perf.get("bilan_croise")
    if bc and bc.get("lignes"):
        els.append(Spacer(1, 0.3 * cm))
        els.append(Paragraph(_rt("sec_bilan_croise", lang), styles["section"]))
        els.append(Paragraph(_rt("bilan_croise_note", lang),
                             ParagraphStyle("n", parent=styles["corps"], fontSize=8,
                                            textColor=COULEUR_GRIS)))
        labels = bc.get("flux_labels", [])
        entete = [_rt("perf_metal", lang)]
        for lab in labels:
            entete.append(_rt("bc_rejet_final", lang) if lab == "__rejet_final__" else lab)
        entete.append(_rt("bc_total", lang))
        lignes_bc = [entete]
        for lg in bc["lignes"]:
            row = [str(lg.get("metal", "-"))]
            for v in lg.get("valeurs", []):
                row.append(f"{v} %")
            row.append(f"{lg.get('total', '-')} %")
            lignes_bc.append(row)
        n_flux = len(labels)
        larg_flux = max(1.6, (15.0 - 2.0 - 2.2) / max(1, n_flux))
        col_widths = [2.0 * cm] + [larg_flux * cm] * n_flux + [2.2 * cm]
        t5 = Table(lignes_bc, colWidths=col_widths)
        t5.setStyle(_table_style())
        els.append(t5)
    return els

def _traduire_flux(flux, lang):
    """Traduit les etiquettes de flux (Concentre, Rejet, Produit final, Rejet final), car elles
    sont stockees en francais dans les donnees : ainsi le rapport anglais les affiche traduites."""
    table = {
        "Concentre": {"fr": "Concentré", "en": "Concentrate"},
        "Rejet": {"fr": "Rejet", "en": "Tailings"},
        "Produit final": {"fr": "Produit final", "en": "Final product"},
        "Rejet final": {"fr": "Rejet final", "en": "Final tailings"},
    }
    return table.get(flux, {}).get(lang, flux)

def _figure_psd_png(grid, psd, p80, titre, lang, psd_mode="freq"):
    """Genere une figure de PSD en PNG (BytesIO) selon le mode choisi, car l'utilisateur veut
    pouvoir lire la granulometrie en histogramme frequentiel OU en passant cumule : ainsi le
    rapport s'adapte a sa preference. Fonction autonome (sans Streamlit), reproduisant les deux
    vues de l'app. psd_mode : 'freq' (histogramme) ou 'cum' (cumulatif log)."""
    from size_classes import class_labels
    fig, ax = plt.subplots(figsize=(6, 3.2))

    if psd_mode == "cum":
        # Passant cumule vs taille (axe log), avec P80 marque : reproduit la vue cumulative de
        # l'app. passing[i] = fraction PLUS FINE que la borne haute de la classe i.
        sizes = list(grid)
        passing = [sum(psd[i + 1:]) * 100.0 for i in range(len(grid))]
        pairs = sorted(zip(sizes, passing))
        xs = [p[0] for p in pairs]
        ys = [p[1] for p in pairs]
        ax.plot(xs, ys, "o-", color="#c0392b", linewidth=2, markersize=3)
        ax.axhline(80, color="gray", linestyle="--", linewidth=1)
        ax.axvline(p80, color="gray", linestyle="--", linewidth=1)
        ax.set_xscale("log")
        # Recadrage de l'axe X sur les classes peuplees (comme l'app), pour eviter les plateaux.
        seuil = 0.001
        tailles_utiles = [grid[k] for k in range(len(grid))
                          if seuil < sum(psd[k + 1:]) < 1.0 - seuil]
        if tailles_utiles:
            ax.set_xlim(min(tailles_utiles) / 1.5, max(tailles_utiles) * 1.5)
        ax.set_xlabel("Taille (µm)" if lang == "fr" else "Size (µm)", fontsize=8)
        ax.set_ylabel("Passant cumulé (%)" if lang == "fr" else "Cumulative passing (%)",
                      fontsize=8)
    else:
        # Histogramme frequentiel (% de masse par classe), recadre sur les classes peuplees.
        labels = class_labels(grid)
        seuil = 0.001
        peuplees = [k for k in range(len(psd)) if psd[k] > seuil]
        if peuplees:
            i_min = max(0, peuplees[0] - 1)
            i_max = min(len(psd) - 1, peuplees[-1] + 1)
        else:
            i_min, i_max = 0, len(psd) - 1
        pct = [x * 100.0 for x in psd[i_min:i_max + 1]]
        sub_labels = labels[i_min:i_max + 1]
        ax.bar(range(len(sub_labels)), pct, color="#1492db84")
        ax.set_xticks(range(len(sub_labels)))
        ax.set_xticklabels(sub_labels, rotation=45, ha="right", fontsize=7)
        ax.set_ylabel("% masse" if lang == "fr" else "mass %", fontsize=8)

    ax.set_title(f"{titre} (P80 = {round(p80, 1)} µm)", fontsize=9)
    ax.grid(True, alpha=0.3)
    fig.tight_layout()

    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=130)
    plt.close(fig)
    buf.seek(0)
    return buf

def _figure_partage_png(grid, d50, sharpness, lang):
    """Genere la courbe de partage (Tromp) d'un hydrocyclone en PNG, car c'est la signature du
    cyclone : ainsi le rapport montre, pour chaque taille, la probabilite d'aller a la sousverse,
    avec le d50 marque. Reproduit fidelement plot_partition_curve de l'app (meme fonction de
    partage cyclone_partition), en version autonome pour le PDF."""
    from size_classes import class_representative_sizes
    from classification import cyclone_partition
    sizes = class_representative_sizes(grid)
    xs = np.logspace(np.log10(min(sizes) * 0.5), np.log10(max(sizes) * 1.5), 100)
    ys = [cyclone_partition(x, d50, sharpness) * 100.0 for x in xs]

    fig, ax = plt.subplots(figsize=(6, 3.2))
    ax.plot(xs, ys, "-", color="#1a8ada", linewidth=2)
    ax.axhline(50, color="gray", linestyle="--", linewidth=1)
    ax.axvline(d50, color="gray", linestyle="--", linewidth=1)
    ax.annotate(f"d50 = {d50:.0f} µm", (d50, 50), fontsize=8,
                textcoords="offset points", xytext=(6, 6))
    ax.set_xscale("log")
    ax.set_xlabel("Taille (µm)" if lang == "fr" else "Size (µm)", fontsize=8)
    ax.set_ylabel("Passage souverse (%)" if lang == "fr" else "To underflow (%)", fontsize=8)
    ax.set_title("Courbe de partage" if lang == "fr" else "Partition curve", fontsize=9)
    ax.grid(True, alpha=0.3)
    fig.tight_layout()

    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=130)
    plt.close(fig)
    buf.seek(0)
    return buf

def _section_psd_entree(donnees, styles, lang):
    """Ajoute la PSD d'entree au rapport si elle est fournie, car la granulometrie
    d'alimentation conditionne tout le circuit : ainsi le lecteur voit le point de depart."""
    psd_in = donnees.get("psd_entree")
    grid = donnees.get("grid")
    if not psd_in or not grid:
        return []
    els = [Paragraph(_rt("sec_psd_entree", lang), styles["section"])]
    p80 = donnees.get("f80_um", 0)
    psd_mode = donnees.get("psd_mode", "freq")
    img_buf = _figure_psd_png(grid, psd_in, p80, _rt("psd_entree_titre", lang), lang, psd_mode)
    els.append(Image(img_buf, width=14 * cm, height=7.5 * cm))
    return els

def _fmt(v, nd=1):
    """Nombre formate (ou '-' si absent), car une grandeur manquante ne doit pas casser le PDF."""
    if v is None:
        return "-"
    try:
        return f"{float(v):.{nd}f}"
    except (TypeError, ValueError):
        return str(v)


def _carac_equipement(node, lang):
    """Texte des grandeurs cles d'un appareil pour le tableau des equipements (selon son type),
    car on note sur un flowsheet ce qui dimensionne chaque appareil : puissance et energie du
    broyeur, coupure et partage du cyclone, rendement des separateurs."""
    m = node.get("metrics", {})
    typ = node["type"]
    r = lambda k: _rt(k, lang)
    debit = f"{r('eq_debit')} : {_fmt(m.get('feed_tph'))} t/h"
    if typ == "ball_mill":
        return "<br/>".join([
            f"{r('eq_puissance')} : <b>{_fmt(m.get('power_kw'), 0)} kW</b> ; "
            f"{r('eq_energie')} : {_fmt(m.get('energy_kwht'), 2)} kWh/t",
            f"{debit} ({r('eq_dont_recirc')}) ; {r('eq_wi')} : {_fmt(m.get('work_index'))} kWh/t",
            f"P80 : {_fmt(m.get('p80_in'))} → {_fmt(m.get('p80_out'))} µm "
            f"({r('eq_rr')} {_fmt(m.get('reduction_ratio'))}) ; "
            f"{r('eq_pct_sol')} : {_fmt(m.get('pct_solids'), 0)} % ; "
            f"{r('eq_remplissage')} : {_fmt(m.get('filling_pct'), 0)} %",
        ])
    if typ == "hydrocyclone":
        return "<br/>".join([
            f"d50c : <b>{_fmt(m.get('d50'))} µm</b> ; {r('eq_diam')} : "
            f"{_fmt(m.get('diameter_cm'), 0)} cm ; {r('eq_pression')} : "
            f"{_fmt(m.get('pressure_kpa'), 0)} kPa",
            f"{debit} ; {r('eq_split')} : {_fmt(m.get('split_under_pct'))} % ; "
            f"{r('eq_split_eau')} : {_fmt(m.get('water_to_under_pct'))} %",
            f"P80 {r('eq_surverse')} {_fmt(m.get('p80_over'))} µm / {r('eq_souverse')} "
            f"{_fmt(m.get('p80_under'))} µm",
        ])
    lignes = [f"{debit} ; {r('eq_pull')} : {_fmt(m.get('mass_pull_pct'), 2)} %"]
    if m.get("metal"):
        metal = m["metal"]
        lignes.append(
            f"{r('eq_recup')} {metal} : <b>{_fmt(m.get('recovery_pct'))} %</b> "
            f"({r('eq_vs_etage')}) ; {_fmt(m.get('recovery_global_pct'))} % "
            f"({r('eq_vs_circuit')}) ; {r('eq_teneur_conc')} : "
            f"{_fmt(m.get('grade'), 3)} {m.get('unit', '%')}")
    return "<br/>".join(lignes)


def _section_flowsheet(donnees, styles, lang):
    """Flowsheet du circuit simule : schema (symboles, flux numerotes, recirculations), tableau
    des flux et grandeurs cles des equipements, car un rapport de traitement des minerais se lit
    a partir du schema : ainsi le lecteur suit le chemin de la matiere avant les performances."""
    fs = donnees.get("flowsheet")
    if not fs or not fs.get("nodes"):
        return []
    from flowsheet_diagram import (draw_flowsheet_png, endpoint_label, FINAL_SINK,
                                   product_label, final_tail_stream, output_label, node_label)
    by_id = {n["id"]: n for n in fs["nodes"]}
    note = ParagraphStyle("note_fs", parent=styles["corps"], fontSize=8, textColor=COULEUR_GRIS,
                          leading=10)
    els = [Paragraph(_rt("sec_flowsheet", lang), styles["section"])]
    buf, ratio = draw_flowsheet_png(fs, lang)
    larg = 17 * cm
    haut = larg * ratio
    if haut > 12 * cm:   # circuit tres haut : on borne la hauteur en gardant les proportions
        haut = 12 * cm
        larg = haut / ratio
    els.append(Image(buf, width=larg, height=haut))
    els.append(Paragraph(_rt("fs_legende", lang), note))

    # Charge circulante et statut de convergence.
    for s in fs["streams"]:
        if s.get("recycle"):
            els.append(Paragraph(_rt("cc_ligne", lang).format(
                n=s["num"], de=endpoint_label(s["src"], by_id, lang),
                vers=endpoint_label(s["dst"], by_id, lang), tph=_fmt(s["tph"]),
                pct=_fmt(s.get("cl_pct"), 0)), styles["corps"]))
    circ = fs.get("circulating")
    if circ:
        statut = _rt({"converged": "cc_converged", "diverged": "cc_diverged",
                      "circulating_load_too_high": "cc_too_high"}.get(circ.get("status"),
                                                                       "cc_max_iter"), lang)
        els.append(Paragraph(_rt("cc_statut", lang).format(statut=statut, n=circ.get("n_iter", "-")),
                             styles["corps"]))
    mills = [n for n in fs["nodes"] if n["type"] == "ball_mill"]
    if len(mills) > 1:
        tot = sum(n["metrics"].get("power_kw") or 0 for n in mills)
        els.append(Paragraph(f"{_rt('eq_puissance_tot', lang)} : <b>{tot:.0f} kW</b>",
                             styles["corps"]))

    # Tableau des flux.
    titre_fx = Paragraph(_rt("sec_flux", lang), styles["section"])
    tail_num = final_tail_stream(fs)
    entete = [_rt(k, lang) for k in ("fx_no", "fx_de_vers", "fx_solides", "fx_eau", "fx_pct",
                                       "fx_p80")]
    lignes = [entete]
    petit = ParagraphStyle("fx", parent=styles["corps"], fontSize=8, leading=10, spaceAfter=0)
    for s in fs["streams"]:
        de = endpoint_label(s["src"], by_id, lang)
        sortie = output_label(s["src_out"], lang) if s["src"] != "FEED" else ""
        if sortie:
            de = f"{de} ({sortie})"
        if s["dst"] == FINAL_SINK:
            vers = (product_label(s, by_id, lang, is_final_tail=(s["num"] == tail_num))
                    .replace("\n", " "))
        else:
            vers = endpoint_label(s["dst"], by_id, lang)
        lignes.append([str(s["num"]), Paragraph(f"{de} → {vers}", petit), _fmt(s["tph"]),
                       _fmt(s.get("water")), _fmt(s.get("pct_solids")), _fmt(s.get("p80"))])
    t = Table(lignes, colWidths=[1 * cm, 6.4 * cm, 2.3 * cm, 2.4 * cm, 2 * cm, 1.9 * cm],
              repeatRows=1)
    t.setStyle(_table_style())
    els.append(KeepTogether([titre_fx, t]))

    # Grandeurs cles des equipements.
    titre_eq = Paragraph(_rt("sec_equip", lang), styles["section"])
    lignes_eq = [[_rt("eq_col_equip", lang), _rt("eq_col_carac", lang)]]
    for n in fs["nodes"]:
        lignes_eq.append([Paragraph(f"<b>{node_label(n, lang)}</b>", petit),
                          Paragraph(_carac_equipement(n, lang), petit)])
    t2 = Table(lignes_eq, colWidths=[3.6 * cm, 12.4 * cm], repeatRows=1)
    t2.setStyle(_table_style())
    # Titre et tableau ensemble, car un titre seul en bas de page se lit mal.
    els.append(KeepTogether([titre_eq, t2]))
    return els


def _section_hypotheses(donnees, styles, lang):
    """Note d'hypotheses et limites, car un rapport honnete doit rappeler que le modele est
    phenomenologique (tendances et ordres de grandeur, non predictions certifiees) et que les
    constantes sont partiellement calibrees sur la litterature : ainsi le lecteur ne surinterprete
    pas les chiffres. Encadree en gris pour se distinguer des resultats."""
    els = [Paragraph(_rt("sec_hypotheses", lang), styles["section"])]
    # Style de note : italique, gris, dans un cadre leger.
    style_note = ParagraphStyle("note", parent=styles["corps"], fontSize=8.5,
                                textColor=COULEUR_GRIS, leading=12)
    note = Paragraph(_rt("hyp_texte", lang), style_note)
    t = Table([[note]], colWidths=[15 * cm])
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, -1), colors.HexColor("#f5f5f5")),
        ("BOX", (0, 0), (-1, -1), 0.5, colors.HexColor("#cccccc")),
        ("TOPPADDING", (0, 0), (-1, -1), 8),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 8),
        ("LEFTPADDING", (0, 0), (-1, -1), 10),
        ("RIGHTPADDING", (0, 0), (-1, -1), 10),
    ]))
    els.append(t)
    return els

def generer_rapport(donnees=None, lang=None):
    """Genere le rapport PDF a partir du dictionnaire de donnees de simulation, bilingue, en
    memoire (bytes). Si donnees est None, produit un rapport de demonstration (donnees factices)
    pour tester la mise en page sans lancer l'app."""
    if donnees is None:
        donnees = _donnees_demo()
    if lang is None:
        lang = donnees.get("lang", "fr")

    tampon = io.BytesIO()
    titre = _rt("titre", lang)
    doc = SimpleDocTemplate(tampon, pagesize=A4, topMargin=2 * cm, bottomMargin=2 * cm,
                            leftMargin=2 * cm, rightMargin=2 * cm, title=titre)
    styles = _styles()
    elements = []

    elements.append(Paragraph(titre, styles["titre"]))
    date_str = datetime.now().strftime("%d/%m/%Y %H:%M")
    elements.append(Paragraph(f"{_rt('sous_titre', lang)} - {_rt('genere_le', lang)} {date_str}",
                              styles["soustitre"]))
    elements.append(Spacer(1, 0.4 * cm))

    elements += _section_entrees(donnees, styles, lang)
    elements.append(Spacer(1, 0.3 * cm))
    elements += _section_flowsheet(donnees, styles, lang)
    elements.append(Spacer(1, 0.3 * cm))
    elements += _section_psd_entree(donnees, styles, lang)
    elements.append(Spacer(1, 0.3 * cm))
    elements += _section_etages(donnees, styles, lang)
    elements.append(Spacer(1, 0.3 * cm))
    elements += _section_performances(donnees, styles, lang)
    elements.append(Spacer(1, 0.4 * cm))
    elements += _section_hypotheses(donnees, styles, lang)

    doc.build(elements)
    tampon.seek(0)
    return tampon.getvalue()


def _donnees_demo():
    """Jeu de donnees factices pour tester la mise en page du rapport sans l'app."""
    from size_classes import DEFAULT_GRID_UM, make_psd_rosin_rammler
    grid = DEFAULT_GRID_UM
    psd_demo = make_psd_rosin_rammler(grid, 2000)
    return {
        "lang": "fr", "minerai": "polymetallic_au_cu_zn_pb", "metal_suivi": "Cu",
        "f80_um": 2000.0, "mode": "multi",
        "grid": list(grid), "psd_entree": list(psd_demo),
        "etages": [
            {"nom": "Etage 1", "voie": "ball_mill",
             "reglages": {"energy_kwht": 10, "work_index": 13, "materiau": "quartz"},
             "resultat": {"type": "broyage", "p80_in": 2000, "p80_out": 78},
             "courbes": {"psd_out": list(make_psd_rosin_rammler(grid, 78)), "p80_out": 78}},
            {"nom": "Etage 2", "voie": "flotation",
             "reglages": {"collector_gpt": 50, "pulp_ph": 10.5, "frother_gpt": 20},
             "resultat": {"type": "concentre", "metal": "Cu",
                          "recuperation": 0.85, "teneur": "24.5% Cu"}},
                        {"nom": "Etage 3", "voie": "hydrocyclone",
             "reglages": {"diameter_cm": 15, "pressure_kpa": 100, "pct_solids": 50},
             "resultat": {"type": "cyclone", "p80_over": 45, "p80_under": 180},
             "courbes": {"d50": 48.0, "sharpness": 3.0}},
        ],
        "bilan": {"metal": "Cu", "recuperation_totale": 0.82, "teneur_finale": "24.5% Cu"},
    }
   
if __name__ == "__main__":
    for lg in ("fr", "en"):
        for pmode in ("freq", "cum"):
            donnees = _donnees_demo()
            donnees["psd_mode"] = pmode
            pdf = generer_rapport(donnees=donnees, lang=lg)
            with open(f"test_rapport_{lg}_{pmode}.pdf", "wb") as f:
                f.write(pdf)
            print(f"PDF {lg}/{pmode} genere ({len(pdf)} octets)")