"""
Genere docs/inventaire_donnees_calibration.pdf : inventaire des donnees d'usine et d'essais
necessaires pour calibrer chaque unite du simulateur (constantes du code -> donnees -> essais).

Usage : python docs/generer_inventaire_calibration.py
Dependance : reportlab (deja dans requirements.txt). Police Arial si disponible (Windows),
sinon Helvetica (les lettres grecques sont alors ecrites en toutes lettres).
"""
import os
from datetime import date

from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import cm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (KeepTogether, ListFlowable, ListItem, Paragraph,
                                SimpleDocTemplate, Spacer, Table, TableStyle)

ICI = os.path.dirname(os.path.abspath(__file__))
SORTIE = os.path.join(ICI, "inventaire_donnees_calibration.pdf")

# ---------------------------------------------------------------- polices

_WIN = "C:/Windows/Fonts"
if os.path.exists(os.path.join(_WIN, "arial.ttf")):
    pdfmetrics.registerFont(TTFont("Corps", os.path.join(_WIN, "arial.ttf")))
    pdfmetrics.registerFont(TTFont("Corps-Gras", os.path.join(_WIN, "arialbd.ttf")))
    pdfmetrics.registerFont(TTFont("Corps-Italique", os.path.join(_WIN, "ariali.ttf")))
    F, FB, FI = "Corps", "Corps-Gras", "Corps-Italique"
    RHO, BETA, MU = "ρ", "β", "µ"
else:
    F, FB, FI = "Helvetica", "Helvetica-Bold", "Helvetica-Oblique"
    RHO, BETA, MU = "rho", "beta", "µ"

ENCRE = colors.HexColor("#1F2A36")
ACCENT = colors.HexColor("#2C5F7C")
FOND_TETE = colors.HexColor("#E6EEF3")
FOND_ALT = colors.HexColor("#F6F8FA")
TRAIT = colors.HexColor("#C9D3DB")
GRIS = colors.HexColor("#5B6770")

st_titre = ParagraphStyle("titre", fontName=FB, fontSize=19, leading=23, textColor=ENCRE,
                          spaceAfter=4)
st_sous = ParagraphStyle("sous", fontName=F, fontSize=10.5, leading=14, textColor=GRIS,
                         spaceAfter=14)
st_h1 = ParagraphStyle("h1", fontName=FB, fontSize=13, leading=16, textColor=ACCENT,
                       spaceBefore=14, spaceAfter=3)
st_fic = ParagraphStyle("fic", fontName=FI, fontSize=8.5, leading=11, textColor=GRIS,
                        spaceAfter=6)
st_corps = ParagraphStyle("corps", fontName=F, fontSize=9.5, leading=13, textColor=ENCRE,
                          spaceAfter=5, alignment=TA_LEFT)
st_note = ParagraphStyle("note", parent=st_corps, fontName=FI, textColor=GRIS, fontSize=9)
st_cell = ParagraphStyle("cell", fontName=F, fontSize=8.5, leading=11, textColor=ENCRE)
st_cell_code = ParagraphStyle("cellcode", parent=st_cell, fontName=F, textColor=ACCENT)
st_cell_tete = ParagraphStyle("celltete", parent=st_cell, fontName=FB)


def p(texte, style=st_corps):
    return Paragraph(texte, style)


def puces(items, style=st_corps):
    return ListFlowable([ListItem(p(i, style), leftIndent=12, value="•") for i in items],
                        bulletType="bullet", start="•", leftIndent=12, bulletFontName=F,
                        bulletFontSize=8, spaceAfter=4)


def tableau(entetes, lignes, largeurs):
    data = [[p(e, st_cell_tete) for e in entetes]]
    for ligne in lignes:
        data.append([p(ligne[0], st_cell_code)] + [p(c, st_cell) for c in ligne[1:]])
    t = Table(data, colWidths=largeurs, repeatRows=1, hAlign="LEFT")
    style = [
        ("BACKGROUND", (0, 0), (-1, 0), FOND_TETE),
        ("LINEBELOW", (0, 0), (-1, 0), 0.8, ACCENT),
        ("LINEBELOW", (0, 1), (-1, -1), 0.4, TRAIT),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("TOPPADDING", (0, 0), (-1, -1), 4),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
        ("LEFTPADDING", (0, 0), (-1, -1), 5),
        ("RIGHTPADDING", (0, 0), (-1, -1), 5),
    ]
    for i in range(2, len(data), 2):
        style.append(("BACKGROUND", (0, i), (-1, i), FOND_ALT))
    t.setStyle(TableStyle(style))
    return t


LARG = [5.0 * cm, 6.4 * cm, 5.6 * cm]
ENT = ["Paramètre du code", "Donnée nécessaire", "Essai / source"]


def section(titre, fichiers, lignes, apres=None, entetes=ENT, largeurs=LARG):
    blocs = [p(titre, st_h1)]
    if fichiers:
        blocs.append(p(fichiers, st_fic))
    blocs.append(tableau(entetes, lignes, largeurs))
    out = [KeepTogether(blocs[:3])] + blocs[3:]
    if apres:
        out.append(Spacer(1, 4))
        out.append(p(apres, st_note))
    return out


# ---------------------------------------------------------------- contenu

def contenu():
    s = []
    s.append(p("Inventaire des données d'usine pour la calibration du simulateur", st_titre))
    s.append(p(f"Simulateur géométallurgique de récupération · état du code au "
               f"{date.today().strftime('%d/%m/%Y')} · constantes du code, données et essais "
               f"nécessaires à leur calage", st_sous))

    s.append(p("Objet", st_h1))
    s.append(p("Les lois de réponse du simulateur sont aujourd'hui phénoménologiques : elles "
               "respectent les bons sens de variation et des ordres de grandeur publiés, mais "
               "leurs constantes sont des <b>valeurs types</b>. Ce document liste, unité par "
               "unité, les constantes concernées, la donnée qui permettrait de les caler et "
               "l'essai ou la source qui la fournit. Il sert de cahier des charges pour une "
               "campagne d'échantillonnage en usine et un programme d'essais de laboratoire."))

    s.append(p("0. Socle commun : campagne d'échantillonnage en régime permanent", st_h1))
    s.append(p("Presque toutes les calibrations reposent sur une même campagne :"))
    s.append(puces([
        "<b>Prélèvements</b> : 3 à 4 tournées d'environ 1 h en régime stable, sur "
        "l'alimentation, le concentré et le rejet de chaque unité (surverse et sousverse pour "
        "le cyclone).",
        "<b>Par flux</b> : débit de solides (t/h) et % solides ; granulométrie complète "
        f"(tamisage jusqu'à 38 {MU}m, puis cyclosizer ou laser pour les fines) ; "
        "<b>analyses chimiques par tranche granulométrique</b> (Cu, Zn, Pb, Fe, S, SiO<sub>2</sub>, "
        "As, et Au par pyroanalyse).",
        "<b>Données du contrôle-commande</b> pendant la campagne : débit d'alimentation, "
        "puissance du broyeur, pression et nombre de cyclones en service, débits d'eau, doses "
        "de réactifs, pH, niveaux et aération des cellules.",
        "<b>Réconciliation du bilan matière</b> par moindres carrés (par exemple JKSimMet ou "
        "Bilmat), indispensable avant tout calage.",
    ]))

    s += section("1. Minerai et texture",
                 "mineral_properties.py · texture.py · mineralogy.py", [
        ["grain_um par minéral ; BETA (1,5) ; ABUNDANCE_COEF (4)",
         "Libération <b>par tranche granulométrique</b> (4 à 6 tranches) de chaque minéral utile",
         "MLA ou QEMSCAN sur l'alimentation, idéalement à 2 ou 3 P80"],
        ["Associations (particules mixtes)",
         "Matrice des associations de la part non libérée",
         "Même analyse MLA / QEMSCAN"],
        ["density",
         "Densité de chaque phase",
         "Pycnométrie, ou valeurs minéralogiques"],
        ["Profils de minerai (modal_alpha)",
         "Variabilité de la minéralogie et des teneurs",
         "Base de données des sondages (teneurs + DRX quantitative)"],
    ], apres="C'est le plus gros levier : la sensibilité des récupérations au P80 dépend "
             "entièrement de la libération par classe.")

    s += section("2. Or", "gold.py · feed_generator.py", [
        ["Part réfractaire (0,25 + 0,5·hôtes + 0,2·(1 − finesse)) ; au_native_frac ; "
         "au_gangue_frac",
         "Répartition de l'or : libre, inclus dans les sulfures, en solution solide, dans la gangue",
         "Étude de déportement : lixiviation diagnostique + recherche d'or au MEB automatisé"],
        [f"AU_FREE_GRAIN_UM (40 {MU}m) ; classes de libération de l'or natif",
         "Taille et quantité de l'or récupérable par gravité",
         "Essai GRG / E-GRG (Laplante)"],
        ["Or par tranche",
         "Teneur en or par tranche granulométrique de chaque flux",
         "Pyroanalyse par tranche (campagne §0)"],
    ])

    s += section("3. Broyeur à boulets", "comminution.py · population_grinding.py", [
        ["work_index",
         "Indice de Bond (Wi) du minerai",
         "Essai Bond en broyeur à boulets, maille de contrôle proche du P80 visé"],
        ["power_kw ; energy_kwht",
         "Puissance réelle et débit réel du broyeur",
         "Contrôle-commande, charge circulante issue du bilan réconcilié"],
        ["Efficacités (% solides, remplissage Jb, comblement U)",
         "P80 obtenu à plusieurs points de fonctionnement",
         "2 ou 3 campagnes à réglages différents + mesure du remplissage (broyeur arrêté)"],
        ["SEL_ALPHA, SEL_LAMBDA, SEL_K_MU, vitesse_rel (sélection)",
         "Vitesses de rupture par taille",
         "Broyage batch au laboratoire sur une seule tranche, à plusieurs durées"],
        ["BRK_PHI, BRK_GAMMA, BRK_BETA (fragmentation)",
         "Distribution des fragments",
         "Essais batch de courte durée"],
        ["Distribution des boulets",
         "Charge réelle",
         "Relevé de la charge et des appoints de boulets"],
        ["DRY_GRINDING_FACTOR (1,3)",
         "—",
         "Seulement si un broyage à sec existe"],
    ])

    s += section("4. Hydrocyclone", "classification.py", [
        ["CYCLONE_K, CYCLONE_EXP_D, CYCLONE_EXP_P",
         "<b>Courbe de partage par taille</b> : granulométrie de l'alimentation, de la "
         "surverse et de la sousverse",
         "Campagne §0, avec diamètre, pression et nombre de cyclones en service"],
        ["Netteté (sharpness = 3) ; court-circuit Rf",
         "Même courbe de partage, avec le % solides de la surverse et de la sousverse",
         "Ajustement de la courbe corrigée"],
        [f"Effet de densité (d50 ~ ({RHO} − 1)<super>−0,5</super>)",
         "<b>Analyses par tranche</b> de la surverse et de la sousverse (Pb, Fe, Au…)",
         "Campagne §0"],
        ["underflow_pct_solids",
         "% solides réel de la sousverse",
         "Campagne §0"],
        ["Géométrie (non modélisée aujourd'hui)",
         "Diamètres d'entrée, de vortex finder et d'apex",
         "Fiche constructeur, pour passer à la forme complète de Plitt"],
    ], apres="Le d50 suit aujourd'hui la corrélation de Plitt complète (constante publiée "
             "11,93) ; sa précision typique est de ±20 à 30 % face aux mesures.")

    s += section("5. Flottation", "laws_flotation.py", [
        ["Loi (Rmax, k) en fonction de la flottabilité ; flottabilités par minéral",
         "<b>Cinétique par minéral et par tranche</b> : concentrés récoltés à 0,5, 1, 2, 4, 8 "
         "et 15 min, analysés par tranche",
         "Flottation batch au laboratoire"],
        ["Effets de la dose de collecteur (80 g/t), du moussant (25 g/t), du pH (pyrite), de la "
         "vitesse du rotor (optimum 1200 tr/min, largeur 350)",
         "Même cinétique pour une série de doses et de pH",
         "Plan d'expériences au laboratoire"],
        ["SIBX ou PAX ; minéraux déprimés ou activés ; flottation inverse amine / amidon",
         "Cinétiques avec chaque schéma de réactifs",
         "Laboratoire, en reprenant les schémas de l'usine"],
        [f"Effet de taille (FLOT_FINE_UM = 8 ; FLOT_COARSE_REF_UM = 150)",
         "Récupération par tranche",
         "Analyses par tranche des essais batch et de la campagne"],
        ["Entraînement (% solides ; ENTRAINMENT_SIZE_UM = 40)",
         "Récupération de la gangue en fonction de la <b>récupération d'eau</b>, par tranche",
         "Campagne §0, avec les débits d'eau des mousses"],
        ["cell_model ; n_cells",
         "Volume, nombre de cellules, aération, temps de séjour réel",
         "Données de l'usine, idéalement un traçage du temps de séjour"],
        ["Mélange de flottabilité (w_bias = 0,6)",
         "Récupération des particules mixtes",
         "MLA sur concentré et rejet"],
        ["Flottabilité de l'or libre (0,85)",
         "Récupération de l'or par mode",
         "Pyroanalyse par tranche + déportement (§2)"],
    ])

    s += section("6. Gravité : table, spirale, Falcon", "laws_gravity.py", [
        ["Plage de coupure en densité (_d50_range) ; netteté (_ep_base)",
         "<b>Courbe de partage selon la densité</b>, par tranche granulométrique",
         "Analyse en liqueurs denses du concentré et du rejet, par tranche"],
        ["Effets des réglages (pente, fréquence, eau de lavage, splitters, force G, eau de "
         "fluidisation)",
         "Coupure et netteté obtenues à plusieurs réglages",
         "Essais pilote ou en usine à réglages variés"],
        ["Efficacité selon la taille (GRAVITY_SIZE_RANGE)",
         "Récupération par tranche",
         "Campagne §0"],
        ["Capacité (non modélisée aujourd'hui)",
         "Débit traité par appareil et nombre d'appareils",
         "Données de l'usine"],
    ])

    s += section("7. Séparation magnétique", "laws_magnetic.py", [
        ["Susceptibilités (SUSCEPTIBILITY, échelle 0–1 par catégorie)",
         "Susceptibilité massique mesurée de chaque minéral",
         "Séparateur isodynamique Frantz, ou susceptibilimètre"],
        ["Seuil, raideur, effets du champ et de la vitesse du tambour",
         "Récupération selon le champ, par tranche",
         "Tube de Davis (basse intensité) et WHIMS de laboratoire à 3 ou 4 champs"],
        ["Pertes de fines (MAGNETIC_FINE_LIMIT_UM)",
         "Récupération par tranche",
         "Campagne §0"],
    ])

    s += section("8. Bilan eau", "water.py", [
        ["conc_pct_solids de chaque séparateur ; underflow_pct_solids",
         "% solides mesurés de chaque produit", "Campagne §0"],
        ["Ajouts d'eau",
         "Débits d'eau des puisards, du broyeur, des cellules et des eaux de lavage",
         "Débitmètres de l'usine"],
    ])

    s.append(p("Ordre de priorité recommandé", st_h1))
    prio = [
        ["1", "MLA / QEMSCAN par tranche sur l'alimentation (§1)",
         "Pilote toute la sensibilité au P80"],
        ["2", "Campagne complète du circuit de broyage, avec analyses par tranche (§0, §3, §4)",
         "Cale le cyclone, l'effet de densité et l'énergie du broyeur"],
        ["3", "Flottation batch cinétique par tranche (§5)",
         "Réglages d'usine, puis plan d'expériences"],
        ["4", "Indice de Bond, et essai GRG si le minerai est aurifère (§2, §3)",
         "Essais standards, peu coûteux"],
        ["5", "Liqueurs denses et tests magnétiques (§6, §7)",
         "Seulement si ces voies sont utilisées"],
    ]
    s.append(tableau(["#", "Donnée", "Pourquoi"], prio, [0.9 * cm, 9.6 * cm, 6.5 * cm]))
    s.append(Spacer(1, 8))
    s.append(p("Le dépôt contient déjà le jeu de données public de flottation Vale "
               "(data/MiningProcess_Flotation_Plant_Database.csv), sur lequel le profil fer "
               "type Vale est calé. Il ne contient pas d'analyses par tranche, donc il ne "
               "permet pas de caler les effets de taille.", st_note))
    return s


def pied(canvas, doc):
    canvas.saveState()
    canvas.setFont(F, 7.5)
    canvas.setFillColor(GRIS)
    canvas.drawString(2 * cm, 1.2 * cm, "Inventaire des données de calibration · "
                      "simulateur géométallurgique")
    canvas.drawRightString(A4[0] - 2 * cm, 1.2 * cm, f"page {doc.page}")
    canvas.setStrokeColor(TRAIT)
    canvas.setLineWidth(0.4)
    canvas.line(2 * cm, 1.5 * cm, A4[0] - 2 * cm, 1.5 * cm)
    canvas.restoreState()


def generer(chemin=SORTIE):
    doc = SimpleDocTemplate(chemin, pagesize=A4, leftMargin=2 * cm, rightMargin=2 * cm,
                            topMargin=1.8 * cm, bottomMargin=2 * cm,
                            title="Inventaire des données d'usine pour la calibration",
                            author="geomet-recovery-predictor",
                            subject="Données et essais nécessaires au calage du simulateur")
    doc.build(contenu(), onFirstPage=pied, onLaterPages=pied)
    return chemin


if __name__ == "__main__":
    print(generer())
