"""
Flowsheet du rapport PDF, car un lecteur de rapport de traitement des minerais veut VOIR le
circuit suivi par la matiere avant de lire les chiffres : ainsi on dessine les unites (symboles
par famille d'appareil), les flux numerotes, les boucles de charge circulante, et l'on attache
a chaque flux et a chaque appareil les grandeurs qu'on note d'habitude sur un flowsheet
(debit solide, eau, % solides, P80 ; puissance et energie des broyeurs ; d50 des cyclones ;
charge circulante).

Deux etapes, pour garder le PDF independant de la simulation :
- collect_flowsheet_data(...) lit les flux calcules (objets Stream) et produit un dictionnaire
  SERIALISABLE (nombres et chaines seulement), stocke avec les autres donnees du rapport ;
- draw_flowsheet_png(data, lang) dessine ce dictionnaire en PNG (matplotlib, sans Graphviz,
  car le binaire 'dot' n'est pas garanti sur la machine qui genere le rapport).
"""
import io

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle, Circle

FEED_NODE = "FEED"
FINAL_SINK = "FINAL"

SEPARATEURS = ("shaking_table", "spiral", "falcon", "magnetic", "flotation")




# ----------------------------------------------------------------------------- collecte

def _water(stream):
    from water import water_of
    return float(water_of(stream))


def _stream_fields(stream):
    """Grandeurs d'un flux pour le tableau des flux (arrondies, serialisables)."""
    if stream is None:
        return {"tph": 0.0, "water": 0.0, "pct_solids": None, "p80": None}
    tph = float(stream.solids_tph)
    water = _water(stream)
    pct = 100.0 * tph / (tph + water) if (tph + water) > 1e-9 else None
    p80 = float(stream.p80_um) if stream.p80_um else None
    return {"tph": round(tph, 2), "water": round(water, 2),
            "pct_solids": round(pct, 1) if pct is not None else None,
            "p80": round(p80, 1) if p80 is not None else None}


def _continue_out(stage):
    """Sortie qui continue en serie : rejet (separateurs), out (broyeur), choix (cyclone)."""
    typ = stage["unit_type"]
    if typ in SEPARATEURS:
        return "rejet"
    if typ == "hydrocyclone":
        return stage.get("settings", {}).get("continue_flux", "overflow")
    return "out"


def series_connections(stages):
    """Connexions d'un circuit en serie simple (sans boucle), au format du moteur graphe, car
    les modes 'separation simple' et 'flottation differentielle' n'ont pas de graphe : ainsi
    on reutilise le meme collecteur que pour le multi-voies."""
    from flowsheet import outputs_of
    conns = []
    names = [s["name"] for s in stages]
    if names:
        conns.append({"from": (FEED_NODE, "out"), "to": names[0]})
    for i, s in enumerate(stages):
        cont = _continue_out(s)
        for out in outputs_of(s["unit_type"]):
            if out == cont and i < len(stages) - 1:
                conns.append({"from": (s["name"], out), "to": names[i + 1]})
            else:
                conns.append({"from": (s["name"], out), "to": FINAL_SINK})
    return conns


def series_flowsheet_data(feed, stages, node_outputs, node_feeds):
    """Raccourci pour un circuit en serie sans boucle (separation simple, flottation
    differentielle) : connexions deduites de l'ordre des etages."""
    return collect_flowsheet_data(stages, series_connections(stages), node_outputs, node_feeds,
                                  feed)


def _node_metrics(stage, feed_in, outs, circuit_feed):
    """Grandeurs cles d'un appareil, selon son type, a partir de ses flux reels."""
    typ = stage["unit_type"]
    st_ = stage.get("settings", {}) or {}
    feed_tph = float(feed_in.solids_tph) if feed_in is not None else 0.0
    m = {"feed_tph": round(feed_tph, 2)}
    if typ == "ball_mill":
        ground = outs.get("out")
        e = getattr(ground, "specific_energy_kwht", None) if ground is not None else None
        if e is None:
            e = st_.get("energy_kwht", 10.0)
        # Puissance absorbee = energie specifique x debit REEL traverse (recirculation comprise),
        # car c'est ce debit que le broyeur broie effectivement.
        import population_grinding as pg
        wi = pg.material_work_index(st_.get("materiau", "personnalise"))
        if wi is None:
            wi = st_.get("work_index", 15.0)
        p_in = float(feed_in.p80_um) if feed_in is not None else None
        p_out = float(ground.p80_um) if ground is not None else None
        m.update({
            "energy_kwht": round(float(e), 2),
            "power_kw": round(float(e) * feed_tph, 0),
            "work_index": round(float(wi), 1),
            "p80_in": round(p_in, 1) if p_in else None,
            "p80_out": round(p_out, 1) if p_out else None,
            "reduction_ratio": round(p_in / p_out, 1) if p_in and p_out else None,
            "pct_solids": st_.get("pct_solids", 75.0),
            "filling_pct": st_.get("filling_pct", 37.0),
            "mode": st_.get("mode", "humide"),
            "energy_mode": st_.get("energy_mode", "energie_specifique"),
        })
    elif typ == "hydrocyclone":
        from classification import cyclone_cutpoint
        d50, sharp = cyclone_cutpoint(st_.get("diameter_cm", 15.0), st_.get("pressure_kpa", 100.0),
                                      pct_solids=st_.get("pct_solids", 50.0))
        over, under = outs.get("overflow"), outs.get("underflow")
        split = (100.0 * under.solids_tph / feed_tph) if (under is not None and feed_tph > 1e-9) else None
        w_feed = _water(feed_in) if feed_in is not None else 0.0
        w_split = (100.0 * _water(under) / w_feed) if (under is not None and w_feed > 1e-9) else None
        m.update({
            "d50": round(float(d50), 1), "sharpness": round(float(sharp), 2),
            "diameter_cm": st_.get("diameter_cm", 15.0),
            "pressure_kpa": st_.get("pressure_kpa", 100.0),
            "split_under_pct": round(split, 1) if split is not None else None,
            "water_to_under_pct": round(w_split, 1) if w_split is not None else None,
            "p80_over": round(float(over.p80_um), 1) if over is not None else None,
            "p80_under": round(float(under.p80_um), 1) if under is not None else None,
        })
    elif typ in SEPARATEURS:
        from geomet_curves import metal_recovery, _assay_value
        conc = outs.get("concentre")
        pull = (100.0 * conc.solids_tph / feed_tph) if (conc is not None and feed_tph > 1e-9) else None
        m["mass_pull_pct"] = round(pull, 2) if pull is not None else None
        metal = stage.get("metal")
        if metal and conc is not None and feed_in is not None:
            m["metal"] = metal
            m["unit"] = "g/t" if metal == "Au" else "%"
            m["recovery_pct"] = round(metal_recovery(feed_in, conc, metal), 1)
            m["grade"] = round(float(_assay_value(conc, metal)), 3)
            if circuit_feed is not None:
                m["recovery_global_pct"] = round(metal_recovery(circuit_feed, conc, metal), 1)
    return m


def collect_flowsheet_data(stages, connections, node_outputs, node_feeds, feed,
                           circulating=None):
    """
    Construit le dictionnaire serialisable du flowsheet.
    stages : liste ordonnee de dicts {name, unit_type, settings, metal?} (ordre = serie).
    connections : connexions du graphe {"from": (noeud, sortie), "to": noeud | FINAL}.
    node_outputs : {noeud: {sortie: Stream}} ; node_feeds : {noeud: Stream} (entree reelle).
    feed : alimentation fraiche ; circulating : dict du solveur iteratif (ou None).
    """
    order = {s["name"]: i for i, s in enumerate(stages)}
    from collections import Counter
    cnt = Counter(s["unit_type"] for s in stages)
    rangs = {}
    nodes = []
    for s in stages:
        typ = s["unit_type"]
        rank = None
        if cnt[typ] > 1:
            rangs[typ] = rangs.get(typ, 0) + 1
            rank = rangs[typ]
        outs = node_outputs.get(s["name"], {}) or {}
        nodes.append({"id": s["name"], "type": typ, "rank": rank,
                      "continue_out": _continue_out(s),
                      "metrics": _node_metrics(s, node_feeds.get(s["name"]), outs, feed)})

    fresh = float(feed.solids_tph) if feed is not None else 0.0
    streams = []
    num = 0
    # Le flux d'alimentation d'abord, puis les sorties de chaque noeud dans l'ordre du circuit,
    # car c'est l'ordre de lecture naturel d'un flowsheet (de gauche a droite).
    conns_sorted = sorted(
        connections,
        key=lambda c: (-1 if c["from"][0] == FEED_NODE else order.get(c["from"][0], 99),
                       0 if c["to"] != FINAL_SINK else 1))
    for c in conns_sorted:
        src, out = c["from"]
        dst = c["to"]
        stream = feed if src == FEED_NODE else (node_outputs.get(src, {}) or {}).get(out)
        num += 1
        recycle = (src != FEED_NODE and dst != FINAL_SINK and order.get(dst, 0) <= order.get(src, 0))
        e = {"num": num, "src": src, "src_out": out, "dst": dst, "recycle": recycle}
        e.update(_stream_fields(stream))
        if recycle and fresh > 1e-9:
            e["cl_pct"] = round(100.0 * e["tph"] / fresh, 1)
        streams.append(e)

    circ = None
    if circulating and circulating.get("n_tears", 0) > 0:
        circ = {"status": circulating.get("status"), "n_iter": circulating.get("n_iter")}
    feed_f = _stream_fields(feed)
    return {"feed": feed_f, "nodes": nodes, "streams": streams, "circulating": circ}


# ----------------------------------------------------------------------------- libelles

_TXT = {
    "feed": {"fr": "Alimentation", "en": "Feed"},
    "final_tail": {"fr": "Rejet final", "en": "Final tailings"},
    "concentre": {"fr": "Conc.", "en": "Conc."},
    "rejet": {"fr": "Rejet", "en": "Tails"},
    "overflow": {"fr": "Surverse", "en": "Overflow"},
    "underflow": {"fr": "Souverse", "en": "Underflow"},
    "out": {"fr": "Produit broyé", "en": "Ground product"},
    "cc": {"fr": "CC", "en": "CL"},
    "pull": {"fr": "Réc. mass.", "en": "Mass pull"},
    "rec": {"fr": "Réc.", "en": "Rec."},
}


def _tx(key, lang):
    return _TXT.get(key, {}).get(lang, _TXT.get(key, {}).get("fr", key))


def node_label(node, lang):
    """Nom affiche d'un appareil : voie traduite + numero si la voie se repete."""
    from i18n import route_label
    lbl = route_label(node["type"], lang)
    return f"{lbl} {node['rank']}" if node.get("rank") else lbl


_SORTIES = {
    "concentre": {"fr": "concentré", "en": "concentrate"},
    "rejet": {"fr": "rejet", "en": "tailings"},
    "overflow": {"fr": "surverse", "en": "overflow"},
    "underflow": {"fr": "souverse", "en": "underflow"},
}


def output_label(out, lang):
    """Nom court d'une sortie d'appareil (vide pour la sortie unique d'un broyeur)."""
    e = _SORTIES.get(out)
    return e.get(lang, e["fr"]) if e else ""


def endpoint_label(name, nodes_by_id, lang):
    """Libelle d'une extremite de flux (alimentation, appareil, ou sortie du circuit)."""
    if name == FEED_NODE:
        return _tx("feed", lang)
    if name in nodes_by_id:
        return node_label(nodes_by_id[name], lang)
    return name


def product_label(stream, nodes_by_id, lang, is_final_tail=False):
    """Libelle du produit d'une sortie finale (concentre de X, surverse, rejet final...)."""
    if is_final_tail:
        return _tx("final_tail", lang)
    node = nodes_by_id.get(stream["src"])
    out = stream["src_out"]
    nom = node_label(node, lang) if node else stream["src"]
    if out == "concentre":
        return f"{_tx('concentre', lang)} {nom}"
    return f"{_tx(out, lang)}\n{nom}" if out in ("overflow", "underflow", "rejet") else _tx(out, lang)


def _metric_line(node, lang):
    """Une ligne de chiffres cles sous le nom de l'appareil, sur le schema."""
    m = node.get("metrics", {})
    typ = node["type"]
    if typ == "ball_mill":
        return f"{m.get('power_kw', 0):.0f} kW · {m.get('energy_kwht', 0):.1f} kWh/t"
    if typ == "hydrocyclone":
        return f"d50c = {m.get('d50', 0):.0f} µm"
    if typ in SEPARATEURS:
        if m.get("metal") and m.get("recovery_pct") is not None:
            return f"{_tx('rec', lang)} {m['metal']} {m['recovery_pct']:.1f} %"
        if m.get("mass_pull_pct") is not None:
            return f"{_tx('pull', lang)} {m['mass_pull_pct']:.1f} %"
    return ""


def final_tail_stream(data):
    """Numero du flux 'rejet final' : la sortie finale qui continue la ligne principale du
    DERNIER appareil (ou, a defaut, la sortie finale la plus lourde)."""
    nodes = data.get("nodes", [])
    if not nodes:
        return None
    last = nodes[-1]
    finals = [s for s in data["streams"] if s["dst"] == FINAL_SINK]
    for s in finals:
        if s["src"] == last["id"] and s["src_out"] == last["continue_out"]:
            return s["num"]
    return None


# ----------------------------------------------------------------------------- dessin

_COULEURS = {
    "ball_mill": ("#dfe6ee", "#4a5d73"),
    "hydrocyclone": ("#d8eeee", "#2b7a78"),
    "shaking_table": ("#f6ead2", "#9a6b16"),
    "spiral": ("#f6ead2", "#9a6b16"),
    "falcon": ("#f6ead2", "#9a6b16"),
    "magnetic": ("#e7e0f2", "#5b4a8a"),
    "flotation": ("#dcefdc", "#3b7d3b"),
}
_W, _H = 1.0, 0.72          # boite englobante d'un symbole (unites du schema)
_DX = 2.6                   # pas horizontal entre appareils
_Y_PROD = -2.25             # niveau des produits sortant vers le bas


# Demi-largeur reelle du symbole (accroche des fleches horizontales), car cyclone et spirale
# sont plus etroits que la boite englobante.
_DEMI_LARGEUR = {"hydrocyclone": 0.27, "spiral": 0.38}


def _half(typ):
    return _DEMI_LARGEUR.get(typ, _W / 2)


def _wrap(label, maxc=13):
    """Coupe un nom long en deux lignes (a l'espace le plus proche du milieu), car deux noms
    longs voisins se chevaucheraient sous les symboles."""
    if len(label) <= maxc or " " not in label:
        return label
    mid = len(label) / 2
    cut = min((i for i, c in enumerate(label) if c == " "), key=lambda i: abs(i - mid))
    return label[:cut] + "\n" + label[cut + 1:]


def _draw_symbol(ax, typ, x, y):
    """Symbole simplifie de l'appareil, centre en (x, y), inscrit dans _W x _H."""
    fill, edge = _COULEURS.get(typ, ("#eeeeee", "#555555"))
    kw = dict(facecolor=fill, edgecolor=edge, linewidth=1.4, zorder=3)
    w, h = _W, _H
    if typ == "ball_mill":
        # Tambour couche avec tourillons.
        ax.add_patch(FancyBboxPatch((x - w / 2 + 0.08, y - h / 2 + 0.1), w - 0.16, h - 0.2,
                                    boxstyle="round,pad=0.02,rounding_size=0.22", **kw))
        for sx in (-1, 1):
            ax.add_patch(Rectangle((x + sx * (w / 2 - 0.04) - 0.06, y - 0.07), 0.12, 0.14,
                                   facecolor=edge, edgecolor=edge, zorder=3))
        for k in (-0.18, 0.0, 0.18):
            ax.plot([x + k, x + k], [y - h / 2 + 0.14, y + h / 2 - 0.14], color=edge,
                    linewidth=0.6, alpha=0.6, zorder=4)
    elif typ == "hydrocyclone":
        # Partie cylindrique + cone.
        cw, ch = 0.5, 0.2
        ax.add_patch(Rectangle((x - cw / 2, y + h / 2 - ch), cw, ch, **kw))
        ax.add_patch(Polygon([(x - cw / 2, y + h / 2 - ch), (x + cw / 2, y + h / 2 - ch),
                              (x + 0.05, y - h / 2), (x - 0.05, y - h / 2)], closed=True, **kw))
        ax.plot([x, x], [y + h / 2, y + h / 2 + 0.08], color=edge, linewidth=1.4, zorder=3)
    elif typ == "flotation":
        # Cellule : cuve, rotor, mousse.
        ax.add_patch(Rectangle((x - w / 2 + 0.05, y - h / 2), w - 0.1, h - 0.08, **kw))
        ax.plot([x, x], [y + h / 2 - 0.02, y - h / 2 + 0.16], color=edge, linewidth=1.2, zorder=4)
        ax.plot([x - 0.14, x + 0.14], [y - h / 2 + 0.16] * 2, color=edge, linewidth=2.2, zorder=4)
        import numpy as np
        xs = np.linspace(x - w / 2 + 0.05, x + w / 2 - 0.05, 40)
        ax.plot(xs, y + h / 2 - 0.16 + 0.03 * np.sin((xs - x) * 28), color=edge,
                linewidth=0.9, zorder=4)
    elif typ == "shaking_table":
        ax.add_patch(Polygon([(x - w / 2, y - h / 4), (x + w / 2 - 0.2, y - h / 4),
                              (x + w / 2, y + h / 4), (x - w / 2 + 0.2, y + h / 4)],
                             closed=True, **kw))
        for k in range(4):
            xx = x - w / 2 + 0.25 + k * 0.17
            ax.plot([xx, xx + 0.12], [y - h / 4 + 0.05, y + h / 4 - 0.05], color=edge,
                    linewidth=0.6, zorder=4)
    elif typ == "spiral":
        ax.add_patch(Rectangle((x - 0.04, y - h / 2), 0.08, h, facecolor=edge, edgecolor=edge,
                               zorder=3))
        for k in range(4):
            yy = y - h / 2 + 0.1 + k * 0.16
            ax.add_patch(Polygon([(x - 0.36, yy), (x + 0.36, yy + 0.08), (x + 0.36, yy + 0.13),
                                  (x - 0.36, yy + 0.05)], closed=True, **kw))
    elif typ == "falcon":
        ax.add_patch(Polygon([(x - w / 2 + 0.08, y + h / 2 - 0.05), (x + w / 2 - 0.08, y + h / 2 - 0.05),
                              (x + 0.16, y - h / 2), (x - 0.16, y - h / 2)], closed=True, **kw))
        for k in (0.12, 0.27):
            ax.plot([x - 0.36 + k, x + 0.36 - k], [y + h / 2 - 0.05 - k * 1.6] * 2, color=edge,
                    linewidth=0.6, zorder=4)
    elif typ == "magnetic":
        ax.add_patch(Rectangle((x - w / 2 + 0.05, y - h / 2), w - 0.1, h * 0.55, **kw))
        ax.add_patch(Circle((x, y + 0.05), 0.27, facecolor="white", edgecolor=edge,
                            linewidth=1.4, zorder=4))
        ax.add_patch(Polygon([(x, y + 0.05), (x - 0.2, y + 0.23), (x + 0.04, y + 0.32)],
                             closed=True, facecolor=edge, edgecolor=edge, alpha=0.5, zorder=4))
    else:
        ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h,
                                    boxstyle="round,pad=0.02", **kw))


def _tag(ax, x, y, num, text=None, color="#333333", side="right"):
    """Etiquette de flux : numero cercle (+ texte court a cote)."""
    ax.add_patch(Circle((x, y), 0.15, facecolor="white", edgecolor=color, linewidth=1.0, zorder=6))
    ax.text(x, y, str(num), ha="center", va="center", fontsize=7.5, color=color,
            fontweight="bold", zorder=7)
    if text:
        if side == "right":
            ax.text(x + 0.19, y, text, ha="left", va="center", fontsize=8, color=color, zorder=7)
        else:
            ax.text(x, y + 0.2, text, ha="center", va="bottom", fontsize=8, color=color, zorder=7)


def _arrow(ax, pts, color="#444444", lw=1.3, ls="-"):
    """Polyligne terminee par une fleche."""
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    ax.plot(xs[:-1] + [xs[-1]], ys[:-1] + [ys[-1]], color=color, linewidth=lw, linestyle=ls,
            zorder=2, solid_capstyle="butt")
    ax.annotate("", xy=pts[-1], xytext=pts[-2],
                arrowprops=dict(arrowstyle="-|>", color=color, lw=lw, mutation_scale=10),
                zorder=2)


def _terminal(ax, x, y, text, fill, edge):
    ax.text(x, y, text, ha="center", va="center", fontsize=8.5, zorder=5,
            bbox=dict(boxstyle="round,pad=0.35", facecolor=fill, edgecolor=edge, linewidth=1.0))


def draw_flowsheet_png(data, lang="fr", dpi=170):
    """Dessine le flowsheet en PNG (BytesIO). Disposition : ligne principale de gauche a
    droite (alimentation -> appareils -> rejet final), produits vers le bas, boucles (charge
    circulante) et sauts au-dessus."""
    nodes = data.get("nodes", [])
    streams = data.get("streams", [])
    by_id = {n["id"]: n for n in nodes}
    xpos = {FEED_NODE: 0.0}
    for i, n in enumerate(nodes):
        xpos[n["id"]] = _DX * (i + 1)
    idx = {n["id"]: i for i, n in enumerate(nodes)}
    tail_num = final_tail_stream(data)
    x_end = _DX * (len(nodes) + 1)

    # Flux "au-dessus" (boucles et sauts vers l'avant) : un niveau par flux, du plus court au
    # plus long, car un arc court sous un arc long ne se croise pas.
    over = [s for s in streams if s["dst"] != FINAL_SINK and s["src"] != FEED_NODE
            and idx.get(s["dst"], 0) != idx.get(s["src"], 0) + 1]
    over.sort(key=lambda s: abs(idx[s["dst"]] - idx[s["src"]]))
    y_over0 = _H / 2 + 0.45                    # premier niveau des flux au-dessus
    n_down_max = max([sum(1 for s in streams if s["src"] == n["id"] and s["dst"] == FINAL_SINK
                          and s["num"] != tail_num) for n in nodes] or [0])

    width_in = max(6.2, 1.55 * (len(nodes) + 2))
    top = y_over0 + 0.4 * len(over) + 0.2
    bottom = _Y_PROD - 0.55 if n_down_max else -_H / 2 - 0.9
    height_in = width_in * (top - bottom) / (x_end + 1.6)
    height_in = max(2.6, min(height_in * 1.15, 6.5))
    fig, ax = plt.subplots(figsize=(width_in, height_in))

    # Alimentation.
    feed = data.get("feed", {})
    _terminal(ax, 0.0, 0.0, f"{_tx('feed', lang)}\n{feed.get('tph', 0):.0f} t/h",
              "#d4edda", "#3b7d3b")

    # Appareils + libelles. Les libelles vont SOUS le symbole, car le dessus est reserve aux
    # boucles de charge circulante ; si un produit descend de l'appareil, le libelle se cale a
    # gauche de sa fleche pour ne pas etre traverse.
    for n in nodes:
        x = xpos[n["id"]]
        _draw_symbol(ax, n["type"], x, 0.0)
        descend = any(s["src"] == n["id"] and s["dst"] == FINAL_SINK and s["num"] != tail_num
                      for s in streams)
        xl, ha = (x - 0.1, "right") if descend else (x, "center")
        nom = _wrap(node_label(n, lang))
        ax.text(xl, -_H / 2 - 0.2, nom, ha=ha, va="top", fontsize=9.2, linespacing=1.0,
                fontweight="bold", color="#222222", zorder=5)
        ligne = _metric_line(n, lang)
        if ligne:
            ax.text(xl, -_H / 2 - 0.2 - 0.24 * (nom.count("\n") + 1), ligne, ha=ha, va="top",
                    fontsize=8, color="#555555", zorder=5)

    # Flux.
    level = {s["num"]: y_over0 + 0.4 * k for k, s in enumerate(over)}
    down_rank = {}
    for s in streams:
        src, dst = s["src"], s["dst"]
        txt = f"{s['tph']:.0f} t/h"
        if src == FEED_NODE:
            x1 = 0.55
            x2 = xpos[dst] - _half(by_id[dst]["type"])
            _arrow(ax, [(x1, 0), (x2, 0)])
            _tag(ax, (x1 + x2) / 2 - 0.3, 0.3, s["num"], txt)
            continue
        xs = xpos[src]
        if dst == FINAL_SINK:
            if s["num"] == tail_num:
                x1, x2 = xs + _half(by_id[src]["type"]), x_end - 0.55
                _arrow(ax, [(x1, 0), (x2, 0)], color="#8a2b2b")
                _tag(ax, (x1 + x2) / 2 - 0.3, 0.3, s["num"], txt, color="#8a2b2b")
                _terminal(ax, x_end, 0.0, f"{_tx('final_tail', lang)}\n{s['tph']:.0f} t/h",
                          "#f8d7da", "#8a2b2b")
            else:
                k = down_rank.get(src, 0)
                down_rank[src] = k + 1
                xo = xs + (0.28 * k if k else 0.0)
                y_bot = -_H / 2
                pts = [(xo, y_bot), (xo, _Y_PROD + 0.35)]
                if k:
                    pts = [(xs + _W / 2, -0.12), (xo + 0.35, -0.12), (xo + 0.35, _Y_PROD + 0.35)]
                    xo = xo + 0.35
                _arrow(ax, pts, color="#1f5f99")
                _tag(ax, xo, _Y_PROD + 0.8, s["num"], txt, color="#1f5f99")
                _terminal(ax, xo, _Y_PROD, product_label(s, by_id, lang), "#dbe9f6", "#1f5f99")
            continue
        xd = xpos[dst]
        if s["num"] not in level:
            # Flux direct vers l'appareil suivant (ligne principale).
            _arrow(ax, [(xs + _half(by_id[src]["type"]), 0), (xd - _half(by_id[dst]["type"]), 0)])
            _tag(ax, (xs + xd) / 2 - 0.3, 0.3, s["num"], txt)
        else:
            yl = level[s["num"]]
            color = "#b5651d" if s.get("recycle") else "#444444"
            ls = "--" if s.get("recycle") else "-"
            off = 0.22 if s.get("recycle") else -0.22
            pts = [(xs + off, _H / 2 + 0.05), (xs + off, yl), (xd - off, yl), (xd - off, _H / 2 + 0.05)]
            # On contourne les libelles d'appareil : la montee demarre au bord du symbole.
            _arrow(ax, pts, color=color, ls=ls)
            lab = txt
            if s.get("cl_pct") is not None:
                lab = f"{txt} · {_tx('cc', lang)} {s['cl_pct']:.0f} %"
            _tag(ax, (xs + xd) / 2, yl, s["num"], lab, color=color, side="above")

    ax.set_xlim(-0.75, x_end + 0.85)
    ax.set_ylim(bottom, top)
    ax.set_aspect("equal")
    ax.axis("off")
    fig.tight_layout(pad=0.2)
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=dpi, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    buf.seek(0)
    return buf, _image_ratio(buf)


def _image_ratio(buf):
    """Rapport hauteur/largeur du PNG produit (bbox_inches='tight' change la taille)."""
    from PIL import Image as PILImage
    pos = buf.tell()
    buf.seek(0)
    with PILImage.open(buf) as im:
        w, h = im.size
    buf.seek(pos)
    return h / float(w)
