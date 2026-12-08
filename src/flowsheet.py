"""
Moteur de flowsheet a graphe, car un circuit reel n'est pas une simple serie : il peut
comporter des BOUCLES (charge circulante, ex. sousverse de cyclone -> broyeur -> retour
cyclone). On decrit donc le circuit en NOEUDS (unites) + CONNEXIONS (ou va chaque sortie),
ce qui permet n'importe quelle topologie. Ce palier pose la STRUCTURE et sa VALIDATION ;
le solveur (parcours, puis point fixe pour les boucles) viendra par-dessus.

Un noeud special "FEED" represente l'alimentation (sortie "out"). La destination "FINAL"
represente une sortie du circuit (produit ou rejet final).
"""

# Sorties nommees par type d'unite, car chaque appareil produit des flux differents : ainsi
# le moteur sait, pour un noeud donne, quelles sorties il faut connecter.
UNIT_OUTPUTS = {
    "shaking_table": ["concentre", "rejet"],
    "spiral": ["concentre", "rejet"],
    "falcon": ["concentre", "rejet"],
    "magnetic": ["concentre", "rejet"],
    "flotation": ["concentre", "rejet"],
    "ball_mill": ["out"],                    # transforme : une seule sortie
    "hydrocyclone": ["overflow", "underflow"],
}

FEED_NODE = "FEED"     # noeud d'alimentation (sortie "out")
FINAL_SINK = "FINAL"   # destination : sort du circuit


def outputs_of(unit_type):
    """Sorties nommees d'un type d'unite, car le moteur doit savoir quoi connecter : ainsi
    on lit le registre, en levant une erreur claire si le type est inconnu."""
    if unit_type == FEED_NODE:
        return ["out"]
    if unit_type not in UNIT_OUTPUTS:
        raise ValueError(f"Type d'unite inconnu pour le flowsheet : {unit_type}")
    return UNIT_OUTPUTS[unit_type]


def make_flowsheet(nodes, connections):
    """
    Construit un circuit-graphe, car un flowsheet = noeuds + connexions : ainsi on regroupe
    la description dans une structure unique, prete a valider puis a resoudre.
    nodes : dict {node_id: {"unit_type": ..., "settings": {...}}}.
    connections : liste de dicts {"from": (node_id, output_name), "to": node_id_or_FINAL}.
    """
    return {"nodes": dict(nodes), "connections": list(connections)}


def validate_flowsheet(flowsheet):
    """
    Verifie la coherence d'un circuit-graphe, car un graphe mal cable ne peut pas etre
    resolu : ainsi on detecte les erreurs AVANT tout calcul et on renvoie la liste des
    problemes (vide si tout va bien).
    Controles : noeuds references existants, chaque sortie de chaque noeud connectee une
    seule fois, sorties valides pour le type, presence d'une alimentation.
    """
    errors = []
    nodes = flowsheet["nodes"]
    conns = flowsheet["connections"]
    known = set(nodes.keys()) | {FEED_NODE}

    # 1) Chaque connexion reference des noeuds connus (source et destination).
    for c in conns:
        src_node, src_out = c["from"]
        dst = c["to"]
        if src_node not in known:
            errors.append(f"Connexion depuis un noeud inconnu : {src_node}")
            continue
        # La sortie doit exister pour le type du noeud source.
        if src_node == FEED_NODE:
            valid_outs = outputs_of(FEED_NODE)
        else:
            valid_outs = outputs_of(nodes[src_node]["unit_type"])
        if src_out not in valid_outs:
            errors.append(f"Sortie '{src_out}' invalide pour le noeud '{src_node}' "
                          f"(sorties valides : {valid_outs})")
        if dst != FINAL_SINK and dst not in nodes:
            errors.append(f"Connexion vers un noeud inconnu : {dst}")

    # 2) Chaque sortie de chaque noeud est connectee EXACTEMENT une fois, car un flux non
    # connecte serait perdu et une sortie doublement connectee serait ambigue.
    connected = {}
    for c in conns:
        key = c["from"]
        connected[key] = connected.get(key, 0) + 1
    # FEED : sa sortie "out" doit etre connectee.
    if (FEED_NODE, "out") not in connected:
        errors.append("L'alimentation (FEED) n'est connectee a aucun noeud.")
    for node_id, node in nodes.items():
        for out in outputs_of(node["unit_type"]):
            n = connected.get((node_id, out), 0)
            if n == 0:
                errors.append(f"Sortie '{out}' du noeud '{node_id}' non connectee "
                              f"(flux perdu).")
            elif n > 1:
                errors.append(f"Sortie '{out}' du noeud '{node_id}' connectee {n} fois "
                              f"(ambigu).")

    return errors


def has_cycle(flowsheet):
    """
    Detecte si le graphe contient une boucle (charge circulante), car le solveur devra
    iterer si oui, ou calculer en une passe si non : ainsi on parcourt le graphe en DFS et
    l'on signale tout retour vers un noeud deja dans la pile courante.
    Retour : True si au moins une boucle existe, sinon False.
    """
    nodes = flowsheet["nodes"]
    # Graphe d'adjacence : node -> liste des noeuds destinations (hors FINAL).
    adj = {n: [] for n in nodes}
    adj[FEED_NODE] = []
    for c in flowsheet["connections"]:
        src = c["from"][0]
        dst = c["to"]
        if dst != FINAL_SINK:
            adj.setdefault(src, []).append(dst)

    WHITE, GRAY, BLACK = 0, 1, 2
    color = {n: WHITE for n in adj}

    def dfs(u):
        color[u] = GRAY
        for v in adj.get(u, []):
            if color.get(v, WHITE) == GRAY:
                return True                 # retour vers un noeud de la pile -> boucle
            if color.get(v, WHITE) == WHITE and dfs(v):
                return True
        color[u] = BLACK
        return False

    for n in adj:
        if color[n] == WHITE and dfs(n):
            return True
    return False

import copy

import numpy as np


def apply_node(unit_type, settings, feed_stream, prop_lookup=None, assay_func=None,
               grid=None, apply_p80_func=None):
    """
    Applique la physique d'un noeud a son flux d'entree et renvoie ses sorties NOMMEES, car
    le solveur graphe raisonne en sorties (concentre/rejet, overflow/underflow, out) : ainsi
    on aiguille vers la bonne loi (les MEMES que run_series) et l'on renvoie un dict
    {nom_sortie: flux}. Aucune physique n'est reecrite ici, seulement routee.
    """
    # Imports locaux, car flowsheet ne doit pas dependre de circuit au chargement.
    from separation import SeparationUnit
    from circuit import apply_unit
    from comminution import grind_stream
    from classification import classify_stream

    if unit_type == "ball_mill":
        # Le materiau (preset) est passe a grind_stream, sans modifier d'etat global.
        ground = copy.deepcopy(feed_stream)
        grind_stream(ground, work_index=settings.get("work_index", 15.0),
                     energy_kwht=settings.get("energy_kwht", 10.0),
                     grid=grid, apply_p80_func=apply_p80_func,
                                          pct_solids=settings.get("pct_solids", 75.0),
                     mode=settings.get("mode", "humide"),
                     filling_pct=settings.get("filling_pct", 37.0),
                     comblement_u=settings.get("comblement_u", 1.0),
                     modele=settings.get("modele_broyage", "bond"),
                     ball_distribution=settings.get("ball_distribution"),
                     materiau=settings.get("materiau", "personnalise"),
                     energy_mode=settings.get("energy_mode", "energie_specifique"),
                     power_kw=settings.get("power_kw"))
        return {"out": ground}
    
    if unit_type == "hydrocyclone":
        over, under = classify_stream(
            feed_stream, diameter_cm=settings.get("diameter_cm", 15.0),
            pressure_kpa=settings.get("pressure_kpa", 100.0), grid=grid,
            apply_p80_func=apply_p80_func, pct_solids=settings.get("pct_solids", 50.0),
            underflow_pct_solids=settings.get("underflow_pct_solids", 70.0),
            prop_lookup=prop_lookup, assay_func=assay_func)
        return {"overflow": over, "underflow": under}

    # Separateurs classiques (gravite, magnetique, flottation).
    unit = SeparationUnit(unit_type, settings)
    conc, tail = apply_unit(feed_stream, unit, prop_lookup=prop_lookup, assay_func=assay_func)
    return {"concentre": conc, "rejet": tail}

def merge_streams(streams, grid=None, assay_func=None):
    """
    Additionne plusieurs flux en un seul (ex. alimentation fraiche + charge circulante), en
    conservant tout ce qui est extensif : masse par (mineral, classe granulometrique), or par
    composante (grammes), eau. Les proprietes intensives propres a un mineral et a une classe
    (liberation, etat de flottabilite) sont moyennees en ponderant par la masse de ce mineral
    DANS CETTE CLASSE (part libre ou mixte pour l'etat de flottabilite).
    assay_func : fonction mineral -> elements pour les mineraux personnalises.
    """
    import numpy as np
    import gold as au
    import texture as tx
    from data_models import Stream, LiberationState
    from mineralogy import assays_from_modal
    from size_classes import p80_from_psd, DEFAULT_GRID_UM
    from water import water_of
    streams = [s for s in streams if s is not None and s.solids_tph > 1e-12]
    if not streams:
        return None
    if len(streams) == 1:
        return copy.deepcopy(streams[0])
    if grid is None:
        grid = tx.stream_grid(streams[0]) or DEFAULT_GRID_UM

    total_mass = sum(s.solids_tph for s in streams)
    minerals = []
    for s in streams:
        for m in s.modal:
            if m not in minerals:
                minerals.append(m)
    has_classes = all(s.psd_curve is not None for s in streams)
    # Masse par (flux, mineral, classe).
    mass = {m: [s.solids_tph * s.modal.get(m, 0.0) / 100.0 * tx.mineral_psd(s, m) for s in streams]
            for m in minerals}
    mass_tot = {m: sum(a.sum() for a in mass[m]) for m in minerals}
    modal = {m: mass_tot[m] / total_mass * 100.0 for m in minerals}

    psd = mpsd = None
    if has_classes:
        mc = {m: sum(mass[m]) for m in minerals}
        psd = (sum(mc.values()) / total_mass).tolist()
        mpsd = {m: mc[m] / mc[m].sum() if mc[m].sum() > 1e-15 else np.asarray(psd)
                for m in minerals}

    def wavg(m, values):
        """Moyenne ponderee classe par classe par la masse du mineral."""
        w = mass[m]
        num = sum(wi * vi for wi, vi in zip(w, values))
        den = sum(w)
        fallback = sum(values) / len(values)
        return np.where(den > 1e-15, num / np.where(den > 1e-15, den, 1.0), fallback)

    classes = {m: wavg(m, [tx.class_liberation(s, m) for s in streams]) for m in minerals}

    def mean_by_mass(m, getter):
        w = [a.sum() for a in mass[m]]
        tot = sum(w)
        vals = [getter(s) for s in streams]
        pairs = [(wi, v) for wi, v in zip(w, vals) if v is not None]
        if not pairs:
            return None
        if tot <= 1e-15:
            return pairs[0][1]
        return sum(wi * v for wi, v in pairs) / max(sum(wi for wi, _ in pairs), 1e-15)

    texture = None
    if any(s.liberation.texture for s in streams):
        texture = {}
        for m in minerals:
            v = mean_by_mass(m, lambda s: (s.liberation.texture or {}).get(m))
            if v is not None:
                texture[m] = v
    assoc = None
    if any(s.liberation.associations for s in streams):
        assoc = {}
        for m in minerals:
            w = [a.sum() for a in mass[m]]
            tot = sum(w) or 1.0
            acc = {}
            for wi, s in zip(w, streams):
                for k, v in ((s.liberation.associations or {}).get(m) or {}).items():
                    acc[k] = acc.get(k, 0.0) + wi / tot * v
            if acc:
                assoc[m] = acc

    # Etat de flottabilite (classes x etats), pondere par la masse libre / mixte par classe.
    bins = None
    keys = set()
    for s in streams:
        keys |= set(s.flot_bins or {})
    if keys:
        from laws_flotation import FREE_GOLD_KEY, LOCKED_SUFFIX, N_FLOT_BINS
        bins = {}
        nc = len(psd) if psd is not None else 1
        for k in keys:
            if k == FREE_GOLD_KEY:
                w = [np.full(1, s.assays.get("Au_free_gt", 0.0) * s.solids_tph) for s in streams]
            elif k.endswith(LOCKED_SUFFIX):
                mk = k[:-len(LOCKED_SUFFIX)]
                w = [a * (1.0 - tx.class_liberation(s, mk))
                     for a, s in zip(mass.get(mk, [np.zeros(nc)] * len(streams)), streams)]
            else:
                w = [a * tx.class_liberation(s, k)
                     for a, s in zip(mass.get(k, [np.zeros(nc)] * len(streams)), streams)]
            rows = None
            for wi, s in zip(w, streams):
                b = (s.flot_bins or {}).get(k)
                shape = (len(wi), N_FLOT_BINS)
                b = np.full(shape, 1.0 / N_FLOT_BINS) if b is None else np.asarray(b, dtype=float)
                contrib = b * np.asarray(wi, dtype=float)[:, None]
                rows = contrib if rows is None else rows + contrib
            tot = rows.sum(axis=1, keepdims=True)
            bins[k] = np.where(tot > 1e-15, rows / np.where(tot > 1e-15, tot, 1.0),
                               1.0 / N_FLOT_BINS)

    assays = assay_func(modal) if assay_func is not None else assays_from_modal(modal)
    if any(au.has_gold(s.assays) for s in streams):
        comp_g = {c: 0.0 for c in au.COMPONENTS}
        for s in streams:
            if au.has_gold(s.assays):
                for c, v in au.components(s.assays).items():
                    comp_g[c] += v * s.solids_tph
        au.write(assays, {c: g / total_mass for c, g in comp_g.items()})

    water = sum(water_of(s) for s in streams)
    pct_solids = 100.0 * total_mass / (total_mass + water) if water > 0 else 100.0

    profiles = {s.profile_name for s in streams}
    merged = Stream(
        name="merge",
        solids_tph=total_mass,
        modal=modal,
        liberation=LiberationState(degree={m: 1.0 for m in minerals},
                                   classes=classes if has_classes else None,
                                   associations=assoc, texture=texture),
        p80_um=round(p80_from_psd(grid, psd), 1) if psd else streams[0].p80_um,
        psd_curve=psd,
        pct_solids_mass=pct_solids,
        assays=assays,
        flot_bins=bins,
        profile_name=profiles.pop() if len(profiles) == 1 else None,
        size_grid=list(grid) if has_classes else None,
        mineral_psd=mpsd,
        au_grain_um=_gold_weighted_grain(streams),
    )
    merged.water_tph = water
    if has_classes:
        tx.refresh_degree(merged)
    else:
        for m in minerals:
            merged.liberation.degree[m] = float(classes[m][0])
    return merged


def _gold_weighted_grain(streams):
    """Taille de grain d'or d'un melange, ponderee par l'or libre de chaque flux."""
    pairs = [(s.assays.get("Au_free_gt", 0.0) * s.solids_tph, s.au_grain_um)
             for s in streams if getattr(s, "au_grain_um", None)]
    tot = sum(w for w, _ in pairs)
    if not pairs:
        return None
    if tot <= 0:
        return pairs[0][1]
    return sum(w * g for w, g in pairs) / tot


def solve_once(flowsheet, feed, prop_lookup=None, assay_func=None,
               grid=None, apply_p80_func=None, incoming_override=None):
    """
    Resout un flowsheet SANS boucle en une passe, car sans charge circulante l'ordre de
    calcul existe toujours (tri topologique) : ainsi chaque noeud est calcule quand ses
    alimentations sont pretes, et ses sorties sont routees vers les destinataires.
    incoming_override : pour le futur solveur iteratif, flux de retour a injecter au depart.
    Retour : dict {node_id: {nom_sortie: flux}} + les flux FINAL collectes.
    """
    nodes = flowsheet["nodes"]
    conns = flowsheet["connections"]

    # Adjacence : pour router les sorties. dest_of[(node, out)] = liste de noeuds destinataires.
    dest_of = {}
    for c in conns:
        dest_of.setdefault(c["from"], []).append(c["to"])

    # Alimentations en attente par noeud : liste de flux recus.
    incoming = {n: [] for n in nodes}
    if incoming_override:
        for n, streams in incoming_override.items():
            incoming[n].extend(streams)
    # Le FEED alimente ses destinataires.
    for dst in dest_of.get((FEED_NODE, "out"), []):
        if dst != FINAL_SINK:
            incoming[dst].append(feed)

    # Ordre topologique (Kahn), car un noeud n'est calculable que quand toutes ses entrees
    # sont connues : ainsi on traite les noeuds sans dependance en attente d'abord.
    # On compte, par noeud, combien de connexions entrantes viennent d'autres NOEUDS (pas FEED).
    from collections import deque
    in_deg = {n: 0 for n in nodes}
    for c in conns:
        src = c["from"][0]
        dst = c["to"]
        if dst != FINAL_SINK and src != FEED_NODE:
            in_deg[dst] += 1
    # Les noeuds alimentes uniquement par FEED (ou override) demarrent.
    queue = deque([n for n in nodes if in_deg[n] == 0])

    node_outputs = {}
    node_feeds = {}
    node_water = {}      # eau ajoutee (>0) ou retiree (<0) par noeud, t/h (Lot 2, B9)
    finals = []

    while queue:
        node_id = queue.popleft()
        node = nodes[node_id]
        feed_in = merge_streams(incoming[node_id], grid=grid, assay_func=assay_func)
        node_feeds[node_id] = feed_in
        if feed_in is None:
            node_outputs[node_id] = {}
        else:
            outs = apply_node(node["unit_type"], node["settings"], feed_in,
                              prop_lookup=prop_lookup, assay_func=assay_func,
                              grid=grid, apply_p80_func=apply_p80_func)
            node_outputs[node_id] = outs
            node_water[node_id] = sum(getattr(st, "water_added_tph", 0.0) or 0.0
                                      for st in outs.values() if st is not None)
            # Router chaque sortie vers ses destinataires.
            for out_name, stream in outs.items():
                for dst in dest_of.get((node_id, out_name), []):
                    if dst == FINAL_SINK:
                        finals.append((f"{node_id}_{out_name}", stream))
                    else:
                        incoming[dst].append(stream)
        # Decrementer les dependances des destinataires.
        for c in conns:
            if c["from"][0] == node_id and c["to"] != FINAL_SINK:
                in_deg[c["to"]] -= 1
                if in_deg[c["to"]] == 0:
                    queue.append(c["to"])

    return {"node_outputs": node_outputs, "finals": finals, "node_feeds": node_feeds,
            "node_water": node_water}

def find_tear_edges(flowsheet):
    """
    Identifie les connexions de RETOUR (tear streams) qui ferment les boucles, car pour
    resoudre un circuit ferme on coupe ces flux, on les suppose vides au depart, puis on
    itere : ainsi le circuit devient calculable en une passe a chaque tour. On repere les
    aretes qui pointent vers un noeud deja dans la pile DFS courante (arete arriere).
    Retour : liste de connexions (dicts) considerees comme tears.
    """
    nodes = flowsheet["nodes"]
    conns = flowsheet["connections"]
    # Adjacence noeud -> liste de (noeud_destination, connexion).
    adj = {n: [] for n in nodes}
    adj[FEED_NODE] = []
    for c in conns:
        src = c["from"][0]
        dst = c["to"]
        if dst != FINAL_SINK:
            adj.setdefault(src, []).append((dst, c))

    WHITE, GRAY, BLACK = 0, 1, 2
    color = {n: WHITE for n in adj}
    tears = []

    def dfs(u):
        color[u] = GRAY
        for v, conn in adj.get(u, []):
            if color.get(v, WHITE) == GRAY:
                tears.append(conn)          # arete arriere -> ferme une boucle -> tear
            elif color.get(v, WHITE) == WHITE:
                dfs(v)
        color[u] = BLACK

    for n in adj:
        if color[n] == WHITE:
            dfs(n)
    return tears


def solve_iterative(flowsheet, feed, prop_lookup=None, assay_func=None,
                    grid=None, apply_p80_func=None, tol=1e-6, max_iter=500):
    """
    Resout un flowsheet AVEC boucles par iteration de point fixe (methode du tear stream),
    car un circuit ferme est circulaire : ainsi on coupe les flux de retour, on les suppose
    vides, puis on recalcule en injectant a chaque tour le tear estime au tour precedent,
    jusqu'a stabilisation du debit (charge circulante convergee).

    Gestion robuste, car un circuit mal regle peut ne pas converger : ainsi on detecte la
    divergence (charge circulante croissant sans fin), un plafond absolu (10x l'alimentation),
    et le depassement du nombre d'iterations. Dans tous ces cas on renvoie le DERNIER etat
    calcule avec un statut explicite, plutot qu'un echec muet.

    Statuts possibles : 'converged', 'max_iter_reached', 'diverged', 'circulating_load_too_high'.
    """
    tears = find_tear_edges(flowsheet)
    cut_conns = [c for c in flowsheet["connections"] if c not in tears]
    cut_fs = {"nodes": flowsheet["nodes"], "connections": cut_conns}

    tear_streams = {i: None for i in range(len(tears))}
    prev_debits = [0.0] * len(tears)
    history = []                     # debit total du/des tears a chaque iteration
    feed_mass = feed.solids_tph
    load_ceiling = 10.0 * feed_mass  # plafond absolu de charge circulante
    rising_count = 0                 # nb d'iterations consecutives de croissance monotone
    x_vecs = [None] * len(tears)     # tears injectes (vecteurs extensifs)
    x_prev = [None] * len(tears)
    g_prev = [None] * len(tears)
    feed_gold_g = feed.assays.get("Au_gt", 0.0) * feed.solids_tph
    gold_scale = feed_mass / feed_gold_g if feed_gold_g > 0 else 0.0

    status = "max_iter_reached"
    n_iter = 0
    res = None

    for it in range(max_iter):
        n_iter = it + 1
        incoming_override = {}
        for i, tear in enumerate(tears):
            stream = tear_streams[i]
            if stream is not None:
                dst = tear["to"]
                incoming_override.setdefault(dst, []).append(stream)

        res = solve_once(cut_fs, feed, prop_lookup=prop_lookup, assay_func=assay_func,
                         grid=grid, apply_p80_func=apply_p80_func,
                         incoming_override=incoming_override)

        new_debits = []
        computed = []
        for i, tear in enumerate(tears):
            src_node, src_out = tear["from"]
            outs = res["node_outputs"].get(src_node, {})
            stream = outs.get(src_out)
            computed.append(stream)
            new_debits.append(stream.solids_tph if stream is not None else 0.0)

        total_tear = sum(new_debits)
        history.append(round(total_tear, 2))

        # Plafond absolu : charge circulante ingerable -> on arrete.
        if total_tear > load_ceiling:
            status = "circulating_load_too_high"
            tear_streams = dict(enumerate(computed))
            break

        # Convergence : ecart entre le tear calcule g(x) et le tear injecte x, sur la
        # COMPOSITION complete (masse par mineral et par classe, eau, or ramene a l'echelle du
        # debit), rapporte au debit d'alimentation fraiche.
        max_rel = 0.0
        for i in range(len(tears)):
            g_vec = _stream_vector(computed[i], gold_scale)
            x_vec = x_vecs[i] if x_vecs[i] is not None else np.zeros_like(g_vec)
            if x_vec.size != g_vec.size:
                x_vec = np.zeros_like(g_vec)
            if g_vec.size:
                max_rel = max(max_rel, float(np.max(np.abs(g_vec - x_vec))) / max(feed_mass, 1e-9))
            # Acceleration de Wegstein bornee (B11), car une charge circulante d'un composant
            # dense (or, galene) converge lentement par substitution directe (rapport proche de
            # 1) : pente secante s par composante, q = s/(s-1) borne a [-5, 0], puis
            # x_suivant = q.x + (1-q).g(x) ; les grandeurs intensives viennent de g(x).
            x_next = g_vec
            if (it >= 2 and computed[i] is not None and x_prev[i] is not None
                    and g_prev[i] is not None and x_prev[i].size == g_vec.size == g_prev[i].size):
                dx = x_vec - x_prev[i]
                dg = g_vec - g_prev[i]
                with np.errstate(divide="ignore", invalid="ignore"):
                    slope = np.where(np.abs(dx) > 1e-12, dg / dx, 0.0)
                    q = np.where(np.abs(slope - 1.0) > 1e-12, slope / (slope - 1.0), 0.0)
                q = np.clip(q, -5.0, 0.0)
                x_next = np.maximum(q * x_vec + (1.0 - q) * g_vec, 0.0)
            x_prev[i], g_prev[i] = x_vec, g_vec
            x_vecs[i] = x_next
            tear_streams[i] = (_vector_to_stream(computed[i], x_next, gold_scale, assay_func)
                               if computed[i] is not None else None)

        # Detection de divergence, car une hausse n'est PAS une divergence si elle ralentit
        # (convergence lente) : ainsi on regarde l'ecart entre iterations. Si l'ecart
        # AUGMENTE sur plusieurs tours (au lieu de diminuer), la charge circulante s'emballe.
        if len(history) >= 3:
            ecart_actuel = abs(history[-1] - history[-2])
            ecart_precedent = abs(history[-2] - history[-3])
            if ecart_actuel > ecart_precedent * 1.001:   # l'ecart grandit -> emballement
                rising_count += 1
            else:                                          # l'ecart retrecit -> ca converge
                rising_count = 0
        if rising_count >= 5:
            status = "diverged"
            break

        prev_debits = new_debits

        if len(tears) == 0 or max_rel < tol:
            tear_streams = dict(enumerate(computed))
            status = "converged"
            break

    converged = (status == "converged")
    return {"node_outputs": res["node_outputs"], "finals": res["finals"],
            "node_feeds": res.get("node_feeds", {}),
            "water_balance": water_balance(feed, res),
            "n_iter": n_iter, "converged": converged, "status": status,
            "tear_debits": prev_debits if converged else [round(d, 2) for d in new_debits],
            "n_tears": len(tears), "history": history}
def water_balance(feed, res):
    """Bilan eau d'un circuit resolu (Lot 2, B9) : eau de l'alimentation + eau ajoutee aux
    noeuds (dilutions, moins le sechage) = eau des produits finaux."""
    from water import water_of
    added = sum(res.get("node_water", {}).values())
    w_feed = water_of(feed)
    w_out = sum(water_of(s) for _, s in res["finals"])
    return {"eau_alimentation_tph": w_feed, "eau_ajoutee_tph": added,
            "eau_produits_tph": w_out, "ecart_tph": w_feed + added - w_out,
            "par_noeud_tph": dict(res.get("node_water", {}))}


def _stream_vector(stream, gold_scale=0.0):
    """Vecteur extensif d'un flux (t/h par mineral trie, t/h par classe, g/h d'or par
    composante), car la convergence doit porter sur toute la composition."""
    import gold as au
    if stream is None:
        return np.zeros(0)
    m = stream.solids_tph
    from water import water_of
    import texture as tx
    parts = [water_of(stream)]
    for k in sorted(stream.modal):
        parts += list(m * stream.modal[k] / 100.0 * tx.mineral_psd(stream, k))
    if au.has_gold(stream.assays) and gold_scale:
        # Or ramene a l'echelle du debit : un ecart relatif d'or compte autant qu'un ecart
        # relatif de masse (l'or dense s'accumule dans les charges circulantes et converge
        # plus lentement que la masse).
        parts += [m * v * gold_scale for v in au.components(stream.assays).values()]
    return np.asarray(parts, dtype=float)


def _vector_to_stream(template, vec, gold_scale, assay_func=None):
    """Reconstruit un flux depuis son vecteur extensif (inverse de _stream_vector), les
    grandeurs intensives (liberation par classe, etat de flottabilite, texture...) etant prises
    du flux modele : sert a injecter un tear accelere (Wegstein)."""
    import gold as au
    import texture as tx
    from mineralogy import assays_from_modal
    from water import set_water
    from size_classes import p80_from_psd
    out = copy.deepcopy(template)
    nc = tx.n_classes(template)
    minerals = sorted(template.modal)
    water = float(vec[0])
    mass = {m: np.asarray(vec[1 + i * nc: 1 + (i + 1) * nc], dtype=float) for i, m in enumerate(minerals)}
    total = sum(a.sum() for a in mass.values())
    if total <= 1e-12:
        return template
    out.solids_tph = total
    out.modal = {m: mass[m].sum() / total * 100.0 for m in template.modal}
    if template.psd_curve is not None:
        out.psd_curve = (sum(mass.values()) / total).tolist()
        out.mineral_psd = {m: mass[m] / mass[m].sum() if mass[m].sum() > 1e-15
                           else tx.mineral_psd(template, m) for m in template.modal}
        grid = tx.stream_grid(out)
        if grid is not None:
            out.p80_um = round(p80_from_psd(grid, out.psd_curve), 1)
    gold_comp = None
    if au.has_gold(template.assays) and gold_scale:
        g = np.asarray(vec[1 + len(minerals) * nc:], dtype=float)
        gold_comp = {c: float(v) / gold_scale / total for c, v in zip(au.COMPONENTS, g)}
    out.assays = assay_func(out.modal) if assay_func is not None else assays_from_modal(out.modal)
    if gold_comp is not None:
        au.write(out.assays, gold_comp)
    set_water(out, water)
    tx.refresh_degree(out)
    return out


def run_series_as_graph(feed, stages, prop_lookup=None, assay_func=None,
                        grid=None, apply_p80_func=None, returns=None):
    """
    Execute une liste d'etages (multi-voies) via le moteur GRAPHE, car on veut un moteur
    unique qui gere aussi bien la serie que les boucles : ainsi on construit un flowsheet
    ou chaque etage alimente le suivant (serie), plus d'eventuels RETOURS (charge circulante),
    puis on resout par point fixe. Le resultat est remis au format de run_series pour ne pas
    bouleverser l'affichage.

    stages : liste de dicts {name, unit_type, settings, ...} (ordre = serie).
    returns : liste optionnelle de retours {"from_stage": nom, "from_output": nom_sortie,
              "to_stage": nom} decrivant une sortie qui reboucle vers un etage anterieur.

    Retour : dict facon run_series (concentrates, final_tail, stage_feeds) + infos graphe
    (mill_outputs, cyclone_outputs, circulating : statut/iterations/debit).
    """
    # 1) Construire les noeuds.
    nodes = {}
    for s in stages:
        nodes[s["name"]] = {"unit_type": s["unit_type"], "settings": s["settings"]}

    # 2) Determiner les sorties qui sont "detournees" par un retour (pour ne pas les router
    # aussi en serie), car une sortie rebouclee ne continue pas vers l'etage suivant.
    returns = returns or []
    diverted = set()   # (stage_name, output_name) detournes vers un retour
    for r in returns:
        diverted.add((r["from_stage"], r["from_output"]))

    # 3) Construire les connexions.
    conns = []
    names = [s["name"] for s in stages]
    # Alimentation : le FEED alimente le premier etage.
    if names:
        conns.append({"from": (FEED_NODE, "out"), "to": names[0]})

    for idx, s in enumerate(stages):
        name = s["name"]
        outs = outputs_of(s["unit_type"])
        # La sortie "principale" qui continue en serie depend du type d'unite.
        if s["unit_type"] == "ball_mill":
            main_out = "out"
        elif s["unit_type"] == "hydrocyclone":
            main_out = s["settings"].get("continue_flux", "overflow")
        else:
            main_out = "concentre"   # separateurs : le concentre continue ? Non -> voir note
        # NOTE serie multi-voies actuelle : le flux qui CONTINUE est le REJET pour les
        # separateurs (le concentre sort), et la sortie choisie pour cyclone/broyeur.
        if s["unit_type"] in ("shaking_table", "spiral", "falcon", "magnetic", "flotation"):
            continue_out = "rejet"       # le rejet alimente l'etage suivant (le concentre sort)
        else:
            continue_out = main_out

        for out in outs:
            key = (name, out)
            if key in diverted:
                continue   # cette sortie part dans un retour, gere plus bas
            if out == continue_out and idx < len(stages) - 1:
                # continue vers l'etage suivant
                conns.append({"from": key, "to": names[idx + 1]})
            else:
                # sort du circuit
                conns.append({"from": key, "to": FINAL_SINK})

    # 4) Ajouter les retours (boucles).
    for r in returns:
        conns.append({"from": (r["from_stage"], r["from_output"]), "to": r["to_stage"]})

    fs = make_flowsheet(nodes, conns)

    # 5) Resoudre (iteratif : gere serie ET boucles).
    res = solve_iterative(fs, feed, prop_lookup=prop_lookup, assay_func=assay_func,
                          grid=grid, apply_p80_func=apply_p80_func)

    # 6) Remettre au format run_series : concentrates, final_tail, stage_feeds.
    node_outputs = res["node_outputs"]
    concentrates = {}
    mill_outputs = {}
    cyclone_outputs = {}
    for s in stages:
        name = s["name"]
        outs = node_outputs.get(name, {})
        if s["unit_type"] == "ball_mill":
            if "out" in outs:
                mill_outputs[name] = outs["out"]
        elif s["unit_type"] == "hydrocyclone":
            cyclone_outputs[name] = {"overflow": outs.get("overflow"),
                                     "underflow": outs.get("underflow")}
            # produit sortant = le flux NON continue
            cont = s["settings"].get("continue_flux", "overflow")
            other = "underflow" if cont == "overflow" else "overflow"
            if outs.get(other) is not None:
                concentrates[f"{name}_{other}"] = outs[other]
        else:
            if outs.get("concentre") is not None:
                concentrates[name] = outs["concentre"]

    # final_tail = le rejet du dernier separateur, ou le dernier flux serie. Approximation :
    # on prend le flux FINAL de plus grande masse qui n'est pas un concentre nomme.
    final_tail = None
    for fname, stream in res["finals"]:
        if fname.endswith("_rejet"):
            final_tail = stream
    if final_tail is None and res["finals"]:
        final_tail = max((s for _, s in res["finals"]), key=lambda x: x.solids_tph)

    # stage_feeds : flux d'entree reel de chaque etage (expose par le moteur graphe), car
    # les courbes par etage et l'affichage broyeur en ont besoin.
    stage_feeds = res.get("node_feeds", {})

    return {"concentrates": concentrates, "final_tail": final_tail,
            "stage_feeds": stage_feeds, "mill_outputs": mill_outputs,
            "cyclone_outputs": cyclone_outputs, "circulating": res,
            "node_outputs": node_outputs, "flowsheet": fs,
            "water_balance": res.get("water_balance")}