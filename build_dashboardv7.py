#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
build_dashboard.py — Générateur du dashboard protéomique HTML (module 4 du skill
ProteomicDataProcess), porté de la logique du skill vers Python.

PRINCIPE FONDAMENTAL
--------------------
Toutes les valeurs statistiques (p.val, p.adj, LFC, Pi, z-score GO, q-value,
clusters, HubScore...) proviennent EXCLUSIVEMENT des fichiers Excel produits par
les scripts R. Le script ne RECALCULE jamais ces statistiques : il lit, extrait,
embarque.

Seules exceptions explicitement prévues par le skill : les projections de
visualisation PCA et Scatter, car les feuilles `PCA` / `Scatter_Plots` du rapport
Excel ne contiennent que des images (pas de coordonnées). Ces projections sont
dérivées géométriquement des colonnes d'intensité log2 LFQ (aucune statistique
n'est recalculée).

ENTRÉES
-------
  rapportstatistique.xlsx        (obligatoire)  -> sheets Differential_Expression, Zscore_Heatmap,
                                                   ANOVA_Results, UpSet_Intersections
  rapportenrichissementGO.xlsx   (optionnel)    -> 1 sheet GO_* par contraste + images
  WGCNA_Emotional.xlsx           (optionnel)    -> sheet WGCNA_Results

SORTIE
------
  proteogen_dashboard.html  (template + bloc de données injecté)

USAGE
-----
  python build_dashboard.py                         # auto-détection dans /mnt/user-data/uploads
  python build_dashboard.py --uploads ./data        # auto-détection dans un dossier
  python build_dashboard.py --stats a.xlsx --go b.xlsx --wgcna c.xlsx --out dash.html
"""

import os
import re
import io
import sys
import json
import base64
import argparse
import openpyxl #type: ignore
import numpy as np
import pandas as pd

# ──────────────────────────────────────────────────────────────────────────────
# Constantes de seuils (identiques au skill / dashboard-python.md)
# ──────────────────────────────────────────────────────────────────────────────
P_THRESH = 0.05
LFC_THRESH = 0.26
# Statistique du seuil DEP (statut 's', résumés, volcano comparatif) : '_p.val' par
# défaut, '_p.adj' si le pipeline a choisi la p.adj (--params-json). P_THRESH /
# LFC_THRESH suivent alors aussi les seuils du pipeline (cf. main).
SIG_SUFFIX = '_p.val'
# Pré-filtre LARGE des points embarqués (curseurs du volcano) : indépendant des seuils
# choisis, pour que l'exploration interactive en p.val reste complète.
KEEP_P, KEEP_LFC = 0.05, 0.26
# Seuils p.adj du curseur du volcano (0.001 -> 0.1) pour la ligne équivalente en p brute
BH_GRID = [round(0.001 * k, 3) for k in range(1, 101)]
NS_VOLCANO_MAX = 1200   # NS échantillonnés dans le volcano (nuage dense)
NS_SCATTER_MAX = 2000   # NS échantillonnés dans le scatter (nuage dense comme l'Excel)
NS_CV          = 400    # Points sous-échantillonnés pour le CV plot
SEED = 42

META = {'Protein.Group', 'Protein.Names', 'Genes', 'First.Protein.Description',
        'N.Sequences', 'N.Proteotypic.Sequences', 'name',
        'imputed', 'num_NAs', 'Peptide_Count_min', 'significant',
        'dpc_source', 'n_precursors'}
NON_SAMPLE = {'name', 'Protein.Group', 'Protein.Names', 'Genes',
              'First.Protein.Description', 'N.Sequences', 'N.Proteotypic.Sequences',
              'ID', 'imputed', 'num_NAs', 'significant', 'Peptide_Count_min',
              'dpc_source', 'n_precursors'}

IMG_LABELS = ['lollipop', 'dotplot']  # ordre d'insertion dans les sheets GO

# Audit du 06/11/2026 — données transmises par Deimos (dashboard_params.json / _manifest)
_GO_MANIFEST = {}      # onglet GO_* -> contraste, d'après le _manifest (prioritaire sur le nom)
_GSEA_MANIFEST = {}    # onglet GSEA_* -> contraste (_manifest, schéma 1.3)
SAMPLE_LABELS = {}     # 'Condition_Replicate' -> libellé d'origine de l'échantillon
N_ITER_ROB = 0         # Robustness_Score = compte 0..N_ITER_ROB (0 = robustesse non calculée)


def _sig4(x):
    """p-value à 4 chiffres significatifs (un arrondi absolu à 6 décimales mettait à 0
    toute p < 5e-7)."""
    return float('%.4g' % x)


def read_manifest_go(path, section='go_sheet'):
    """{onglet: contraste} d'une section du _manifest de Deimos (go_sheet par défaut,
    gsea_sheet pour les onglets GSEA_*) ; {} sinon."""
    try:
        m = pd.read_excel(path, sheet_name='_manifest', header=None)
    except Exception:
        return {}
    out = {}
    for row in m.itertuples(index=False):
        vals = list(row)[:3]
        if len(vals) == 3 and str(vals[0]).strip() == section and pd.notna(vals[2]):
            out[str(vals[1]).strip()] = str(vals[2]).strip()
    return out


def read_analysis_matrix(path):
    """Onglet Log2_Impute (matrice des tests, colonnes renommées en Condition_Replicate
    par dashboard_integration), indexé par Protein.Group ; None si absent."""
    try:
        df = pd.read_excel(path, sheet_name='Log2_Impute')
    except Exception:
        return None
    if 'Protein.Group' not in df.columns:
        return None
    df = df.drop_duplicates('Protein.Group').set_index('Protein.Group')
    num = [c for c in df.columns if pd.api.types.is_numeric_dtype(df[c])]
    return df[num] if num else None


# ──────────────────────────────────────────────────────────────────────────────
# Détection des fichiers (par contenu, conformément au skill)
# ──────────────────────────────────────────────────────────────────────────────

# ──────────────────────────────────────────────────────────────────────────────
# VALIDATION DES FICHIERS D'ENTRÉE
# ──────────────────────────────────────────────────────────────────────────────

def validate_inputs(stats_path, go_path, wgcna_path, umap_path):
    """Vérifie la présence des sheets et colonnes obligatoires.
    Retourne une liste de warnings (non bloquants) et d'erreurs (bloquantes).
    """
    warnings = []
    errors   = []

    # ── Stats (obligatoire) ───────────────────────────────────────────────────
    try:
        xl = pd.ExcelFile(stats_path)
        sheets = set(xl.sheet_names)

        required_sheets = ['Differential_Expression', 'Zscore_Heatmap', 'ANOVA_Results']
        for s in required_sheets:
            if s not in sheets:
                errors.append(f"stats : sheet '{s}' manquante")

        if 'Differential_Expression' in sheets:
            df = pd.read_excel(stats_path, sheet_name='Differential_Expression', nrows=2)
            has_pval = any(str(c).endswith('_p.val') for c in df.columns)
            if not has_pval:
                errors.append("stats/Differential_Expression : aucune colonne *_p.val détectée "
                               "(contrastes manquants)")
            if 'name' not in df.columns:
                warnings.append("stats/Differential_Expression : colonne 'name' absente — "
                                 "les accessions ne seront pas disponibles")

        if 'UpSet_Intersections' not in sheets:
            warnings.append("stats : sheet 'UpSet_Intersections' absente — "
                             "UpSet plot désactivé")
        if 'raw_data' not in sheets:
            warnings.append("stats : sheet 'raw_data' absente — "
                             "figure Missing Values désactivée")

    except Exception as e:
        errors.append(f"stats : impossible de lire le fichier ({e})")

    # ── GO (optionnel) ────────────────────────────────────────────────────────
    if go_path:
        try:
            xl = pd.ExcelFile(go_path)
            go_sheets = [s for s in xl.sheet_names
                         if s.startswith('GO_') or s.lower().startswith('go')]
            if not go_sheets:
                warnings.append("GO : aucune sheet GO_* détectée")
            else:
                df = pd.read_excel(go_path, sheet_name=go_sheets[0], nrows=2)
                df = df[[c for c in df.columns if not str(c).startswith('Unnamed')]]
                for col in ['term_name', 'p_value', 'z_score']:
                    if col not in df.columns:
                        warnings.append(f"GO/{go_sheets[0]} : colonne '{col}' absente")
        except Exception as e:
            warnings.append(f"GO : impossible de lire le fichier ({e})")

    # ── WGCNA (optionnel) ─────────────────────────────────────────────────────
    if wgcna_path:
        try:
            xl = pd.ExcelFile(wgcna_path)
            wgcna_sheets = [s for s in xl.sheet_names if 'wgcna' in s.lower()]
            if not wgcna_sheets:
                warnings.append("WGCNA : aucune sheet contenant 'wgcna' détectée")
            else:
                df = pd.read_excel(wgcna_path, sheet_name=wgcna_sheets[0], nrows=2)
                for col in ['Gene_Name', 'Module_Color', 'HubScore']:
                    if col not in df.columns:
                        warnings.append(f"WGCNA/{wgcna_sheets[0]} : "
                                         f"colonne '{col}' absente")
        except Exception as e:
            warnings.append(f"WGCNA : impossible de lire le fichier ({e})")

    # ── UMAP (optionnel) ──────────────────────────────────────────────────────
    if umap_path:
        try:
            xl = pd.ExcelFile(umap_path)
            exact = [s for s in xl.sheet_names if s.strip().lower() == 'umap']
            umap_sheets = exact or [s for s in xl.sheet_names
                                    if 'umap' in s.lower() and 'pca' not in s.lower()]
            if not umap_sheets:
                warnings.append("UMAP : aucune sheet contenant 'umap' détectée")
            else:
                df = pd.read_excel(umap_path, sheet_name=umap_sheets[0], nrows=2)
                has_umap1 = any(str(c).lower() in ('umap1','umap_1','dim1') for c in df.columns)
                has_umap2 = any(str(c).lower() in ('umap2','umap_2','dim2') for c in df.columns)
                if not has_umap1 or not has_umap2:
                    warnings.append("UMAP : colonnes UMAP1/UMAP2 non trouvées")
        except Exception as e:
            warnings.append(f"UMAP : impossible de lire le fichier ({e})")

    return warnings, errors

def detect_files(uploads):
    """Reconnaît stats / GO / WGCNA / UMAP par leur contenu, pas par leur nom.

    Un même fichier peut remplir plusieurs rôles (ex : stats + WGCNA dans le même
    Excel). L'ordre de priorité pour l'attribution unique reste :
      1. Stats   (Differential_Expression ou Zscore présent)
      2. WGCNA   (sheet contenant 'wgcna')
      3. GO      (sheet commençant par GO_)
      4. UMAP    (sheet contenant 'umap')
    Si un fichier contient à la fois stats et WGCNA, il est assigné aux DEUX.
    """
    found = {'stats': None, 'go': None, 'wgcna': None, 'umap': None}
    if not os.path.isdir(uploads):
        return found
    for fn in sorted(os.listdir(uploads)):
        if not fn.lower().endswith('.xlsx'):
            continue
        path = os.path.join(uploads, fn)
        try:
            xl = pd.ExcelFile(path)
        except Exception:
            continue
        sheets = set(xl.sheet_names)

        is_stats = ('Differential_Expression' in sheets or
                    any('zscore' in s.lower() for s in sheets))
        is_wgcna = any('wgcna' in s.lower() for s in sheets)
        is_go    = any(s.startswith('GO_') or s.lower().startswith('go')
                       for s in sheets)
        is_umap  = any('umap' in s.lower() for s in sheets)

        # Assigner chaque rôle indépendamment (premier fichier qui convient gagne)
        if is_stats and found['stats'] is None:
            found['stats'] = path
        if is_wgcna and found['wgcna'] is None:
            found['wgcna'] = path
        if is_go and found['go'] is None:
            found['go'] = path
        if is_umap and found['umap'] is None:
            found['umap'] = path

    return found



# ──────────────────────────────────────────────────────────────────────────────
# MODE OFFLINE — embarquer Chart.js et xlsx.js dans le HTML
# ──────────────────────────────────────────────────────────────────────────────

def embed_libs(html, script_dir):
    """Remplace les balises <script src="cdnjs..."> par des scripts inline embarqués.
    Cherche chart.umd.js et xlsx.full.min.js dans script_dir (répertoire du script).
    Si introuvables, conserve les balises CDN (fallback).
    """
    import re as _re

    lib_files = {
        'chart.js':     ['chart.umd.js', 'chart.umd.min.js', 'chart.min.js'],
        'xlsx':         ['xlsx.full.min.js', 'xlsx.min.js'],
    }
    cdn_patterns = {
        'chart.js': _re.compile(r'<script[^>]+cdnjs[^>]+[Cc]hart[^>]+></script>'),
        'xlsx':     _re.compile(r'<script[^>]+cdnjs[^>]+xlsx[^>]+></script>'),
    }

    for lib_key, filenames in lib_files.items():
        content = None
        for fn in filenames:
            path = os.path.join(script_dir, fn)
            if os.path.isfile(path):
                with open(path, encoding='utf-8', errors='replace') as f:
                    content = f.read()
                size_kb = len(content.encode('utf-8')) // 1024
                print(f"  embed_libs : {fn} embarqué ({size_kb} KB).")
                break

        if content is None:
            print(f"  [warn] embed_libs : {lib_key} non trouvé dans {script_dir} — CDN conservé.")
            continue

        # Remplacer la balise CDN par un script inline
        pattern = cdn_patterns[lib_key]
        # Sécurité : seul '</script>' (avec >) peut fermer la balise prématurément
        # On remplace uniquement la séquence exacte '</script>' (insensible casse, avec >)
        import re as _re2
        safe_content = _re2.sub(
            r'<(/\s*script\s*>)',
            lambda m: '<\\' + m.group(1),
            content,
            flags=_re2.IGNORECASE
        )
        inline = '<script>' + safe_content + '</script>'
        if pattern.search(html):
            html = pattern.sub(lambda _: inline, html, count=1)
        else:
            print(f"  [warn] embed_libs : balise CDN {lib_key} introuvable dans le HTML.")

    return html

# ──────────────────────────────────────────────────────────────────────────────
# Helpers
# ──────────────────────────────────────────────────────────────────────────────
def norm(s):
    """Normalise un nom de condition pour le matching (Polyculture.1 == Polyculture_1
    == Polyculture-1). Retire points, underscores ET tirets, casse ignorée."""
    return str(s).lower().replace('.', '').replace('_', '').replace('-', '')


def find_cond_cols(cond_name, cond_map):
    """Colonnes d'une condition à partir d'un nom issu d'un contraste (noms normalisés).
    cond_map est {condition: [colonnes]}."""
    n = norm(cond_name)
    for cond, cols in cond_map.items():
        if norm(cond) == n:
            return list(cols)
    return []


def safe_str(v, limit=None):
    if v is None or (isinstance(v, float) and pd.isna(v)):
        return ''
    s = str(v)
    return s[:limit] if limit else s


# ──────────────────────────────────────────────────────────────────────────────
# Lecture du fichier statistique
# ──────────────────────────────────────────────────────────────────────────────
def read_stats(path):
    df_comp = pd.read_excel(path, sheet_name='Differential_Expression')

    # Détection automatique des contrastes
    contrasts = [c[:-len('_p.val')] for c in df_comp.columns if str(c).endswith('_p.val')]
    if not contrasts:
        raise ValueError("Aucun contraste détecté (colonnes *_p.val absentes de 'Differential_Expression').")

    df_z = pd.read_excel(path, sheet_name='Zscore_Heatmap')
    # sample_cols = colonnes numériques d'intensité (hors métadonnées)
    sample_cols = [c for c in df_z.columns
                   if c not in META and pd.api.types.is_numeric_dtype(df_z[c])]
    # Fallback : si df_z vide ou pas de colonnes numériques,
    # déduire sample_cols depuis la sheet Comparaison
    if not sample_cols:
        stat_suffixes = ('_p.val','_p.adj','_diff','_Pi_Score','_Robustness_Score',
                         'Pi_Score_','Robustness_Score_', '_limma', '_imputed')
        sample_cols = [c for c in df_comp.columns
                       if c not in NON_SAMPLE
                       and not any(c.endswith(s) or c.startswith(s)
                                   for s in stat_suffixes)
                       and pd.api.types.is_numeric_dtype(df_comp[c])]

    df_anova = pd.read_excel(path, sheet_name='ANOVA_Results')

    # Intersections : header en ligne 2
    try:
        df_inter = pd.read_excel(path, sheet_name='UpSet_Intersections', header=1)
        df_inter = df_inter[[c for c in df_inter.columns
                             if not str(c).startswith('Unnamed')]]
        if 'Protein.Group' in df_inter.columns:
            df_inter = df_inter.dropna(subset=['Protein.Group'])
    except Exception:
        df_inter = pd.DataFrame()

    return df_comp, df_z, df_anova, df_inter, contrasts, sample_cols


# ──────────────────────────────────────────────────────────────────────────────
# Conditions / cond_map
# ──────────────────────────────────────────────────────────────────────────────
def build_conditions(sample_cols):
    cond_map_inv = {col: col.rsplit('_', 1)[0] for col in sample_cols}
    conditions = list(dict.fromkeys(cond_map_inv.values()))
    cond_map = {cond: [c for c in sample_cols if cond_map_inv[c] == cond]
                for cond in conditions}
    return conditions, cond_map


# ──────────────────────────────────────────────────────────────────────────────
# VOLCANO
# ──────────────────────────────────────────────────────────────────────────────

# ──────────────────────────────────────────────────────────────────────────────
# PROTEOME_DATA — structure unifiée remplaçant VOLCANO + SCATTER_DATA + MA_DATA
# ──────────────────────────────────────────────────────────────────────────────

def _round_or_none(v, nd=3):
    v = float(v) if v is not None else float('nan')
    return round(v, nd) if np.isfinite(v) else None


def _condition_means(df_comp, cond, cols, imp, cond_map):
    """Moyenne log2 par protéine pour une condition : matrice des tests (Log2_Impute)
    si fournie, sinon intensités du classeur SANS compter les manquants comme 0."""
    if imp is not None and cond and 'Protein.Group' in df_comp.columns:
        icols = [c for c in find_cond_cols(cond, cond_map) if c in imp.columns]
        if icols:
            m = imp[icols].mean(axis=1, skipna=True)
            return pd.Series(m.reindex(df_comp['Protein.Group'].astype(str)).values,
                             index=df_comp.index)
    if not cols:
        return pd.Series([np.nan] * len(df_comp), index=df_comp.index)
    return df_comp[cols].mean(axis=1, skipna=True)


def build_proteome_data(df_comp, contrasts, cond_map, imp=None):
    """Structure unifiée par contraste : un seul point par protéine contenant
    tous les champs nécessaires aux volcanos, scatter et MA plots.
    Champs : name, g (gène), desc, d (LFC), p, padj, r, pi, s, x (moy condA), y (moy condB)
    Champs dérivés calculés en JS : lp=-log10(p), a=(x+y)/2
    """
    result = {}
    for c in contrasts:
        parts = c.split('_vs_')
        # Utiliser find_cond_cols pour gérer les différences . vs _ dans les noms
        cols_a = [col for col in find_cond_cols(parts[0], cond_map) if col in df_comp.columns]
        cols_b = [col for col in find_cond_cols(parts[1] if len(parts) > 1 else '', cond_map) if col in df_comp.columns]

        pcol  = c + '_p.val'
        dcol  = c + '_diff'
        pacol = c + '_p.adj'
        rcol  = 'Robustness_Score_' + c
        picol = 'Pi_Score_' + c
        scol  = c + SIG_SUFFIX if c + SIG_SUFFIX in df_comp.columns else pcol

        if pcol not in df_comp.columns or dcol not in df_comp.columns:
            continue

        mean_a, mean_b = _condition_means(df_comp, parts[0], cols_a, imp, cond_map), \
            _condition_means(df_comp, parts[1] if len(parts) > 1 else '', cols_b, imp, cond_map)

        pts = []
        for _, row in df_comp.iterrows():
            pv = row.get(pcol)
            dv = row.get(dcol)
            if pd.isna(pv) or pd.isna(dv):
                continue
            pv = float(pv); dv = float(dv)
            padj = float(row[pacol]) if pacol in df_comp.columns and pd.notna(row.get(pacol)) else None
            r    = int(row[rcol])    if rcol  in df_comp.columns and pd.notna(row.get(rcol))  else 0
            pi   = float(row[picol]) if picol in df_comp.columns and pd.notna(row.get(picol)) else None
            ps   = float(row[scol]) if pd.notna(row.get(scol)) else 1.0
            s    = 'N'
            if ps < P_THRESH and dv >  LFC_THRESH: s = 'U'
            if ps < P_THRESH and dv < -LFC_THRESH: s = 'D'
            keep = s != 'N' or (pv < KEEP_P and abs(dv) > KEEP_LFC)
            xa = _round_or_none(mean_a[row.name])
            xb = _round_or_none(mean_b[row.name])
            pt = {
                'name': safe_str(row.get('name')),
                'g':    safe_str(row.get('Genes')),
                'desc': safe_str(row.get('First.Protein.Description'), 70),
                'd':    round(dv, 4),
                'p':    _sig4(pv),
                'padj': _sig4(padj) if padj is not None else None,
                'r':    r,
                'pi':   round(pi, 4) if pi is not None else None,
                'lp':   round(float(-np.log10(max(pv, 1e-300))), 4),
                's':    s,
                'x':    xa,
                'y':    xb,
            }
            pts.append((keep, pt))

        # Sous-échantillonner les NS pour alléger (les points du pré-filtre large
        # sont tous conservés : curseurs p.val / LFC du volcano)
        import random as _rnd
        _rnd.seed(SEED)
        sig = [p for k, p in pts if k]
        ns  = [p for k, p in pts if not k]
        ns_sampled = _rnd.sample(ns, min(NS_VOLCANO_MAX, len(ns)))
        result[c] = sig + ns_sampled

    return result

def build_volcano_index(df_comp, contrasts):
    """Index de recherche du volcano : TOUTES les protéines, tous les contrastes.

    `build_proteome_data` sous-échantillonne les non significatifs à
    NS_VOLCANO_MAX par contraste — sans quoi le nuage fige le navigateur. Une
    protéine NS a donc environ 1200 chances sur N d'être dans le fichier, et la
    recherche par nom de gène ne la trouve pas : elle n'y est tout simplement
    pas. C'est ce que signale la mention « NS subsampled » sous le graphique.

    Cet index répare la recherche sans alourdir le dessin. Structure normalisée,
    parce que nom et gène ne dépendent pas du contraste et qu'il serait absurde
    de les répéter dix fois :

        {"prot": [[nom, gène], ...],              # table partagée
         "xy":   {contraste: [d0, lp0, d1, lp1, ...]}}   # aligné sur `prot`

    Coût : environ 25 octets par protéine pour la table, plus 12 par protéine et
    par contraste pour les coordonnées. Sur 13 000 protéines et 10 contrastes,
    de l'ordre de 1,9 Mo — à comparer aux ~26 Mo qu'aurait coûtés la suppression
    pure et simple du sous-échantillonnage, chaque point portant alors sa
    description et ses neuf autres champs.
    """
    names = df_comp['name'].astype(str).tolist() if 'name' in df_comp.columns else []
    if not names:
        return {"prot": [], "xy": {}}
    genes = (df_comp['Genes'].fillna('').astype(str).tolist()
             if 'Genes' in df_comp.columns else [''] * len(names))
    prot = [[n, g] for n, g in zip(names, genes)]

    xy = {}
    for c in contrasts:
        pcol = c + '_p.val'
        dcol = c + '_diff'
        if dcol not in df_comp.columns or pcol not in df_comp.columns:
            continue
        dv = pd.to_numeric(df_comp[dcol], errors='coerce')
        pv = pd.to_numeric(df_comp[pcol], errors='coerce')
        lp = -np.log10(pv.clip(lower=1e-300))
        flat = []
        for d_, l_ in zip(dv.tolist(), lp.tolist()):
            flat.append(None if d_ != d_ else round(float(d_), 3))
            flat.append(None if l_ != l_ else round(float(l_), 2))
        xy[c] = flat
    return {"prot": prot, "xy": xy}


# ──────────────────────────────────────────────────────────────────────────────
# PCA — score plot + loading plot (PCA de Deimos : onglets PCA_Scores / PCA_Loadings)
# ──────────────────────────────────────────────────────────────────────────────
PCA_LOAD_GREY_MAX = 3000      # protéines grises (non significatives) dessinées, au plus

def build_pca_loadings(stats_path, max_grey=PCA_LOAD_GREY_MAX):
    """Données du loading plot interactif : la PCA calculée par Deimos (mêmes axes et
    mêmes signes que la figure plot_pca_loadings de l'Excel), relue dans les onglets
    PCA_Scores et PCA_Loadings. None si l'un manque (classeur antérieur)."""
    try:
        xl = pd.ExcelFile(stats_path)
        if "PCA_Scores" not in xl.sheet_names or "PCA_Loadings" not in xl.sheet_names:
            return None
        sc = pd.read_excel(xl, "PCA_Scores")
        ld = pd.read_excel(xl, "PCA_Loadings")
    except Exception:
        return None
    if not {"PC1", "PC2", "condition"} <= set(sc.columns) or \
            not {"PC1_loading", "PC2_loading"} <= set(ld.columns):
        return None
    var = [round(float(sc[f"PC{k}_var_pct"].iloc[0]), 1) if f"PC{k}_var_pct" in sc.columns
           else None for k in (1, 2)]
    scores = [{"s": safe_str(r["label"]) if "label" in sc.columns else "", "c": safe_str(r["condition"]),
               "x": round(float(r["PC1"]), 3), "y": round(float(r["PC2"]), 3)}
              for _, r in sc.iterrows()]
    grey_labels = {"Not significant (ANOVA)", "No change (volcano rule)"}
    grp = ld["group"].astype(str) if "group" in ld.columns else pd.Series("", index=ld.index)
    grey = grp.isin(grey_labels)
    drv = ld["driver"].fillna("").astype(str) if "driver" in ld.columns else pd.Series("", index=ld.index)
    gidx = ld.index[grey & (drv == "")]
    step = max(1, int(np.ceil(len(gidx) / max_grey))) if max_grey else 1
    keep = (~grey) | (drv != "") | ld.index.isin(gidx[::step])
    gene = ld["Genes"] if "Genes" in ld.columns else ld["name"]
    desc = ld["Description"] if "Description" in ld.columns else pd.Series("", index=ld.index)
    prots = []
    for i in ld.index[keep]:
        prots.append({"n": safe_str(ld.at[i, "name"]), "g": safe_str(gene.at[i]),
                      "d": safe_str(desc.at[i], 80),
                      "x": round(float(ld.at[i, "PC1_loading"]), 5),
                      "y": round(float(ld.at[i, "PC2_loading"]), 5),
                      "grp": "" if grey.at[i] else safe_str(grp.at[i]), "drv": safe_str(drv.at[i])})
    drivers = {}
    for i in ld.index[drv != ""]:
        for tag in str(drv.at[i]).split(";"):
            tag = tag.strip()
            if "#" not in tag:
                continue
            d, r = tag.split("#", 1)
            drivers.setdefault(d.strip(), []).append((int(r), safe_str(ld.at[i, "name"])))
    sides = {}
    conds = list(dict.fromkeys(sc["condition"].astype(str)))
    for k, pc in ((1, "PC1"), (2, "PC2")):
        m = sc.groupby(sc["condition"].astype(str))[f"PC{k}"].mean().reindex(conds)
        for sign, sgn in (("+", 1), ("-", -1)):
            sides[f"{pc}{sign}"] = [c for c in (m * sgn).sort_values(ascending=False).index[:2]
                                    if sgn * m[c] > 0]
    return {"var": var, "scores": scores, "proteins": prots,
            "drivers": {d: [n for _, n in sorted(v)] for d, v in drivers.items()},
            "sides": sides,
            "grey_label": next((g for g in grey_labels if (grp == g).any()), "Not significant"),
            "n_grey": int(grey.sum()), "n_grey_shown": int((grey & keep).sum())}


def build_volcano_bh(df_comp, contrasts):
    """Ligne de seuil du volcano en mode p.adj, sur l'axe -log10(p brute) : pour chaque
    seuil t de BH_GRID, p brute équivalente (entre la plus grande p brute à p.adj <= t
    et la plus petite au-dessus ; BH est monotone en p), None si aucune protéine.
    Calculé sur TOUTES les protéines (les points embarqués sont sous-échantillonnés)."""
    out = {}
    for c in contrasts:
        pcol, pacol = c + '_p.val', c + '_p.adj'
        if pcol not in df_comp.columns or pacol not in df_comp.columns:
            continue
        p = pd.to_numeric(df_comp[pcol], errors='coerce').to_numpy(float)
        q = pd.to_numeric(df_comp[pacol], errors='coerce').to_numpy(float)
        ok = np.isfinite(p) & np.isfinite(q)
        p, q = p[ok], q[ok]
        cuts = []
        for t in BH_GRID:
            passed = q <= t
            if not passed.any():
                cuts.append(None)
                continue
            hi = float(p[passed].max())
            above = p[~passed & (p > hi)]
            cut = float(np.sqrt(hi * above.min())) if above.size else hi
            cuts.append(float('%.4g' % max(cut, 1e-300)))
        out[c] = cuts
    return out


def build_volcano(df_comp, contrasts):
    volcano = {}
    for c in contrasts:
        cols = ['name', 'Genes', 'First.Protein.Description',
                c + '_diff', c + '_p.val', c + '_p.adj',
                'Robustness_Score_' + c, 'Pi_Score_' + c]
        cols = [col for col in cols if col in df_comp.columns]
        sub = df_comp[cols].copy()
        ren = {c + '_diff': 'd', c + '_p.val': 'p', c + '_p.adj': 'padj',
               'Robustness_Score_' + c: 'r', 'Pi_Score_' + c: 'pi',
               'First.Protein.Description': 'desc'}
        sub = sub.rename(columns=ren)
        sub = sub.dropna(subset=['p', 'd'])
        for need, default in (('padj', np.nan), ('r', 0), ('pi', np.nan), ('desc', '')):
            if need not in sub.columns:
                sub[need] = default
        sub['lp'] = np.round(-np.log10(sub['p'].clip(lower=1e-300)), 4)
        sub['d'] = sub['d'].round(4)
        sub['p'] = sub['p'].map(lambda v: _sig4(v) if pd.notna(v) else v)
        sub['padj'] = sub['padj'].map(lambda v: _sig4(v) if pd.notna(v) else v)
        sub['pi'] = sub['pi'].round(4)
        sub['r'] = sub['r'].fillna(0).round().astype(int)
        sub['desc'] = sub['desc'].fillna('').astype(str).str.slice(0, 70)
        sub['s'] = 'N'
        ps = sub['padj'] if SIG_SUFFIX == '_p.adj' else sub['p']
        sub.loc[(ps < P_THRESH) & (sub['d'] > LFC_THRESH), 's'] = 'U'
        sub.loc[(ps < P_THRESH) & (sub['d'] < -LFC_THRESH), 's'] = 'D'
        sig = sub[sub['s'] != 'N']
        ns_all = sub[sub['s'] == 'N']
        ns = ns_all.sample(min(NS_VOLCANO_MAX, len(ns_all)), random_state=SEED) \
            if len(ns_all) else ns_all
        out = pd.concat([sig, ns])[
            ['name', 'Genes', 'desc', 'd', 'p', 'padj', 'r', 'pi', 'lp', 's']
        ].where(pd.notna, None)
        volcano[c] = json.loads(out.to_json(orient='records'))
    return volcano


def build_full_de(df_comp, contrasts):
    """Toutes les protéines, en colonnes compactes : sources des comptes, du tableau
    DEP, de la recherche et des exports (le nuage du volcano reste échantillonné).
    {'n': noms, 'g': gènes, 'desc': descriptions, 'c': {contraste: {d, p, q, pi, r}}}"""
    def col(name):
        return df_comp[name] if name in df_comp.columns else None

    def vals(series, fn):
        if series is None:
            return None
        return [fn(float(v)) if pd.notna(v) else None
                for v in pd.to_numeric(series, errors='coerce')]
    out = {'n': [safe_str(v) for v in df_comp.get('name', pd.Series([''] * len(df_comp)))],
           'g': [safe_str(v) for v in df_comp.get('Genes', pd.Series([''] * len(df_comp)))],
           'desc': [safe_str(v, 70) for v in df_comp.get('First.Protein.Description',
                                                       pd.Series([''] * len(df_comp)))],
           'c': {}}
    for c in contrasts:
        d, p = col(c + '_diff'), col(c + '_p.val')
        if d is None or p is None:
            continue
        out['c'][c] = {'d': vals(d, lambda v: round(v, 4)), 'p': vals(p, _sig4),
                       'q': vals(col(c + '_p.adj'), _sig4),
                       'pi': vals(col('Pi_Score_' + c), lambda v: round(v, 4)),
                       'r': vals(col('Robustness_Score_' + c), lambda v: int(round(v)))}
    return out


def build_scatter_r(df_comp, contrasts, cond_map, imp=None):
    """r de Pearson des scatters, sur TOUTES les protéines (les points embarqués sont
    enrichis en protéines différentielles, ce qui faussait r)."""
    out = {}
    for c in contrasts:
        parts = c.split('_vs_')
        if len(parts) != 2:
            continue
        ca = [x for x in find_cond_cols(parts[0], cond_map) if x in df_comp.columns]
        cb = [x for x in find_cond_cols(parts[1], cond_map) if x in df_comp.columns]
        a = _condition_means(df_comp, parts[0], ca, imp, cond_map)
        b = _condition_means(df_comp, parts[1], cb, imp, cond_map)
        ok = np.isfinite(a.values) & np.isfinite(b.values)
        if ok.sum() > 2:
            out[c] = round(float(np.corrcoef(a.values[ok], b.values[ok])[0, 1]), 4)
    return out


# ──────────────────────────────────────────────────────────────────────────────
# STATS
# ──────────────────────────────────────────────────────────────────────────────
def build_stats(df_comp, df_anova, contrasts):
    sig_anova = int((df_anova.get('significant') == True).sum()) if 'significant' in df_anova else 0
    clusters = {}
    if 'Cluster_ID' in df_anova.columns:
        clusters = {str(k): int(v)
                    for k, v in df_anova['Cluster_ID'].value_counts().dropna().items()}
    summary = {}
    dep_union = set()  # protéines DEP dans au moins un contraste
    for c in contrasts:
        pcol, dcol = c + SIG_SUFFIX, c + '_diff'
        if pcol not in df_comp.columns:
            pcol = c + '_p.val'
        if pcol in df_comp.columns and dcol in df_comp.columns:
            up_mask = (df_comp[pcol] < P_THRESH) & (df_comp[dcol] > LFC_THRESH)
            dn_mask = (df_comp[pcol] < P_THRESH) & (df_comp[dcol] < -LFC_THRESH)
            up = int(up_mask.sum())
            dn = int(dn_mask.sum())
            summary[c] = {'up': up, 'down': dn}
            # Protéines significatives (up ou down) pour ce contraste
            sig_idx = df_comp.index[up_mask | dn_mask]
            dep_union.update(sig_idx)
    total_dep = len(dep_union)
    return {
        'total_proteins': int(len(df_comp)),
        'sig_anova': sig_anova,
        'total_dep': total_dep,
        'clusters': clusters,
        'contrasts_summary': summary,
    }


# ──────────────────────────────────────────────────────────────────────────────
# HEATMAP (protéines ANOVA significatives, z-scores groupés)
# ──────────────────────────────────────────────────────────────────────────────
def build_heatmap(df_z, df_anova, sample_cols):
    # Cas 2 conditions : df_z peut être vide ou sans colonnes d'échantillons
    if df_z.empty or not any(c in df_z.columns for c in sample_cols):
        return []
    df_anova = df_anova.copy()
    if 'qvalue' not in df_anova.columns and 'p.adj' in df_anova.columns:
        df_anova['qvalue'] = df_anova['p.adj']     # Deimos : p.adj de l'ANOVA (BH)
    # Genes : étiquette des lignes (Zscore_Heatmap ne porte que Protein.Group).
    keep = [c for c in ['Protein.Group', 'Cluster_ID', 'qvalue', 'significant', 'Genes']
            if c in df_anova.columns and (c == 'Protein.Group' or c not in df_z.columns)]
    df_z_m = df_z.merge(df_anova[keep], on='Protein.Group', how='left') \
        if 'Protein.Group' in df_z.columns and 'Protein.Group' in keep else df_z.copy()
    if 'significant' in df_z_m.columns:
        df_z_m = df_z_m[df_z_m['significant'] == True]
    sort_cols = [c for c in ['Cluster_ID', 'qvalue'] if c in df_z_m.columns]
    if sort_cols:
        df_z_m = df_z_m.sort_values(sort_cols)

    rows = []
    for _, row in df_z_m.iterrows():
        # Ignorer les lignes dont les colonnes sample ne sont pas numériques
        try:
            vals = [round(float(row[c]), 3) if c in row.index and pd.notna(row[c]) else 0.0
                    for c in sample_cols]
        except (ValueError, TypeError):
            continue
        gene = row['Genes'] if 'Genes' in row and pd.notna(row['Genes']) else row.get('Protein.Group')
        rows.append({
            'g': safe_str(gene),
            'cl': safe_str(row.get('Cluster_ID')) or 'NA',
            'q': round(float(row['qvalue']), 5) if pd.notna(row.get('qvalue')) else 1.0,
            'pg': safe_str(row.get('Protein.Group')),
            'v': vals,
        })
    return rows


# ──────────────────────────────────────────────────────────────────────────────
# TOP 20 Pi
# ──────────────────────────────────────────────────────────────────────────────
def build_top20_pi(df_comp, contrasts):
    all_pi = {}
    for c in contrasts:
        pi_col = 'Pi_Score_' + c
        if pi_col not in df_comp.columns:
            continue
        cols = [col for col in ['name', 'Genes', 'First.Protein.Description', pi_col]
                if col in df_comp.columns]
        for _, row in df_comp[cols].dropna(subset=[pi_col]).iterrows():
            k = row.get('name')
            pi = float(row[pi_col])
            if k not in all_pi or all_pi[k]['pi'] < pi:
                all_pi[k] = {
                    'name': safe_str(k),
                    'gene': safe_str(row.get('Genes')),
                    'desc': safe_str(row.get('First.Protein.Description'), 70),
                    'pi': pi,            # non arrondi (conforme à l'exemple)
                }
    return sorted(all_pi.values(), key=lambda x: x['pi'], reverse=True)[:20]


# ──────────────────────────────────────────────────────────────────────────────
# INTERSECTIONS + UPSET
# ──────────────────────────────────────────────────────────────────────────────
def short_label(part):
    """Label court d'une condition, SANS contexte (rétrocompat / fallback).
    Conserve le mapping historique Monoculture/Polyculture, mais ne tronque plus
    aveuglément au début (source du bug X180/X180 sur préfixes communs) : on
    privilégie la fin distinctive si le nom est long.
    """
    s = part.replace('Polyculture_', 'P').replace('Polyculture.', 'P').replace('Monoculture', 'M')
    s = ''.join(s.split('_'))
    if len(s) <= 6:
        return s
    return s[-6:]   # garde la fin (souvent distinctive) plutôt que le début


def _strip_common_affix(conditions):
    """À partir de la liste complète des conditions, retire le préfixe ET le
    suffixe communs à TOUTES, pour ne garder que la partie discriminante.

    Ex: ['18-009IG01Ctrl','18-009IG01di6h','18-009IG01di24h']
        -> {'18-009IG01Ctrl':'Ctrl', '18-009IG01di6h':'di6h', '18-009IG01di24h':'di24h'}

    Garanties :
    - jamais de label vide (repli sur le nom complet tronqué)
    - unicité des labels (suffixe numérique #i ajouté en cas de collision)
    """
    conds = list(dict.fromkeys(conditions))  # uniques, ordre conservé
    if len(conds) <= 1:
        return {c: (c[:10] if len(c) > 10 else c) for c in conds}

    # Préfixe commun (sur caractères)
    pre = os.path.commonprefix(conds)
    # Suffixe commun (via reverse)
    suf = os.path.commonprefix([c[::-1] for c in conds])[::-1]

    # On ne coupe le préfixe/suffixe que s'il reste quelque chose de non vide
    # pour TOUTES les conditions (sinon on annulerait la coupe).
    def _trim(c):
        core = c
        if pre and core.startswith(pre):
            core = core[len(pre):]
        if suf and core.endswith(suf) and len(core) > len(suf):
            core = core[:len(core) - len(suf)]
        core = core.strip(' _-.')
        return core if core else c   # jamais vide

    trimmed = {c: _trim(c) for c in conds}

    # Si la coupe a rendu des labels vides ou tous identiques, on annule la coupe
    vals = list(trimmed.values())
    if any(not v for v in vals) or len(set(vals)) < len(vals):
        # Tentative : ne couper que le préfixe (garder le suffixe distinctif)
        def _trim_pre_only(c):
            core = c[len(pre):] if (pre and c.startswith(pre)) else c
            core = core.strip(' _-.')
            return core if core else c
        trimmed2 = {c: _trim_pre_only(c) for c in conds}
        if len(set(trimmed2.values())) == len(trimmed2):
            trimmed = trimmed2

    # Raccourcir les labels trop longs (garde le début de la partie distinctive)
    out = {}
    seen = {}
    for c, lbl in trimmed.items():
        s = lbl if len(lbl) <= 8 else lbl[:8]
        # Garantir l'unicité
        if s in seen.values():
            i = 2
            while f"{s[:6]}#{i}" in seen.values():
                i += 1
            s = f"{s[:6]}#{i}"
        seen[c] = s
        out[c] = s
    return out


def build_intersections(df_inter, contrasts):
    inter_rows = []
    if df_inter.empty:
        return inter_rows, {'sets': [], 'full_labels': {}, 'set_sizes': {}, 'intersections': []}

    # Table INTERSECTIONS (renommage contrastes -> c1..cN)
    cmap = {c: 'c%d' % (i + 1) for i, c in enumerate(contrasts)}
    for _, row in df_inter.iterrows():
        rec = {
            'pg': safe_str(row.get('Protein.Group')),
            'g': safe_str(row.get('Genes')),
            'desc': safe_str(row.get('First.Protein.Description'), 70),
            'nb': int(row['Nb_Conditions']) if pd.notna(row.get('Nb_Conditions')) else 0,
        }
        for c in contrasts:
            v = row.get(c)
            rec[cmap[c]] = 'X' if (isinstance(v, str) and v.strip() == 'X') else ''
        inter_rows.append(rec)

    # UPSET : labels courts par contraste
    # On collecte d'abord TOUTES les conditions (les 2 côtés de chaque contraste)
    # pour retirer le préfixe/suffixe commun à l'ensemble (évite le bug X180/X180
    # quand les conditions partagent un long préfixe de code projet/date/lignée).
    all_conds = []
    for c in contrasts:
        parts = c.split('_vs_')
        all_conds.extend(parts)
    cond_label = _strip_common_affix(all_conds)

    contrast_short = {}
    for c in contrasts:
        parts = c.split('_vs_')
        a = cond_label.get(parts[0], short_label(parts[0])) if len(parts) > 0 else c[:3]
        b = cond_label.get(parts[1], short_label(parts[1])) if len(parts) > 1 else ''
        contrast_short[c] = (a + '/' + b) if b else a

    sets = list(contrast_short.values())
    full_labels = {v: k for k, v in contrast_short.items()}
    set_sizes = {contrast_short[c]: int((df_inter[c] == 'X').sum())
                 for c in contrasts if c in df_inter.columns}

    # Signatures binaires exactes
    present = [c for c in contrasts if c in df_inter.columns]
    bin_df = pd.DataFrame({c: (df_inter[c] == 'X').astype(int) for c in present})
    bin_df['sig'] = bin_df[present].apply(tuple, axis=1)
    counts = bin_df.groupby('sig').size().reset_index(name='count') \
        .sort_values('count', ascending=False)

    intersections = []
    for _, row in counts.iterrows():
        active = [contrast_short[present[i]] for i, v in enumerate(row['sig']) if v == 1]
        if active:
            intersections.append({'sets': active, 'count': int(row['count'])})

    upset = {
        'sets': sets, 'full_labels': full_labels,
        'set_sizes': set_sizes, 'intersections': intersections[:30],
    }
    return inter_rows, upset


# ──────────────────────────────────────────────────────────────────────────────
# PCA (projection de visualisation — colonnes d'intensité log2 LFQ, toutes protéines)
# ──────────────────────────────────────────────────────────────────────────────
def build_pca(df_comp, sample_cols, cond_map_inv, stats_path=None, imp=None):
    """Panneau PCA de la page QC. 1) La PCA de Deimos (onglet PCA_Scores : mêmes axes
    que la figure de l'Excel et que le score plot plus bas) ; 2) repli : SVD de la
    matrice des tests (Log2_Impute), sinon des intensités en ne gardant que les
    protéines sans valeur manquante (les manquants ne sont plus mis à 0)."""
    if stats_path:
        try:
            sc = pd.read_excel(stats_path, sheet_name='PCA_Scores')
        except Exception:
            sc = None
        if sc is not None and {'label', 'PC1', 'PC2'} <= set(sc.columns):
            inv = {v: k for k, v in SAMPLE_LABELS.items()}       # libellé -> Cond_Rep
            pts = []
            for _, r in sc.iterrows():
                lab = str(r['label'])
                samp = inv.get(lab, lab)
                pts.append({
                    'sample': samp, 'label': lab,
                    'cond': cond_map_inv.get(samp, str(r.get('condition', samp))),
                    'pc1': round(float(r['PC1']), 3), 'pc2': round(float(r['PC2']), 3),
                    'pc3': round(float(r['PC3']), 3) if 'PC3' in sc.columns and pd.notna(r['PC3']) else 0.0,
                })
            var = [round(float(sc[f'PC{k}_var_pct'].iloc[0]), 2) if f'PC{k}_var_pct' in sc.columns
                   else 0.0 for k in (1, 2, 3)]
            return {'points': pts, 'var_exp': var, 'source': 'Deimos (PCA_Scores)'}
    if imp is not None:
        icols = [c for c in sample_cols if c in imp.columns]
        if len(icols) >= 2:
            mat = imp[icols].dropna().values.T
            return _svd_points(mat, icols, cond_map_inv, 'Log2_Impute')
    # Colonnes d'intensité présentes dans Comparaison (priorité aux noms SAMPLE_COLS)
    pca_cols = [c for c in sample_cols if c in df_comp.columns]
    if len(pca_cols) < 2:
        # repli : détection des colonnes d'intensité dans Comparaison
        stat_like = set()
        for col in df_comp.columns:
            for suf in ('_diff', '_p.val', '_p.adj', '_limma', '_imputed'):
                if str(col).endswith(suf):
                    stat_like.add(col)
            if str(col).startswith(('Robustness_Score_', 'Pi_Score_')):
                stat_like.add(col)
        pca_cols = [c for c in df_comp.columns if c not in NON_SAMPLE and c not in stat_like]
    if len(pca_cols) < 2:
        return {'points': [], 'var_exp': []}

    mat = df_comp[pca_cols].dropna().values.T           # samples × protéines complètes
    return _svd_points(mat, pca_cols, cond_map_inv, 'intensities (complete proteins)')


def _svd_points(mat, pca_cols, cond_map_inv, source):
    if mat.shape[1] < 2:
        return {'points': [], 'var_exp': [], 'source': source}
    mat_c = mat - mat.mean(axis=0)                       # centrage par protéine
    U, S, Vt = np.linalg.svd(mat_c, full_matrices=False)
    scores = U * S
    var_exp = (S ** 2 / np.sum(S ** 2) * 100).round(2)

    points = []
    for i, samp in enumerate(pca_cols):
        cond = cond_map_inv.get(samp, samp.rsplit('_', 1)[0])
        points.append({
            'sample': samp, 'cond': cond,
            'pc1': round(float(scores[i, 0]), 3),
            'pc2': round(float(scores[i, 1]), 3) if scores.shape[1] > 1 else 0.0,
            'pc3': round(float(scores[i, 2]), 3) if scores.shape[1] > 2 else 0.0,
        })
    return {'points': points, 'var_exp': var_exp[:3].tolist(), 'source': source}


# ──────────────────────────────────────────────────────────────────────────────
# SCATTER (intensités log2 LFQ moyennes par condition + r de Pearson)
# ──────────────────────────────────────────────────────────────────────────────
def build_scatter(df_comp, contrasts, cond_map):
    scatter = {}
    for c in contrasts:
        parts = c.split('_vs_')
        if len(parts) != 2:
            continue
        cols_a = [col for col in find_cond_cols(parts[0], cond_map) if col in df_comp.columns]
        cols_b = [col for col in find_cond_cols(parts[1], cond_map) if col in df_comp.columns]
        if not cols_a or not cols_b:
            continue
        mean_a = df_comp[cols_a].fillna(0).mean(axis=1)
        mean_b = df_comp[cols_b].fillna(0).mean(axis=1)
        pval = df_comp[c + '_p.val'].fillna(1) if c + '_p.val' in df_comp.columns else pd.Series([1.0] * len(df_comp))
        diff = df_comp[c + '_diff'].fillna(0) if c + '_diff' in df_comp.columns else pd.Series([0.0] * len(df_comp))
        padj = df_comp[c + '_p.adj'] if c + '_p.adj' in df_comp.columns else pd.Series([np.nan] * len(df_comp))

        status = pd.Series(['N'] * len(df_comp), index=df_comp.index)
        status[(pval < P_THRESH) & (diff > LFC_THRESH)] = 'U'
        status[(pval < P_THRESH) & (diff < -LFC_THRESH)] = 'D'

        df_sc = pd.DataFrame({
            'x': mean_a.round(3), 'y': mean_b.round(3), 's': status,
            'g': df_comp['Genes'].fillna('') if 'Genes' in df_comp else '',
            'n': df_comp['name'] if 'name' in df_comp else '',
            'd': (df_comp['First.Protein.Description'].fillna('').astype(str).str.slice(0, 70)
                  if 'First.Protein.Description' in df_comp else ''),
            'lfc': diff.round(3), 'pv': pval.round(6), 'pa': padj.round(6),
        })
        # r de Pearson sur les intensités positives
        mask = (mean_a > 0) & (mean_b > 0)
        r = float(np.corrcoef(mean_a[mask], mean_b[mask])[0, 1]) if mask.sum() > 1 else 0.0

        sig = df_sc[df_sc['s'] != 'N']
        ns_all = df_sc[df_sc['s'] == 'N']
        ns = ns_all.sample(min(NS_SCATTER_MAX, len(ns_all)), random_state=SEED) if len(ns_all) else ns_all
        pts = pd.concat([sig, ns]).where(pd.notna, None)
        scatter[c] = {
            'pts': json.loads(pts.to_json(orient='records')),
            'r': round(r, 4),
            'label_a': parts[0].replace('_', ' '),
            'label_b': parts[1].replace('_', ' '),
        }
    return scatter


# ──────────────────────────────────────────────────────────────────────────────
# GO — données, images, chord
# ──────────────────────────────────────────────────────────────────────────────
def map_go_sheet(sheet, contrasts):
    """Apparie une sheet GO_* au contraste correspondant.

    Les onglets sont nommés 'GO_<contrast>' avec '_vs_' -> 'v' et tronqués à 31
    caractères (limite Excel). L'ancienne version comparait des caractères triés
    (similarité floue), ce qui échoue dès que les contrastes partagent un long
    préfixe commun : plusieurs onglets se mappaient au même contraste et un
    contraste restait orphelin (colonne vide dans la heatmap).

    Nouvelle stratégie : on encode chaque contraste comme le pipeline encode le
    nom d'onglet (remplacement '_vs_' -> 'v', suppression de '_', troncature à
    28 caractères = 31 - len('GO_')), puis on cherche une correspondance EXACTE
    sur ce préfixe. Repli sur la plus longue sous-chaîne commune seulement si
    aucune correspondance exacte n'est trouvée.
    """
    # 0) Le _manifest de Deimos fait foi (le nom tronqué peut coller à un autre
    #    contraste : GO_KOvWT -> KO_vs_WT_stress au lieu de KO_vs_WT).
    if _GO_MANIFEST.get(sheet) in contrasts:
        return _GO_MANIFEST[sheet]
    s = sheet[3:] if sheet.startswith('GO_') else sheet  # retire 'GO_'

    # Les noms d'onglets sont désormais construits à partir des conditions
    # STRIPPÉES de leur préfixe/suffixe commun (cf. _make_go_sheet_names dans
    # go_enrichment.py). On reproduit ici le même stripping pour matcher.
    all_conds = []
    for c in contrasts:
        all_conds.extend(c.split('_vs_'))
    cond_label = _strip_common_affix(all_conds)

    def _encode_stripped(contrast):
        parts = contrast.split('_vs_')
        a = cond_label.get(parts[0], parts[0])[:12] if parts else contrast[:12]
        b = cond_label.get(parts[1], parts[1])[:12] if len(parts) > 1 else ""
        return f"{a}v{b}" if b else a

    def _encode_legacy(contrast):
        # ancien schéma (conditions complètes) — rétrocompat fichiers anciens
        return contrast.replace('_vs_', 'v').replace('_', '')

    # 1) Correspondance exacte sur le schéma strippé (nominal)
    for c in contrasts:
        enc = _encode_stripped(c)
        if enc[:len(s)] == s or enc == s:
            return c

    # 2) Correspondance exacte sur l'ancien schéma (anciens classeurs)
    for c in contrasts:
        for enc in (_encode_legacy(c),
                    c.replace('_vs_', 'v')):   # ancien format gardant les '_'
            if enc[:len(s)] == s or enc == s:
                return c

    # 3) Repli : meilleur préfixe commun (strippé), avec seuil de fiabilité
    def _lcp(a, b):
        n = 0
        for x, y in zip(a, b):
            if x == y:
                n += 1
            else:
                break
        return n
    best, best_len = None, -1
    for c in contrasts:
        n = max(_lcp(_encode_stripped(c), s), _lcp(_encode_legacy(c), s))
        if n > best_len:
            best_len, best = n, c
    return best if best_len >= max(3, len(s) // 2) else None


def read_go_table(path, sheet):
    """Lit une sheet GO_* : la table R commence colonne 21 -> on retire les colonnes vides."""
    df = pd.read_excel(path, sheet_name=sheet)
    df = df[[c for c in df.columns if not str(c).startswith('Unnamed')]]
    if 'term_name' in df.columns:
        df = df.dropna(subset=['term_name'])
    return df


def build_go(path, contrasts, df_comp):
    go_data, chord_data = {}, {}
    if not path:
        return go_data, chord_data
    xl = pd.ExcelFile(path)
    go_sheets = [s for s in xl.sheet_names if s.startswith('GO_') or s.lower().startswith('go')]
    # mapping sheet -> contraste
    sheet_map = {s: map_go_sheet(s, contrasts) for s in go_sheets}

    # lookup accession -> (gene, lfc par contraste) pour chord
    name_to_gene = {}
    if 'name' in df_comp.columns:
        gcol = df_comp['Genes'] if 'Genes' in df_comp else pd.Series([''] * len(df_comp))
        name_to_gene = dict(zip(df_comp['name'].astype(str), gcol.fillna('').astype(str)))

    for sheet in go_sheets:
        c = sheet_map.get(sheet)
        if not c:
            continue
        df = read_go_table(path, sheet)
        keep = [k for k in ['source', 'term_name', 'term_id', 'p_value',
                            'intersection_size', 'query_size', 'z_score', 'gene_ratio']
                if k in df.columns]
        recs = []
        for _, r in df[keep].iterrows():
            rec = {
                'source': safe_str(r.get('source')),
                'term_name': safe_str(r.get('term_name')),
                'term_id': safe_str(r.get('term_id')),
                'p_value': _sig4(float(r['p_value'])) if pd.notna(r.get('p_value')) else None,
                'intersection_size': int(r['intersection_size']) if pd.notna(r.get('intersection_size')) else 0,
                'query_size': int(r['query_size']) if pd.notna(r.get('query_size')) else 0,
                'z_score': round(float(r['z_score']), 5) if pd.notna(r.get('z_score')) else 0.0,
                'gene_ratio': round(float(r['gene_ratio']), 5) if pd.notna(r.get('gene_ratio')) else 0.0,
            }
            recs.append(rec)
        go_data[c] = recs

        # CHORD : top termes GO:BP avec colonne intersection (accessions) -> LFC
        if 'intersection' in df.columns:
            diff_col = c + '_diff'
            lfc_lookup = {}
            if diff_col in df_comp.columns and 'name' in df_comp.columns:
                lfc_lookup = dict(zip(df_comp['name'].astype(str),
                                      df_comp[diff_col]))
            bp = df[df['source'] == 'GO:BP'] if 'source' in df.columns else df
            bp = bp.dropna(subset=['intersection'])
            if 'p_value' in bp.columns:
                bp = bp.sort_values('p_value').head(10)
            else:
                bp = bp.head(10)
            chord_terms = []
            for _, r in bp.iterrows():
                accs = [a.strip() for a in str(r['intersection']).split(',') if a.strip()]
                genes = {}
                for a in accs:
                    lfc = lfc_lookup.get(a)
                    if lfc is None or pd.isna(lfc):
                        continue
                    label = name_to_gene.get(a) or a
                    genes[label] = round(float(lfc), 3)
                if genes:
                    chord_terms.append({
                        'term': safe_str(r.get('term_name')),
                        'p': _sig4(float(r['p_value'])) if pd.notna(r.get('p_value')) else None,
                        'z': round(float(r['z_score']), 3) if pd.notna(r.get('z_score')) else 0.0,
                        'genes': genes,
                    })
            if chord_terms:
                chord_data[c] = chord_terms
    return go_data, chord_data



# ──────────────────────────────────────────────────────────────────────────────
# GO BUBBLE PLOT — données structurées pour bubble plot + table interactive
# ──────────────────────────────────────────────────────────────────────────────


# ──────────────────────────────────────────────────────────────────────────────
# CORRÉLATION MODULE-TRAIT WGCNA
# ──────────────────────────────────────────────────────────────────────────────

def build_module_trait(wgcna_path, df_comp, sample_cols, cond_map):
    """Calcule la matrice de corrélation Pearson eigengène × condition.

    Eigengène = moyenne des z-scores par réplique pour chaque module.
    Retourne : {module: {corr: {cond: r}, pval: {cond: p}, n: int}}
    """
    if not wgcna_path or not os.path.isfile(wgcna_path):
        return {}
    try:
        from scipy import stats as _stats
    except ImportError:
        print("  [warn] build_module_trait : scipy manquant.")
        return {}
    try:
        df_wgcna = pd.read_excel(wgcna_path)
        df_wgcna = df_wgcna[df_wgcna['Module_Color'].str.lower() != 'grey'].copy()
    except Exception as e:
        print(f"  [warn] build_module_trait : {e}")
        return {}

    # Même clé que Deimos (unique_protein_ids) : 'name' s'il est unique, sinon le
    # Protein.Group complet (groupes emboîtés de même 1re accession).
    comp = df_comp[['name'] + (['Protein.Group'] if 'Protein.Group' in df_comp.columns else [])
                   + [c for c in sample_cols if c in df_comp.columns]].copy()
    nm = comp['name'].astype(str)
    if 'Protein.Group' in comp.columns:
        nm = nm.where(~nm.duplicated(keep=False), comp['Protein.Group'].astype(str))
    comp = comp.drop(columns=[c for c in ('name', 'Protein.Group') if c in comp.columns])
    comp.insert(0, 'Gene_Name', nm.values)
    df_merged = df_wgcna.merge(comp, on='Gene_Name', how='inner')
    if df_merged.empty:
        return {}

    conditions = list(dict.fromkeys(cond_map.values()))
    modules    = sorted(df_merged['Module_Color'].unique())
    results    = {}

    for mod in modules:
        sub = df_merged[df_merged['Module_Color'] == mod][
            [c for c in sample_cols if c in df_merged.columns]
        ].fillna(0).values

        if len(sub) < 3:
            continue

        # Eigengène = moyenne des z-scores par protéine puis par réplique
        means = sub.mean(axis=1, keepdims=True)
        stds  = sub.std(axis=1,  keepdims=True) + 1e-8
        eigengene = ((sub - means) / stds).mean(axis=0)

        corrs, pvals = {}, {}
        for cond in conditions:
            trait = np.array(
                [1.0 if cond_map.get(c) == cond else 0.0
                 for c in sample_cols if c in df_merged.columns]
            )
            if trait.sum() == 0:
                continue
            r, p = _stats.pearsonr(eigengene, trait)
            corrs[cond] = round(float(r), 4)
            pvals[cond] = round(float(p), 5)

        results[str(mod)] = {'corr': corrs, 'pval': pvals, 'n': int(len(sub))}

    print(f"  build_module_trait : {len(results)} modules × {len(conditions)} conditions.")
    return results


# ──────────────────────────────────────────────────────────────────────────────
# WGCNA HUB MAP — lookup accession → {mod, hub} pour le volcano
# ──────────────────────────────────────────────────────────────────────────────
HUB_SCORE_THRESHOLD = 0.85  # Top ~15% des protéines par module

def build_wgcna_hub_map(wgcna_path, hub_threshold=HUB_SCORE_THRESHOLD):
    """Retourne un dict {accession: {mod, hub}} pour les hubs au-dessus du seuil."""
    if not wgcna_path or not os.path.isfile(wgcna_path):
        return {}
    try:
        df = pd.read_excel(wgcna_path)
        df = df[df['Module_Color'].str.lower() != 'grey']
        df = df[df['HubScore'] >= hub_threshold]
        hub_map = {}
        for _, r in df.iterrows():
            acc = safe_str(r['Gene_Name'])
            if acc:
                hub_map[acc] = {
                    'mod': safe_str(r['Module_Color']),
                    'hub': round(float(r['HubScore']), 4),
                }
        print(f"  build_wgcna_hub_map : {len(hub_map)} hubs (seuil={hub_threshold}).")
        return hub_map
    except Exception as e:
        print(f"  [warn] build_wgcna_hub_map : {e}")
        return {}

def build_go_bubble(path, contrasts):
    """Lit toutes les sheets GO et retourne un dict prêt pour le bubble plot JS.
    Structure : {contraste: [{term_name, term_id, source, p_value, neg_log10_p,
                              z_score, gene_ratio, intersection_size, intersection}]}
    """
    if not path or not os.path.isfile(path):
        return {}
    try:
        xl = pd.ExcelFile(path)
    except Exception:
        return {}

    bubble = {}
    go_sheets = [s for s in xl.sheet_names if 'go' in s.lower() or s.startswith('GO_')]

    for sheet in go_sheets:
        c = map_go_sheet(sheet, contrasts)
        if not c:
            continue
        try:
            df = pd.read_excel(path, sheet_name=sheet)
            df = df[[col for col in df.columns if not str(col).startswith('Unnamed')]]
        except Exception:
            continue

        keep = ['term_name','term_id','source','p_value','z_score',
                'gene_ratio','intersection_size','intersection']
        keep = [k for k in keep if k in df.columns]
        df = df[keep].dropna(subset=['term_name','p_value'])

        recs = []
        for _, r in df.iterrows():
            p = float(r['p_value'])
            recs.append({
                'term':   safe_str(r.get('term_name'))[:80],
                'tid':    safe_str(r.get('term_id')),
                'src':    safe_str(r.get('source','?')),
                'p':      _sig4(p),
                'lp':     round(float(-np.log10(max(p, 1e-10))), 3),
                'z':      round(float(r.get('z_score', 0) or 0), 4),
                'gr':     round(float(r.get('gene_ratio', 0) or 0), 4),
                'is':     int(r.get('intersection_size', 0) or 0),
                'genes':  safe_str(r.get('intersection', ''))[:500],
            })
        if recs:
            bubble[c] = recs

    return bubble


def build_go_heatmap(path, contrasts):
    """Construit la matrice z_score termes × contrastes pour la heatmap GO.
    Structure : {
      terms   : [{tid, name, src, row: [z|null × n_contrasts]}],
      contrasts: [str],
      z_min, z_max
    }
    Termes triés par source (BP/MF/CC) puis par variance décroissante.
    """
    if not path or not os.path.isfile(path):
        return {'terms': [], 'contrasts': contrasts, 'labels': contrasts, 'z_min': -1, 'z_max': 1}
    try:
        xl = pd.ExcelFile(path)
    except Exception:
        return {'terms': [], 'contrasts': contrasts, 'labels': contrasts, 'z_min': -1, 'z_max': 1}

    go_sheets = [s for s in xl.sheet_names if 'go' in s.lower() or s.startswith('GO_')]
    term_dict = {}  # tid -> {name, src, data: {contrast: z}}

    for sheet in go_sheets:
        c = map_go_sheet(sheet, contrasts)
        if not c:
            continue
        try:
            df = pd.read_excel(path, sheet_name=sheet)
            df = df[[col for col in df.columns if not str(col).startswith('Unnamed')]]
        except Exception:
            continue
        if 'term_id' not in df.columns or 'z_score' not in df.columns:
            continue
        for _, r in df.dropna(subset=['term_id', 'z_score']).iterrows():
            tid = safe_str(r['term_id'])
            if tid not in term_dict:
                term_dict[tid] = {
                    'name': safe_str(r.get('term_name', tid))[:60],
                    'src':  safe_str(r.get('source', '?')),
                    'data': {}
                }
            term_dict[tid]['data'][c] = round(float(r['z_score']), 4)

    if not term_dict:
        return {'terms': [], 'contrasts': contrasts, 'labels': contrasts, 'z_min': -1, 'z_max': 1}

    # Trier : par variance inter-contrastes décroissante (les termes qui
    # DIFFÉRENCIENT le plus les contrastes sont les plus informatifs dans une
    # heatmap cross-contrastes), source en départage.
    src_order = {'GO:BP': 0, 'GO:MF': 1, 'GO:CC': 2, 'REAC': 3, 'KEGG': 4}

    def _variance(v):
        zvals = list(v['data'].values())
        return float(np.var(zvals)) if len(zvals) > 1 else 0.0

    def sort_key(item):
        tid, v = item
        return (-_variance(v), src_order.get(v['src'], 5))

    sorted_terms = sorted(term_dict.items(), key=sort_key)

    # PLAFOND : un canvas avec des milliers de lignes dépasse la limite de
    # hauteur des navigateurs (~32767px) et ne s'affiche PAS (silencieusement).
    # On garde au plus MAX_TERMS lignes, en réservant un quota par source pour
    # que REAC/KEGG ne soient pas noyés sous les GO:BP les plus nombreux.
    MAX_TERMS = 150
    if len(sorted_terms) > MAX_TERMS:
        from collections import defaultdict
        by_src = defaultdict(list)
        for it in sorted_terms:
            by_src[it[1]['src']].append(it)
        # Quota minimal garanti par source présente (le reste au mérite global)
        n_src = len(by_src)
        quota = max(10, MAX_TERMS // (n_src * 2)) if n_src else MAX_TERMS
        picked, picked_ids = [], set()
        for src, items in by_src.items():
            for it in items[:quota]:
                picked.append(it); picked_ids.add(it[0])
        # Compléter avec les meilleurs termes globaux non encore retenus
        for it in sorted_terms:
            if len(picked) >= MAX_TERMS:
                break
            if it[0] not in picked_ids:
                picked.append(it); picked_ids.add(it[0])
        # Re-trier l'ensemble retenu (variance puis source) pour l'affichage
        sorted_terms = sorted(picked, key=sort_key)[:MAX_TERMS]

    # Construire les lignes de la matrice
    all_z = []
    terms_out = []
    for tid, v in sorted_terms:
        row = [round(v['data'].get(c), 4) if c in v['data'] else None
               for c in contrasts]
        zvals = [z for z in row if z is not None]
        all_z.extend(zvals)
        terms_out.append({
            'tid':  tid,
            'name': v['name'],
            'src':  v['src'],
            'row':  row,
            'n':    len(zvals),   # nombre de contrastes où le terme apparaît
        })

    z_abs_max = max(abs(z) for z in all_z) if all_z else 1.0

    # Labels courts lisibles pour l'axe colonnes : on retire le préfixe/suffixe
    # commun aux conditions (évite 'X18009IG01Ctrl/X18009IG01di6h' illisible).
    all_conds = []
    for c in contrasts:
        all_conds.extend(c.split('_vs_'))
    cond_label = _strip_common_affix(all_conds)
    contrast_labels = []
    for c in contrasts:
        parts = c.split('_vs_')
        a = cond_label.get(parts[0], parts[0][:8]) if parts else c
        b = cond_label.get(parts[1], parts[1][:8]) if len(parts) > 1 else ''
        contrast_labels.append(f"{a}/{b}" if b else a)

    return {
        'terms':     terms_out,
        'contrasts': contrasts,          # noms complets (tooltips / mapping)
        'labels':    contrast_labels,    # labels courts lisibles (affichage)
        'z_min':     round(-z_abs_max, 3),
        'z_max':     round(z_abs_max, 3),
    }


# ──────────────────────────────────────────────────────────────────────────────
# RÉSEAU GO HIÉRARCHIQUE — graphe DAG termes enrichis avec relations parent/enfant
# ──────────────────────────────────────────────────────────────────────────────

def build_go_network(path, contrasts):
    """Construit le graphe hiérarchique GO pour chaque contraste.
    Structure : {contraste: {nodes: [{id,name,src,p,z,is,level}], edges: [{from,to}]}}
    Level = profondeur dans le DAG (0 = racine des termes enrichis).
    """
    if not path or not os.path.isfile(path):
        return {}
    try:
        xl = pd.ExcelFile(path)
    except Exception:
        return {}

    go_sheets = [s for s in xl.sheet_names if 'go' in s.lower() or s.startswith('GO_')]
    result = {}

    for sheet in go_sheets:
        c = map_go_sheet(sheet, contrasts)
        if not c:
            continue
        try:
            df = pd.read_excel(path, sheet_name=sheet)
            df = df[[col for col in df.columns if not str(col).startswith('Unnamed')]]
        except Exception:
            continue
        if 'term_id' not in df.columns or 'parents' not in df.columns:
            continue
        df = df.dropna(subset=['term_id'])

        # PLAFOND : un graphe de plusieurs milliers de nœuds sature le rendu
        # (canvas/SVG illisible et très lent, voire vide). On garde les
        # MAX_NODES termes les plus significatifs (p-value croissante). Les
        # relations parent-enfant restent cohérentes (filtrées sur les nœuds
        # retenus plus bas, via term_ids).
        MAX_NODES = 150
        if 'p_value' in df.columns and len(df) > MAX_NODES:
            df = df.sort_values('p_value', ascending=True, na_position='last').head(MAX_NODES)
        elif len(df) > MAX_NODES:
            df = df.head(MAX_NODES)

        # Index des termes enrichis (après plafonnement)
        term_ids = set(df['term_id'].astype(str))

        # Nœuds
        nodes = {}
        for _, row in df.iterrows():
            tid = safe_str(row['term_id'])
            nodes[tid] = {
                'id':   tid,
                'name': safe_str(row.get('term_name', tid))[:60],
                'src':  safe_str(row.get('source', '?')),
                'p':    _sig4(float(row['p_value'])) if pd.notna(row.get('p_value')) else 1.0,
                'z':    round(float(row['z_score']), 4)  if pd.notna(row.get('z_score'))  else 0.0,
                'is':   int(row['intersection_size'])    if pd.notna(row.get('intersection_size')) else 0,
                'level': 0,  # sera calculé
            }

        # Arêtes (seulement intra-enrichis)
        edges = []
        children = {tid: [] for tid in nodes}
        parents_of = {tid: [] for tid in nodes}
        for _, row in df.iterrows():
            child_id = safe_str(row['term_id'])
            parents_str = safe_str(row.get('parents', ''))
            plist = [p.strip() for p in parents_str.strip('[]\'\" ').split(',')
                     if p.strip().startswith('GO:') and p.strip() in term_ids]
            for p in plist:
                edges.append({'from': p, 'to': child_id})
                children[p].append(child_id)
                parents_of[child_id].append(p)

        # Calcul des niveaux (BFS depuis les racines)
        roots = [tid for tid in nodes if not parents_of[tid]]
        from collections import deque
        q = deque([(r, 0) for r in roots])
        visited = set()
        while q:
            tid, lvl = q.popleft()
            if tid in visited:
                continue
            visited.add(tid)
            nodes[tid]['level'] = lvl
            for ch in children.get(tid, []):
                q.append((ch, lvl + 1))

        result[c] = {
            'nodes': list(nodes.values()),
            'edges': edges,
        }

    return result

def build_go_images(path, contrasts):
    """Extrait les images embarquées dans chaque sheet GO (ordre : manhattan, lollipop, dotplot, chord)."""
    go_images = {}
    if not path:
        return go_images
    try:
        from PIL import Image
    except Exception as e:
        print("  [!] openpyxl/Pillow indisponibles, images GO ignorées (%s)" % e)
        return go_images

    wb = openpyxl.load_workbook(path)
    for sheet in wb.sheetnames:
        if not (sheet.startswith('GO_') or sheet.lower().startswith('go')):
            continue
        c = map_go_sheet(sheet, contrasts)
        if not c:
            continue
        ws = wb[sheet]
        imgs = getattr(ws, '_images', [])
        bucket = {}
        for i, img in enumerate(imgs[:4]):
            try:
                data = img._data()
                pil = Image.open(io.BytesIO(data)).convert('RGB')
                if pil.width > 1200:
                    pil = pil.resize((1200, int(pil.height * 1200 / pil.width)), Image.LANCZOS)
                buf = io.BytesIO()
                pil.save(buf, format='JPEG', quality=85)
                b64 = 'data:image/jpeg;base64,' + base64.b64encode(buf.getvalue()).decode()
                bucket[IMG_LABELS[i]] = b64
            except Exception:
                continue
        if bucket:
            go_images[c] = bucket
    return go_images


# ──────────────────────────────────────────────────────────────────────────────
# WGCNA
# ──────────────────────────────────────────────────────────────────────────────
def build_wgcna(path):
    rows, top5, mods = [], {}, []
    if not path:
        return rows, top5, mods
    xl = pd.ExcelFile(path)
    sheet = next((s for s in xl.sheet_names if 'wgcna' in s.lower()), xl.sheet_names[0])
    df = pd.read_excel(path, sheet_name=sheet)

    gcol = 'Gene_Name' if 'Gene_Name' in df.columns else ('name' if 'name' in df.columns else None)
    mcol = 'Module_Color' if 'Module_Color' in df.columns else None
    hcol = 'HubScore' if 'HubScore' in df.columns else None
    dcol = next((c for c in ['First.Protein.Description', 'Protein.Names'] if c in df.columns), None)
    if not (gcol and mcol and hcol):
        return rows, top5, mods

    df = df[df[mcol].astype(str).str.lower() != 'grey']      # exclure module grey
    df = df.sort_values([mcol, hcol], ascending=[True, False])

    for _, r in df.iterrows():
        rows.append({
            'g': safe_str(r.get(gcol)),
            'mod': safe_str(r.get(mcol)),
            'hub': round(float(r[hcol]), 4) if pd.notna(r.get(hcol)) else 0.0,
            'desc': safe_str(r.get(dcol)) if dcol else '',
        })
    mods = sorted(df[mcol].dropna().astype(str).unique().tolist())
    for m in mods:
        top5[m] = [rec for rec in rows if rec['mod'] == m][:5]
    return rows, top5, mods


# ──────────────────────────────────────────────────────────────────────────────
# UMAP — lecture des coordonnées pré-calculées par R (sheet UMAP_Output)
# ──────────────────────────────────────────────────────────────────────────────

def build_umap(path):
    """Lit la sheet UMAP_Output (colonnes UMAP1, UMAP2, Sample, Condition).
    Retourne un dict prêt pour injection JS :
      points  : [{u1, u2, sample, cond}]
      conditions : liste ordonnée des conditions uniques
    Robuste : tolère les noms de colonnes avec casse variable et les espaces.
    """
    if not path or not os.path.isfile(path):
        return {'points': [], 'conditions': []}
    try:
        xl = pd.ExcelFile(path)
        # Prioriser une sheet nommée EXACTEMENT 'UMAP' (PCA_UMAP ne contient
        # que des images), sinon toute sheet contenant 'umap'.
        exact = [s for s in xl.sheet_names if s.strip().lower() == 'umap']
        if exact:
            sheet = exact[0]
        else:
            sheet = next(
                (s for s in xl.sheet_names
                 if 'umap' in s.lower() and 'pca' not in s.lower()),
                None
            )
        if sheet is None:
            return {'points': [], 'conditions': []}
        df = pd.read_excel(path, sheet_name=sheet)
        # Normaliser les noms de colonnes
        df.columns = [str(c).strip() for c in df.columns]
        col_map = {c.lower(): c for c in df.columns}
        u1_col   = col_map.get('umap1') or col_map.get('umap_1') or col_map.get('dim1')
        u2_col   = col_map.get('umap2') or col_map.get('umap_2') or col_map.get('dim2')
        samp_col = (col_map.get('sample') or col_map.get('sample_id')
                    or col_map.get('label') or col_map.get('id'))
        cond_col = col_map.get('condition') or col_map.get('group') or col_map.get('cond')
        if not (u1_col and u2_col):
            print("  [warn] build_umap : colonnes UMAP1/UMAP2 introuvables dans '%s'." % sheet)
            return {'points': [], 'conditions': []}
        df = df.dropna(subset=[u1_col, u2_col])
        conditions = list(dict.fromkeys(
            df[cond_col].astype(str).tolist() if cond_col else ['Unknown'] * len(df)
        ))
        points = []
        for _, row in df.iterrows():
            points.append({
                'u1':    round(float(row[u1_col]), 5),
                'u2':    round(float(row[u2_col]), 5),
                'sample': safe_str(row[samp_col]) if samp_col else '',
                'cond':   safe_str(row[cond_col]) if cond_col else 'Unknown',
            })
        print("  build_umap : %d points, %d conditions." % (len(points), len(conditions)))
        return {'points': points, 'conditions': conditions}
    except Exception as e:
        print("  [warn] build_umap : erreur lecture (%s)." % e)
        return {'points': [], 'conditions': []}


# ──────────────────────────────────────────────────────────────────────────────
# WGCNA NETWORK — graphe étoile hub-centric (sans matrice TOM)
# ──────────────────────────────────────────────────────────────────────────────
WGCNA_SPOKE_N = 20   # top-N protéines par module (hors hub)

def build_wgcna_network(path):
    """Construit un graphe étoile par module WGCNA depuis la sheet WGCNA_Results.

    Structure retournée : {module_color: {hub, nodes, n_total, h_max, h_min}}
      hub   : {g, hub, desc}          — protéine avec le HubScore le plus élevé
      nodes : [{g, hub, desc, w}]     — top WGCNA_SPOKE_N, w = épaisseur arête normalisée
      n_total : int                   — total protéines dans le module (y.c. hors top-N)
    Les edges sont implicites (hub → chaque node). Pas de matrice TOM disponible.
    """
    if not path or not os.path.isfile(path):
        return {}
    try:
        xl = pd.ExcelFile(path)
        sheet = next((s for s in xl.sheet_names if 'wgcna' in s.lower()), xl.sheet_names[0])
        df = pd.read_excel(path, sheet_name=sheet)

        gcol  = 'Gene_Name'      if 'Gene_Name'      in df.columns else 'name'
        mcol  = 'Module_Color'   if 'Module_Color'   in df.columns else None
        hcol  = 'HubScore'       if 'HubScore'       in df.columns else None
        dcol  = next((c for c in ['First.Protein.Description', 'Protein.Names']
                      if c in df.columns), None)
        if not (gcol in df.columns and mcol and hcol):
            print("  [warn] build_wgcna_network : colonnes manquantes.")
            return {}

        df = df[df[mcol].astype(str).str.lower() != 'grey'].copy()
        network = {}
        for mod in sorted(df[mcol].dropna().unique()):
            grp = df[df[mcol] == mod].sort_values(hcol, ascending=False)
            if len(grp) < 2:
                continue
            h_max   = float(grp[hcol].max())
            h_min   = float(grp[hcol].min())
            h_range = h_max - h_min if h_max > h_min else 1.0

            hub_row = grp.iloc[0]
            spokes  = grp.iloc[1:WGCNA_SPOKE_N + 1]

            network[str(mod)] = {
                'hub': {
                    'g':    safe_str(hub_row[gcol]),
                    'hub':  round(float(hub_row[hcol]), 4),
                    'desc': safe_str(hub_row[dcol])[:60] if dcol else '',
                },
                'nodes': [
                    {
                        'g':    safe_str(r[gcol]),
                        'hub':  round(float(r[hcol]), 4),
                        'desc': safe_str(r[dcol])[:60] if dcol else '',
                        'w':    round(0.2 + 0.8 * (float(r[hcol]) - h_min) / h_range, 3),
                    }
                    for _, r in spokes.iterrows()
                ],
                'n_total': int(len(grp)),
                'h_max':   round(h_max, 4),
                'h_min':   round(h_min, 4),
            }
        print("  build_wgcna_network : %d modules." % len(network))
        return network
    except Exception as e:
        print("  [warn] build_wgcna_network : erreur (%s)." % e)
        return {}


# ──────────────────────────────────────────────────────────────────────────────
# VIOLIN PLOT — distributions log2 LFQ post-imputation par échantillon
# ──────────────────────────────────────────────────────────────────────────────
VIOLIN_N_BINS = 60   # résolution de l'histogramme (KDE approchée côté JS)

def build_violin(df_comp, sample_cols, cond_map):
    """Retourne pour chaque échantillon : histogramme à VIOLIN_N_BINS bins,
    quartiles [q0,q1,q2,q3,q4] et condition d'appartenance.
    La plage globale (vmin/vmax) est calculée sur l'ensemble des échantillons
    pour que les bins soient comparables entre violins.
    """
    all_vals = df_comp[sample_cols].values.flatten()
    all_vals = all_vals[~np.isnan(all_vals)]
    vmin, vmax = float(all_vals.min()), float(all_vals.max())
    bins = np.linspace(vmin, vmax, VIOLIN_N_BINS + 1)
    bin_centers = ((bins[:-1] + bins[1:]) / 2).round(3).tolist()

    violin = {}
    for samp in sample_cols:
        vals = df_comp[samp].dropna().values
        hist, _ = np.histogram(vals, bins=bins)
        q = np.percentile(vals, [0, 25, 50, 75, 100]).round(3).tolist()
        violin[samp] = {
            'hist': hist.tolist(),
            'q': q,                        # [min, Q1, median, Q3, max]
            'cond': cond_map.get(samp, samp.rsplit('_', 1)[0]),
            'n': int(len(vals)),
        }
    return {
        'samples': violin,
        'bin_centers': bin_centers,
        'vmin': round(vmin, 3),
        'vmax': round(vmax, 3),
    }


# ──────────────────────────────────────────────────────────────────────────────
# MISSING VALUES — matrice présence/absence depuis raw_data (avant imputation)
# ──────────────────────────────────────────────────────────────────────────────
MV_MAX_PROT = 600    # nombre max de protéines affichées (triées par NA rate desc)

def build_missing_values(stats_path, sample_cols, cond_map):
    """Lit la sheet raw_data pour obtenir les valeurs brutes avant imputation.
    Retourne :
      - matrix : liste de {pg, na_vec} où na_vec = [0|1] par échantillon brut
      - lfq_cols : noms de colonnes LFQ brutes (ordre identique à na_vec)
      - lfq_cond : condition de chaque colonne LFQ (mapping par position)
      - na_rates : taux NA par colonne LFQ (pour la légende)
      - summary : stats globales
    """
    try:
        df_brut = pd.read_excel(stats_path, sheet_name='raw_data')
    except Exception as e:
        print("  [warn] build_missing_values : sheet raw_data inaccessible (%s)" % e)
        return {'matrix': [], 'lfq_cols': [], 'lfq_cond': [], 'na_rates': [], 'summary': {}}

    lfq_cols = [c for c in df_brut.columns if 'LFQ' in str(c)]
    if not lfq_cols:
        return {'matrix': [], 'lfq_cols': [], 'lfq_cond': [], 'na_rates': [], 'summary': {}}

    # Matching colonnes LFQ brutes → conditions via sample_cols post-imputation
    # Stratégie : normaliser les deux noms et chercher la meilleure correspondance
    def _norm_col(s):
        return re.sub(r'[^a-z0-9]', '', str(s).lower())

    norm_to_cond = {_norm_col(c): cond_map.get(c, c.rsplit('_', 1)[0])
                    for c in sample_cols}

    # Mapping LFQ brutes → conditions par position
    # Les n colonnes LFQ de raw_data correspondent dans l'ordre aux n sample_cols
    # post-imputation (même design, même ordre garanti par le script R)
    if len(lfq_cols) == len(sample_cols):
        lfq_cond = [cond_map.get(sample_cols[i], 'Unknown') for i in range(len(lfq_cols))]
    else:
        # Fallback : mapper par index modulo si longueurs différentes (réplicats techniques A/B)
        # raw_data peut avoir 2x plus de colonnes (A+B) que les sample_cols post-imputation
        cond_list = [cond_map.get(c, 'Unknown') for c in sample_cols]
        ratio = len(lfq_cols) // len(sample_cols) if len(sample_cols) > 0 else 1
        if ratio >= 1:
            lfq_cond = []
            for i in range(len(lfq_cols)):
                idx = i // max(ratio, 1)
                lfq_cond.append(cond_list[idx] if idx < len(cond_list) else 'Unknown')
        else:
            lfq_cond = ['Unknown'] * len(lfq_cols)

    # Matrice présence/absence (1 = manquant)
    na_matrix = df_brut[lfq_cols].isna().astype(int)
    na_per_prot = na_matrix.sum(axis=1)

    # Trier par taux NA décroissant, garder les MV_MAX_PROT premières avec NA > 0
    # + un échantillon aléatoire de protéines sans NA pour contexte
    has_na_idx = na_per_prot[na_per_prot > 0].sort_values(ascending=False).index
    no_na_idx  = na_per_prot[na_per_prot == 0].sample(
        min(100, (na_per_prot == 0).sum()), random_state=SEED).index
    keep_idx   = list(has_na_idx[:MV_MAX_PROT]) + list(no_na_idx)
    df_keep    = df_brut.loc[keep_idx]
    na_keep    = na_matrix.loc[keep_idx]

    matrix = []
    for idx in keep_idx:
        pg  = safe_str(df_brut.at[idx, 'Protein.Group']) if 'Protein.Group' in df_brut else ''
        gene = safe_str(df_brut.at[idx, 'Genes']) if 'Genes' in df_brut else ''
        vec = na_keep.loc[idx].tolist()    # [0|1] × n_lfq_cols
        matrix.append({'pg': pg, 'g': gene, 'v': vec})

    na_rates = na_matrix[lfq_cols].mean().round(4).tolist()

    summary = {
        'total_prot': int(len(df_brut)),
        'prot_with_na': int((na_per_prot > 0).sum()),
        'global_na_rate': round(float(na_matrix.values.mean()), 4),
        'n_lfq_cols': len(lfq_cols),
    }

    return {
        'matrix': matrix,
        'lfq_cols': [c.replace('LFQ.intensity.', '') for c in lfq_cols],  # labels courts
        'lfq_cond': lfq_cond,
        'na_rates': na_rates,
        'summary': summary,
    }


# ──────────────────────────────────────────────────────────────────────────────
# MA PLOT — A = intensité moyenne log2 LFQ, M = LFC (diff)
# ──────────────────────────────────────────────────────────────────────────────
NS_MA_MAX = 600     # NS sous-échantillonnés (même logique que volcano)

def build_ma_plot(df_comp, contrasts, cond_map):
    """Pour chaque contraste, construit les points du MA plot :
      A = (mean_log2_A + mean_log2_B) / 2   (axe X : intensité moyenne)
      M = _diff                               (axe Y : LFC, déjà en log2)
    Statut UP/DOWN/NS dérivé de p.val et diff (identique au volcano).
    Sous-échantillonnage NS pour alléger le HTML.
    """
    # cond_map ici est cond_map_inv : {col -> condition}
    cond_to_cols = {}
    for col, cond in cond_map.items():
        cond_to_cols.setdefault(cond, []).append(col)

    def _find_cols(name):
        n = name.lower().replace('_', '').replace('.', '')
        for cond, cols in cond_to_cols.items():
            if cond.lower().replace('_', '').replace('.', '') == n:
                return [c for c in cols if c in df_comp.columns]
        return []

    ma = {}
    for c in contrasts:
        parts = c.split('_vs_')
        if len(parts) != 2:
            continue
        cols_a = _find_cols(parts[0])
        cols_b = _find_cols(parts[1])
        if not cols_a or not cols_b:
            continue

        mean_a = df_comp[cols_a].fillna(0).mean(axis=1)
        mean_b = df_comp[cols_b].fillna(0).mean(axis=1)
        A = ((mean_a + mean_b) / 2).round(3)

        diff_col = c + '_diff'
        pval_col = c + '_p.val'
        padj_col = c + '_p.adj'
        if diff_col not in df_comp.columns or pval_col not in df_comp.columns:
            continue

        M    = df_comp[diff_col].round(3)
        pval = df_comp[pval_col].fillna(1)
        padj = df_comp[padj_col].fillna(1) if padj_col in df_comp.columns else pval
        gene = df_comp['Genes'].fillna('') if 'Genes' in df_comp.columns else pd.Series([''] * len(df_comp))
        name = df_comp['name'] if 'name' in df_comp.columns else pd.Series([''] * len(df_comp))

        status = pd.Series(['N'] * len(df_comp), index=df_comp.index)
        status[(pval < P_THRESH) & (M > LFC_THRESH)]  = 'U'
        status[(pval < P_THRESH) & (M < -LFC_THRESH)] = 'D'

        df_ma = pd.DataFrame({
            'a': A, 'm': M, 's': status,
            'g': gene.values, 'n': name.values,
            'p': pval.round(6).values, 'pa': padj.round(6).values,
        })
        df_ma = df_ma.dropna(subset=['a', 'm'])

        sig   = df_ma[df_ma['s'] != 'N']
        ns_all = df_ma[df_ma['s'] == 'N']
        ns     = ns_all.sample(min(NS_MA_MAX, len(ns_all)), random_state=SEED) if len(ns_all) else ns_all
        pts    = pd.concat([sig, ns]).where(pd.notna, None)

        ma[c] = {
            'pts': json.loads(pts.to_json(orient='records')),
            'label_a': parts[0].replace('_', ' '),
            'label_b': parts[1].replace('_', ' '),
            'lfc_thresh': LFC_THRESH,
        }
    return ma


# ──────────────────────────────────────────────────────────────────────────────
# SCATTER INTER-RÉPLICATS — matrice de corrélations Pearson par paires intra-condition
# ──────────────────────────────────────────────────────────────────────────────
NS_REP_MAX = 120    # NS sous-échantillonnés par paire scatter (allégé : évite le gel navigateur)

def build_replicate_scatter(df_comp, cond_map):
    """Pour chaque condition, calcule toutes les paires de réplicats :
      - coordonnées (x, y) sous-échantillonnées
      - r de Pearson sur toutes les valeurs non-nulles
    Structure : {condition: {pairs: [{r1, r2, r, pts:[{x,y}]}], reps: [...]}}
    """
    from itertools import combinations as _comb

    cond_to_cols = {}
    for col, cond in cond_map.items():
        if col in df_comp.columns:
            cond_to_cols.setdefault(cond, []).append(col)

    rep_data = {}
    for cond, reps in cond_to_cols.items():
        if len(reps) < 2:
            continue
        pairs = []
        for r1, r2 in _comb(reps, 2):
            sub = df_comp[[r1, r2]].dropna()
            sub = sub[(sub[r1] > 0) & (sub[r2] > 0)]
            if len(sub) < 2:
                continue
            r = float(np.corrcoef(sub[r1], sub[r2])[0, 1])
            # sous-échantillonnage
            if len(sub) > NS_REP_MAX:
                sub = sub.sample(NS_REP_MAX, random_state=SEED)
            pts = [{'x': round(float(row[r1]), 3), 'y': round(float(row[r2]), 3)}
                   for _, row in sub.iterrows()]
            pairs.append({
                'r1': r1, 'r2': r2,
                'r':  round(r, 4),
                'n':  int(len(df_comp[[r1, r2]].dropna())),
                'pts': pts,
            })
        if pairs:
            rep_data[cond] = {
                'reps': reps,
                'pairs': pairs,
            }
    return rep_data


# ──────────────────────────────────────────────────────────────────────────────
# RANKED ABUNDANCE — intensité LFQ moyenne triée par rang décroissant
# ──────────────────────────────────────────────────────────────────────────────

def build_ranked_abundance(df_comp, sample_cols):
    """Ranked protein abundance — intensité LFQ moyenne triée par rang décroissant.
    Sous-échantillonne à N_RANKED points pour alléger le JSON (~40× plus léger).
    Structure conservée : {points:[{r,v,g?,n?}], vmin, vmax}
    """
    N_RANKED = 600   # suffisant pour une courbe lisse (~9945 → 600)
    intens = df_comp[[c for c in sample_cols if c in df_comp.columns]]
    mean_intens = intens.mean(axis=1, skipna=True).fillna(0)   # 0 = jamais détectée

    df_r = pd.DataFrame({
        'v': mean_intens,
        'g': df_comp.get('Genes', pd.Series([''] * len(df_comp))).fillna(''),
        'n': df_comp.get('name',  pd.Series([''] * len(df_comp))).fillna(''),
    })
    df_r = df_r[df_r['v'] > 0].sort_values('v', ascending=False).reset_index(drop=True)
    N_total = len(df_r)

    # Sous-échantillonner en conservant les top-5 et bottom-5
    keep_idx = set(range(5)) | set(range(N_total-5, N_total))
    step = max(1, N_total // N_RANKED)
    keep_idx |= set(range(0, N_total, step))
    keep_idx = sorted(keep_idx)

    points = []
    for i in keep_idx:
        row = df_r.iloc[i]
        pt = {'r': i + 1, 'v': round(float(row['v']), 3)}
        # Métadonnées seulement pour les extrêmes
        if i < 5 or i >= N_total - 5:
            pt['g'] = str(row['g'])[:12]
            pt['n'] = str(row['n'])
        points.append(pt)

    vmin = float(df_r['v'].min()) if len(df_r) else 0.0
    vmax = float(df_r['v'].max()) if len(df_r) else 1.0
    return {
        'points': points,
        'vmin': round(vmin, 3),
        'vmax': round(vmax, 3),
        'n_total': N_total,
    }

def build_cv_plot(df_comp, sample_cols, cond_map):
    """Pour chaque condition : scatter intensité log2 LFQ moyenne × CV% intra-condition.
    Sous-échantillonné à NS_CV points. Inclut la médiane de CV pour annotation.
    """
    cond_to_cols = {}
    for col, cond in cond_map.items():
        if col in df_comp.columns:
            cond_to_cols.setdefault(cond, []).append(col)

    cv_data = {}
    for cond, cols in cond_to_cols.items():
        if len(cols) < 2:
            continue
        sub = df_comp[cols].replace(0, np.nan)
        mean_c = sub.mean(axis=1)
        # CV sur les intensités LINÉAIRES (2^log2) : un CV calculé sur des log2 vaut
        # quelques % et n'est pas comparable aux CV usuels (10-20 %).
        lin = np.power(2.0, sub)
        cv     = (lin.std(axis=1) / lin.mean(axis=1) * 100).round(2)

        df_cv = pd.DataFrame({
            'x': mean_c.round(3),
            'y': cv,
            'g': df_comp['Genes'].fillna('') if 'Genes' in df_comp.columns else '',
        }).dropna()
        df_cv = df_cv[df_cv['x'] > 0]

        median_cv = round(float(df_cv['y'].median()), 2)

        if len(df_cv) > NS_CV:
            df_cv = df_cv.sample(NS_CV, random_state=SEED)

        cv_data[cond] = {
            'pts':    [{'x': float(r.x), 'y': float(r.y), 'g': str(r.g)}
                       for _, r in df_cv.iterrows()],
            'median': median_cv,
            'n':      int(len(df_cv)),
        }
    return cv_data


# ──────────────────────────────────────────────────────────────────────────────
# VERSIONING — panneau À propos avec métadonnées de génération
# ──────────────────────────────────────────────────────────────────────────────

def build_about(stats_path, go_path, wgcna_path, umap_path,
                contrasts, sample_cols, conditions, n_proteins,
                p_thresh, lfc_thresh, df_comp=None, chosen_params=None):
    """Construit le dict de métadonnées injecté dans le panneau À propos."""
    import hashlib as _hl
    from datetime import datetime as _dt

    def _file_meta(path):
        if not path or not os.path.isfile(path):
            return None
        size_kb = os.path.getsize(path) // 1024
        with open(path, 'rb') as f:
            md5 = _hl.md5(f.read()).hexdigest()[:8]
        return {'name': os.path.basename(path), 'size_kb': size_kb, 'md5': md5}

    # Inférer les seuils réels depuis les données (Robustness_Score)
    inferred_p = p_thresh
    inferred_lfc = lfc_thresh
    if df_comp is not None:
        p_vals_sig, lfc_vals_sig = [], []
        for c in contrasts:
            rcol = 'Robustness_Score_' + c
            pcol, dcol = c + '_p.val', c + '_diff'
            if rcol in df_comp.columns and pcol in df_comp.columns and dcol in df_comp.columns:
                sig = df_comp[df_comp[rcol] > 0]
                if len(sig) > 0:
                    p_vals_sig.append(float(sig[pcol].max()))
                    lfc_vals_sig.append(float(sig[dcol].abs().min()))
        if p_vals_sig:
            # Arrondir au seuil standard le plus proche (0.05, 0.01, 0.001)
            raw_p = float(np.median(p_vals_sig))
            for std in [0.001, 0.01, 0.05, 0.1]:
                if raw_p <= std * 10:
                    inferred_p = std
                    break
        if lfc_vals_sig:
            inferred_lfc = round(float(np.median(lfc_vals_sig)), 3)
    inferred_ratio = round(2 ** inferred_lfc, 3)

    # Si les seuils choisis dans le pipeline sont fournis, ils priment sur
    # l'inférence (qui reste un fallback).
    if chosen_params:
        v_padj  = chosen_params.get("volcano_use_padj", False)
        v_p     = chosen_params.get("volcano_p_thresh", inferred_p)
        v_ratio = chosen_params.get("volcano_ratio_min", inferred_ratio)
        v_lfc   = chosen_params.get("volcano_lfc_min", inferred_lfc)
        a_padj  = chosen_params.get("anova_use_padj", False)
        a_p     = chosen_params.get("anova_p_thresh", inferred_p)
        params_block = {
            'p_thresh':       v_p,
            'lfc_thresh':     v_lfc,
            'ratio_thresh':   v_ratio,
            'volcano_p_type': 'p.adj' if v_padj else 'p.value',
            'volcano_p':      v_p,
            'volcano_ratio':  v_ratio,
            'anova_p_type':   'p.adj' if a_padj else 'p.value',
            'anova_p':        a_p,
            'n_contrasts':    len(contrasts),
            'n_samples':      len(sample_cols),
            'n_conditions':   len(conditions),
            'n_proteins':     n_proteins,
        }
    else:
        params_block = {
            'p_thresh':     inferred_p,
            'lfc_thresh':   inferred_lfc,
            'ratio_thresh': inferred_ratio,
            'n_contrasts':  len(contrasts),
            'n_samples':    len(sample_cols),
            'n_conditions': len(conditions),
            'n_proteins':   n_proteins,
        }
    return {
        'generated_at': _dt.now().strftime('%Y-%m-%d %H:%M'),
        'files': {
            'stats': _file_meta(stats_path),
            'go':    _file_meta(go_path),
            'wgcna': _file_meta(wgcna_path),
            'umap':  _file_meta(umap_path),
        },
        'params': params_block,
        'contrasts': contrasts,
    }


# ──────────────────────────────────────────────────────────────────────────────
# Patch JS — Volcano comparatif multi-contrastes
# ──────────────────────────────────────────────────────────────────────────────

DRAW_VOLCANO_COMP_JS = """\
/* ── VOLCANO COMPARATIF ── */
(function(){

var _volcCompInit = false;

window.initVolcanoComp = function(){
  if(_volcCompInit) return;
  _volcCompInit = true;

  var volcPage = document.getElementById('volcano');
  if(!volcPage) return;

  var panel = document.createElement('div');
  panel.className = 'panel';
  panel.style.marginTop = '14px';
  panel.innerHTML =
    '<div class="ph">' +
    '<h2>Volcano comparatif (multi-contrastes)</h2>' +
    '<button id="volcCompExportBtn" class="exp-btn" style="padding:3px 9px;font-size:10px;">&#11015; PNG</button>' +
    '</div>' +
    '<div id="volcCompChecks" style="display:flex;flex-wrap:wrap;gap:8px;margin-bottom:12px;"></div>' +
    '<canvas id="volcCompCanvas" style="display:block;width:100%;"></canvas>' +
    '<div id="volcCompTip" style="position:fixed;display:none;background:var(--bg2);border:1px solid var(--bd);' +
    'border-radius:6px;padding:6px 10px;font-size:11px;color:var(--tx);pointer-events:none;z-index:999;max-width:280px;"></div>';
  volcPage.appendChild(panel);
  // Attacher l'export après création pour éviter les problèmes d'apostrophes inline
  var exportBtn = document.getElementById('volcCompExportBtn');
  if(exportBtn) exportBtn.onclick = function(){ exportCanvas('volcCompCanvas','proteogen_volcano_comparatif'); };

  var COMP_COLORS = ['#388bfd','#3fb950','#d29922','#bc8cff','#f85149','#39d353'];
  var colorMap = {};
  CONTRASTS.forEach(function(c,i){ colorMap[c] = COMP_COLORS[i%COMP_COLORS.length]; });

  var checksDiv = document.getElementById('volcCompChecks');
  CONTRASTS.forEach(function(c, i){
    var col = COMP_COLORS[i % COMP_COLORS.length];
    var label = document.createElement('label');
    label.style.cssText = 'display:inline-flex;align-items:center;gap:5px;cursor:pointer;' +
      'font-size:11px;color:var(--tx2);padding:3px 8px;border-radius:4px;' +
      'border:1px solid var(--bd);background:var(--bg2);';
    label.innerHTML =
      '<input type="checkbox" value="'+c+'" checked style="accent-color:'+col+';cursor:pointer;">' +
      '<span style="color:'+col+';font-weight:600;">'+
      c.replace(/_vs_/,' vs ').replace(/_/g,' ')+'</span>';
    label.querySelector('input').addEventListener('change', drawVolcanoComp);
    checksDiv.appendChild(label);
  });

  drawVolcanoComp();
};

window.drawVolcanoComp = function(){
  var canvas = document.getElementById('volcCompCanvas');
  if(!canvas) return;
  var dpr = devicePixelRatio || 1;
  var lW=60, rW=110, tH=36, bH=44, PW=660, PH=380;
  var W = lW+PW+rW, H = tH+PH+bH;
  canvas.width = W*dpr; canvas.height = H*dpr;
  canvas.style.width = W+'px'; canvas.style.height = H+'px';
  var ctx = canvas.getContext('2d');
  ctx.scale(dpr, dpr);
  ctx.clearRect(0,0,W,H);

  var checks = document.querySelectorAll('#volcCompChecks input:checked');
  var active = [];
  checks.forEach(function(cb){ active.push(cb.value); });
  if(!active.length) return;

  var COMP_COLORS = ['#388bfd','#3fb950','#d29922','#bc8cff','#f85149','#39d353'];
  var colorMap = {};
  CONTRASTS.forEach(function(c,i){ colorMap[c] = COMP_COLORS[i%COMP_COLORS.length]; });

  // Plages globales
  var allD = [], allLP = [];
  active.forEach(function(c){
    (VOLCANO[c]||[]).forEach(function(p){
      if(p.d!=null) allD.push(p.d);
      if(p.lp!=null) allLP.push(p.lp);
    });
  });
  if(!allD.length) return;

  var dMin = Math.min.apply(null,allD)*1.05;
  var dMax = Math.max.apply(null,allD)*1.05;
  var lpMax = Math.max.apply(null,allLP)*1.1 || 4;

  function toX(d){ return lW + (d-dMin)/(dMax-dMin)*PW; }
  function toY(lp){ return tH + PH*(1 - lp/lpMax); }

  // Grille
  ctx.strokeStyle=THEME.bg3; ctx.lineWidth=1;
  [-4,-3,-2,-1,0,1,2,3,4,5].forEach(function(v){
    if(v<dMin||v>dMax) return;
    var x=toX(v);
    ctx.beginPath(); ctx.moveTo(x,tH); ctx.lineTo(x,tH+PH); ctx.stroke();
    ctx.fillStyle=THEME.tx2; ctx.font='8px sans-serif'; ctx.textAlign='center';
    ctx.fillText(v, x, tH+PH+14);
  });
  var _yst = lpMax > 40 ? 10 : lpMax > 16 ? 5 : lpMax > 8 ? 2 : 1;
  for(var _yv=_yst; _yv<=lpMax; _yv+=_yst) (function(v){
    var y=toY(v);
    ctx.beginPath(); ctx.moveTo(lW,y); ctx.lineTo(lW+PW,y); ctx.stroke();
    ctx.fillStyle=THEME.tx2; ctx.font='8px sans-serif'; ctx.textAlign='right';
    ctx.fillText(v, lW-4, y+3);
  })(_yv);

  // Ligne LFC=0 + seuil p
  ctx.strokeStyle=THEME.tx2; ctx.lineWidth=1.5;
  ctx.beginPath(); ctx.moveTo(toX(0),tH); ctx.lineTo(toX(0),tH+PH); ctx.stroke();
  // Seuil DEP du pipeline (statut s) : en p.adj, une ligne par contraste à la p brute
  // équivalente (couleur du contraste) ; en p.value, une seule ligne.
  var _ap = (typeof ABOUT_DATA!=='undefined' && ABOUT_DATA.params) ? ABOUT_DATA.params : {};
  var _pT = (_ap.volcano_p!==undefined) ? parseFloat(_ap.volcano_p) : 0.05;
  ctx.setLineDash([5,4]); ctx.lineWidth=1;
  if(_ap.volcano_p_type==='p.adj' && typeof volcThreshY==='function'){
    active.forEach(function(c){
      var yT = volcThreshY(c, 'padj', _pT);
      if(yT===null || yT>lpMax) return;
      ctx.strokeStyle=colorMap[c];
      ctx.beginPath(); ctx.moveTo(lW,toY(yT)); ctx.lineTo(lW+PW,toY(yT)); ctx.stroke();
    });
  } else {
    ctx.strokeStyle=THEME.tx3;
    ctx.beginPath(); ctx.moveTo(lW,toY(-Math.log10(_pT))); ctx.lineTo(lW+PW,toY(-Math.log10(_pT))); ctx.stroke();
  }
  ctx.setLineDash([]);

  // NS d'abord (gris transparent)
  active.forEach(function(c){
    var col = colorMap[c];
    (VOLCANO[c]||[]).forEach(function(p){
      if(p.s!=='N'||p.d==null||p.lp==null) return;
      ctx.beginPath(); ctx.arc(toX(p.d), toY(p.lp), 1.5, 0, 2*Math.PI);
      ctx.fillStyle = col+'28'; ctx.fill();
    });
  });
  // Significatifs par-dessus
  active.forEach(function(c){
    var col = colorMap[c];
    (VOLCANO[c]||[]).forEach(function(p){
      if(p.s==='N'||p.d==null||p.lp==null) return;
      ctx.beginPath(); ctx.arc(toX(p.d), toY(p.lp), 3.5, 0, 2*Math.PI);
      ctx.fillStyle = col+'cc'; ctx.fill();
      ctx.strokeStyle = col; ctx.lineWidth=0.8; ctx.stroke();
    });
  });

  // Titre
  ctx.fillStyle=THEME.tx; ctx.font='bold 11px sans-serif'; ctx.textAlign='center';
  ctx.fillText('Volcano comparatif — '+active.length+' contraste(s) actif(s)', lW+PW/2, 22);

  // Labels axes
  ctx.fillStyle=THEME.tx2; ctx.font='9px sans-serif'; ctx.textAlign='center';
  ctx.fillText('log\\u2082 Fold Change', lW+PW/2, tH+PH+30);
  ctx.save(); ctx.translate(12, tH+PH/2); ctx.rotate(-Math.PI/2);
  ctx.fillText('-log\\u2081\\u2080(p-value)', 0, 0); ctx.restore();

  // Légende compacte à droite
  var lgX = lW+PW+8, lgY = tH+8;
  active.forEach(function(c, i){
    var col = colorMap[c];
    var lbl = c.replace(/_vs_/,' vs ').replace(/_/g,' ');
    var words = lbl.split(' vs ');
    ctx.fillStyle=col; ctx.beginPath();
    ctx.arc(lgX+5, lgY+i*30+5, 5, 0, 2*Math.PI); ctx.fill();
    ctx.fillStyle=THEME.tx; ctx.font='bold 8px sans-serif'; ctx.textAlign='left';
    ctx.fillText(words[0]||lbl, lgX+13, lgY+i*30+4);
    if(words[1]){
      ctx.fillStyle=THEME.tx2; ctx.font='8px sans-serif';
      ctx.fillText('vs '+words[1], lgX+13, lgY+i*30+14);
    }
  });

  // Tooltip sur les significatifs
  canvas._vcData = active.map(function(c){ return {c:c, col:colorMap[c], pts:VOLCANO[c]||[]}; });
  var tip = document.getElementById('volcCompTip');
  canvas.onmousemove = function(e){
    var rect = canvas.getBoundingClientRect();
    var mx = (e.clientX-rect.left)*(W/rect.width);
    var my = (e.clientY-rect.top)*(H/rect.height);
    var best=null, bestD=1e9;
    canvas._vcData.forEach(function(cd){
      cd.pts.forEach(function(p){
        if(p.s==='N'||p.d==null) return;
        var dx=toX(p.d)-mx, dy=toY(p.lp)-my;
        var dist=Math.sqrt(dx*dx+dy*dy);
        if(dist<bestD){bestD=dist;best={p:p,c:cd.c,col:cd.col};}
      });
    });
    if(tip&&best&&bestD<14){
      tip.style.display='block';
      tip.style.left=(e.clientX+12)+'px'; tip.style.top=(e.clientY-28)+'px';
      tip.innerHTML='<b>'+(best.p.Genes||best.p.name||'—')+'</b>'+
        '<br><span style="color:'+best.col+';">'+best.c.replace(/_vs_/,' vs ').replace(/_/g,' ')+'</span>'+
        '<br>LFC='+best.p.d+'&nbsp;&nbsp;-log10p='+best.p.lp;
    } else if(tip){ tip.style.display='none'; }
  };
  canvas.onmouseleave=function(){ if(tip) tip.style.display='none'; };
};

})();\
"""




GO_HEATMAP_JS = """\
/* ── GO HEATMAP CROSS-CONTRASTES ── */
function drawGOHeatmap(){
  if(!GO_HEATMAP||!GO_HEATMAP.terms||!GO_HEATMAP.terms.length)return;
  const canvas=document.getElementById('goHmCanvas');
  if(!canvas)return;

  // Filtre source
  const srcSel=document.getElementById('goHmSrc');
  const srcFilter=srcSel?srcSel.value:'all';
  let terms=GO_HEATMAP.terms.slice();
  if(srcFilter!=='all') terms=terms.filter(t=>t.src===srcFilter);
  if(!terms.length)return;

  const contrasts=GO_HEATMAP.contrasts;
  const nR=terms.length, nC=contrasts.length;
  const dpr=devicePixelRatio||1;
  const cellW=70, cellH=10, lW=260, topH=50, lgH=30;
  const W=lW+nC*cellW+20, H=topH+nR*cellH+lgH+20;
  canvas.width=W*dpr; canvas.height=H*dpr;
  canvas.style.width=W+'px'; canvas.style.height=H+'px';
  const ctx=canvas.getContext('2d');
  ctx.scale(dpr,dpr);
  ctx.clearRect(0,0,W,H);

  const zAbs=Math.max(Math.abs(GO_HEATMAP.z_min),Math.abs(GO_HEATMAP.z_max),0.1);

  // Palette Blue->White->Red (z_score)
  function zColor(z){
    if(z==null) return '#1c2128';
    const t=Math.max(-1,Math.min(1,z/zAbs));
    if(t>=0){
      const f=t;
      return 'rgb('+Math.round(255)+','+Math.round(255*(1-f))+','+Math.round(255*(1-f))+')';
    } else {
      const f=-t;
      return 'rgb('+Math.round(255*(1-f))+','+Math.round(255*(1-f))+',255)';
    }
  }

  const SRC_COL={'GO:BP':'#388bfd','GO:MF':'#3fb950','GO:CC':'#d29922'};

  // En-têtes colonnes — labels courts pré-calculés côté Python (préfixe commun
  // retiré). Repli sur le nom complet si 'labels' absent (rétrocompat).
  const colLabels = (GO_HEATMAP.labels && GO_HEATMAP.labels.length===nC)
                    ? GO_HEATMAP.labels : contrasts;
  contrasts.forEach((c,ci)=>{
    const x=lW+ci*cellW+cellW/2;
    ctx.fillStyle=THEME.tx;ctx.font='bold 9px sans-serif';ctx.textAlign='center';
    ctx.fillText(colLabels[ci], x, topH-6);
  });

  // Titre
  ctx.fillStyle=THEME.tx;ctx.font='bold 11px sans-serif';ctx.textAlign='center';
  ctx.fillText('Heatmap GO cross-contrastes — z-score ('+terms.length+' termes)',
    lW+nC*cellW/2, 16);

  // Séparateurs de source
  let prevSrc=null;
  terms.forEach((t,ri)=>{
    const y=topH+ri*cellH;
    if(t.src!==prevSrc&&prevSrc!==null){
      ctx.strokeStyle='#30363d';ctx.lineWidth=1.5;
      ctx.beginPath();ctx.moveTo(0,y);ctx.lineTo(W-10,y);ctx.stroke();
    }
    prevSrc=t.src;

    // Barre source à gauche
    const col=SRC_COL[t.src]||THEME.tx3;
    ctx.fillStyle=col;
    ctx.fillRect(0,y+1,4,cellH-2);

    // Nom du terme
    ctx.fillStyle=t.n>1?THEME.tx:THEME.tx2;
    ctx.font=(t.n>1?'bold ':'')+'9px sans-serif';
    ctx.textAlign='right';
    ctx.fillText(t.name.slice(0,36),lW-8,y+cellH-3);

    // Cellules
    t.row.forEach((z,ci)=>{
      ctx.fillStyle=zColor(z);
      ctx.fillRect(lW+ci*cellW,y,cellW-1,cellH-1);
      // Valeur si présente
      if(z!=null){
        ctx.fillStyle=Math.abs(z)>0.4?'#ffffff':'#333333';
        ctx.font='7px sans-serif';ctx.textAlign='center';
        ctx.fillText(z.toFixed(2),lW+ci*cellW+cellW/2,y+cellH-3);
      }
    });
  });

  // Légende z_score
  const lgX=lW, lgY=topH+nR*cellH+8;
  const lgW=nC*cellW;
  const grad=ctx.createLinearGradient(lgX,lgY,lgX+lgW,lgY);
  grad.addColorStop(0,'rgb(0,0,255)');
  grad.addColorStop(0.5,'rgb(255,255,255)');
  grad.addColorStop(1,'rgb(255,0,0)');
  ctx.fillStyle=grad;
  ctx.fillRect(lgX,lgY,lgW,10);
  ctx.strokeStyle='#30363d';ctx.lineWidth=0.5;
  ctx.strokeRect(lgX,lgY,lgW,10);
  [[0,(-zAbs).toFixed(2)],[0.5,'0'],[1,zAbs.toFixed(2)]].forEach(([f,v])=>{
    const x=lgX+f*lgW;
    ctx.fillStyle=THEME.tx2;ctx.font='8px sans-serif';ctx.textAlign='center';
    ctx.fillText(v,x,lgY+22);
  });
  ctx.fillStyle=THEME.tx2;ctx.font='8px sans-serif';ctx.textAlign='left';
  ctx.fillText('z-score',lgX,lgY+22);

  // Légende sources
  const slegX=lW+lgW+10;
  Object.entries(SRC_COL).forEach(([src,col],i)=>{
    ctx.fillStyle=col;ctx.fillRect(slegX,lgY+i*12,8,8);
    ctx.fillStyle=THEME.tx2;ctx.font='8px sans-serif';ctx.textAlign='left';
    ctx.fillText(src.replace('GO:',''),slegX+11,lgY+i*12+8);
  });

  // Tooltip
  canvas._goHmTerms=terms;canvas._goHmCtrasts=contrasts;
  canvas._goHmLW=lW;canvas._goHmTopH=topH;
  canvas._goHmCellW=cellW;canvas._goHmCellH=cellH;
  const tip=document.getElementById('goHmTip');
  canvas.onmousemove=function(e){
    const rect=canvas.getBoundingClientRect();
    const mx=(e.clientX-rect.left)*(W/rect.width);
    const my=(e.clientY-rect.top)*(H/rect.height);
    const ri=Math.floor((my-topH)/cellH);
    const ci=Math.floor((mx-lW)/cellW);
    if(ri>=0&&ri<terms.length&&ci>=0&&ci<contrasts.length){
      const t=terms[ri], z=t.row[ci];
      if(tip){
        tip.style.display='block';
        tip.style.left=(e.clientX+12)+'px';tip.style.top=(e.clientY-28)+'px';
        tip.innerHTML='<b>'+t.name+'</b><br>'+t.src+' · '+t.tid+
          '<br>'+contrasts[ci].replace(/_vs_/,' vs ').replace(/_/g,' ')+
          '<br>z-score: '+(z!=null?z:'n/a');
      }
    } else if(tip){tip.style.display='none';}
  };
  canvas.onmouseleave=function(){if(tip)tip.style.display='none';};
}\
"""



# ──────────────────────────────────────────────────────────────────────────────
# Patch JS — Réseau GO hiérarchique (DAG canvas natif)
# ──────────────────────────────────────────────────────────────────────────────

GO_NETWORK_JS = """\
/* ── RÉSEAU GO HIÉRARCHIQUE ── */
(function(){

window.drawGONetwork = function(){
  if(!GO_NETWORK||!Object.keys(GO_NETWORK).length)return;
  var sel=document.getElementById('goNetContrast');
  var c=sel?sel.value:Object.keys(GO_NETWORK)[0];
  var data=GO_NETWORK[c];
  if(!data||!data.nodes||!data.nodes.length)return;

  var canvas=document.getElementById('goNetCanvas');
  if(!canvas)return;
  var dpr=devicePixelRatio||1;

  var nodes=data.nodes, edges=data.edges;
  var SRC_COL={'GO:BP':'#388bfd','GO:MF':'#3fb950','GO:CC':'#d29922'};

  // Layout hiérarchique : regrouper par level
  var levels={};
  nodes.forEach(function(n){
    if(!levels[n.level]) levels[n.level]=[];
    levels[n.level].push(n);
  });
  var maxLevel=Math.max.apply(null,nodes.map(function(n){return n.level;}));
  var maxPerLevel=Math.max.apply(null,Object.values(levels).map(function(l){return l.length;}));

  var nodeR=function(n){return 5+Math.min(n.is,50)/50*12;};
  var colW=Math.max(120,900/Math.max(maxLevel+1,1));
  var rowH=Math.max(40,600/Math.max(maxPerLevel,1));
  var PAD=40;
  var W=PAD*2+(maxLevel+1)*colW;
  var H=PAD*2+maxPerLevel*rowH;

  canvas.width=W*dpr;canvas.height=H*dpr;
  canvas.style.width=W+'px';canvas.style.height=H+'px';
  var ctx=canvas.getContext('2d');
  ctx.scale(dpr,dpr);ctx.clearRect(0,0,W,H);

  // Position des nœuds
  var pos={};
  Object.keys(levels).forEach(function(lvl){
    var arr=levels[lvl];
    arr.forEach(function(n,i){
      pos[n.id]={
        x: PAD+parseInt(lvl)*colW+colW/2,
        y: PAD+(i-(arr.length-1)/2)*rowH+H/2
      };
    });
  });

  // Arêtes
  ctx.strokeStyle='#30363d';ctx.lineWidth=1.5;
  edges.forEach(function(e){
    var a=pos[e.from],b=pos[e.to];
    if(!a||!b)return;
    ctx.beginPath();
    // Courbe de Bézier pour éviter le chevauchement
    var mx=(a.x+b.x)/2;
    ctx.moveTo(a.x,a.y);
    ctx.bezierCurveTo(mx,a.y,mx,b.y,b.x,b.y);
    ctx.stroke();
    // Flèche
    var angle=Math.atan2(b.y-a.y,b.x-a.x);
    var ar=nodeR({is:0})+3;
    ctx.beginPath();
    ctx.moveTo(b.x-ar*Math.cos(angle),b.y-ar*Math.sin(angle));
    ctx.lineTo(b.x-ar*Math.cos(angle)-6*Math.cos(angle-0.4),
               b.y-ar*Math.sin(angle)-6*Math.sin(angle-0.4));
    ctx.lineTo(b.x-ar*Math.cos(angle)-6*Math.cos(angle+0.4),
               b.y-ar*Math.sin(angle)-6*Math.sin(angle+0.4));
    ctx.closePath();ctx.fillStyle='#30363d';ctx.fill();
  });

  // Nœuds
  var maxZ=Math.max.apply(null,nodes.map(function(n){return Math.abs(n.z);})) || 0.5;
  nodes.forEach(function(n){
    var p=pos[n.id];if(!p)return;
    var r=nodeR(n);
    var col=SRC_COL[n.src]||THEME.tx2;
    // Couleur de fond = z_score (rouge=up, bleu=down)
    var t=Math.max(-1,Math.min(1,n.z/maxZ));
    var fill;
    if(t>=0){fill='rgb('+Math.round(255)+','+Math.round(255*(1-t))+','+Math.round(255*(1-t))+')';}
    else{var f=-t;fill='rgb('+Math.round(255*(1-f))+','+Math.round(255*(1-f))+',255)';}
    // Cercle rempli
    ctx.beginPath();ctx.arc(p.x,p.y,r,0,2*Math.PI);
    ctx.fillStyle=fill+'cc';ctx.fill();
    ctx.strokeStyle=col;ctx.lineWidth=2;ctx.stroke();
    // Label court
    var lbl=n.name.length>18?n.name.slice(0,16)+'\u2026':n.name;
    ctx.fillStyle=THEME.tx;ctx.font='9px sans-serif';ctx.textAlign='center';
    ctx.fillText(lbl,p.x,p.y+r+12);
    // p-value sous le label
    ctx.fillStyle=THEME.tx2;ctx.font='8px sans-serif';
    ctx.fillText('p='+n.p.toExponential(1),p.x,p.y+r+22);
  });

  // Titre
  ctx.fillStyle=THEME.tx;ctx.font='bold 11px sans-serif';ctx.textAlign='center';
  ctx.fillText('Réseau GO hiérarchique — '+c.replace(/_vs_/,' vs ').replace(/_/g,' '),W/2,20);

  // Légende
  var lgX=10,lgY=H-70;
  [['GO:BP','#388bfd'],['GO:MF','#3fb950'],['GO:CC','#d29922']].forEach(function(kv,i){
    ctx.beginPath();ctx.arc(lgX+6,lgY+i*18,6,0,2*Math.PI);
    ctx.strokeStyle=kv[1];ctx.lineWidth=2;ctx.stroke();
    ctx.fillStyle=THEME.tx2;ctx.font='9px sans-serif';ctx.textAlign='left';
    ctx.fillText(kv[0],lgX+15,lgY+i*18+3);
  });
  ctx.fillStyle=THEME.tx2;ctx.font='8px sans-serif';ctx.textAlign='left';
  ctx.fillText('Taille \u221d intersection  |  Rouge=up  Bleu=down',lgX,lgY+54);

  // Tooltip
  canvas._goNetNodes=nodes;canvas._goNetPos=pos;canvas._goNetNodeR=nodeR;
  var tip=document.getElementById('goNetTip');
  canvas.onmousemove=function(e){
    var rect=canvas.getBoundingClientRect();
    var mx=(e.clientX-rect.left)*(W/rect.width);
    var my=(e.clientY-rect.top)*(H/rect.height);
    var best=null,bestD=1e9;
    nodes.forEach(function(n){
      var p=pos[n.id];if(!p)return;
      var dx=p.x-mx,dy=p.y-my;
      var d=Math.sqrt(dx*dx+dy*dy);
      if(d<bestD){bestD=d;best=n;}
    });
    if(tip&&best&&bestD<nodeR(best)+10){
      tip.style.display='block';
      tip.style.left=(e.clientX+12)+'px';tip.style.top=(e.clientY-28)+'px';
      tip.innerHTML='<b>'+best.name+'</b><br>'+best.src+' · '+best.id+
        '<br>p='+best.p.toExponential(2)+'  z='+best.z.toFixed(3)+
        '<br>n='+best.is+' gènes  niveau='+best.level;
    } else if(tip){tip.style.display='none';}
  };
  canvas.onmouseleave=function(){if(tip)tip.style.display='none';};
};

window.initGONetwork=function(){
  var sel=document.getElementById('goNetContrast');
  if(!sel||sel.options.length)return;
  Object.keys(GO_NETWORK).forEach(function(c){
    var o=document.createElement('option');o.value=c;
    o.textContent=c.replace(/_vs_/,' vs ').replace(/_/g,' ');sel.appendChild(o);
  });
  sel.onchange=drawGONetwork;
  drawGONetwork();
};

})();\
"""

GO_NETWORK_HTML = (
    '<div class="panel">\n'
    '  <div class="ph"><h2>R\u00e9seau GO hi\u00e9rarchique</h2>'
    '<div style="display:flex;gap:8px;align-items:center;">'
    '<select id="goNetContrast" style="background:var(--bg2);border:1px solid var(--bd);'
    'color:var(--tx);border-radius:4px;padding:3px 8px;font-size:11px;"></select>'
    '<button id="goNetExportBtn" class="exp-btn" style="padding:3px 9px;font-size:10px;">&#11015; PNG</button>'
    '</div></div>\n'
    '  <div style="overflow:auto;">'
    '<canvas id="goNetCanvas" style="display:block;"></canvas></div>\n'
    '  <div id="goNetTip" style="position:fixed;display:none;background:var(--bg2);'
    'border:1px solid var(--bd);border-radius:6px;padding:6px 10px;font-size:11px;'
    'color:var(--tx);pointer-events:none;z-index:999;max-width:300px;"></div>\n'
    '</div>\n'
)


def patch_go_network_js(html):
    """Injecte drawGONetwork, initGONetwork + panel dans #gopage."""
    import re as _re

    # JS avant </script>
    pos = html.rfind('</script>')
    if pos == -1:
        print("  [warn] patch_go_network_js : </script> introuvable.")
        return html
    html = html[:pos] + "\n\n" + GO_NETWORK_JS + "\n" + html[pos:]

    # HTML : insérer avant le panel Bubble Plot
    target = '<div class="panel">\n  <div class="ph">\n    <h2>GO Enrichment'
    if target in html:
        html = html.replace(target, GO_NETWORK_HTML + target, 1)
        print("  patch_go_network_js : réseau GO injecté dans #gopage.")
    else:
        # Fallback : insérer avant <!-- HEATMAP -->
        import re as _re2
        m = _re2.search(r'(</div>)\s*\n\s*<!-- HEATMAP -->', html)
        if m:
            html = html[:m.start(1)] + '\n' + GO_NETWORK_HTML + html[m.start(1):]
            print("  patch_go_network_js : réseau GO injecté (fallback).")
        else:
            print("  [warn] patch_go_network_js : point d'insertion introuvable.")

    # Brancher initGONetwork + export dans showPage gopage via re.sub sur le monkey-patch
    html = _re.sub(
        r"(if\(typeof initGOBubble === 'function'\) initGOBubble\(\);)",
        r"\1\n      if(typeof initGONetwork === 'function') initGONetwork();"
        r"\n      var nb=document.getElementById('goNetExportBtn');"
        r"\n      if(nb) nb.onclick=function(){exportCanvas('goNetCanvas','proteogen_GO_network');};",
        html, count=1
    )
    return html



def patch_go_heatmap_js(html):
    """Injecte drawGOHeatmap() avant </script> et ajoute le panel dans #gopage."""
    import re as _re

    # JS
    pos = html.rfind('</script>')
    if pos == -1:
        print("  [warn] patch_go_heatmap_js : </script> introuvable.")
        return html
    html = html[:pos] + "\n\n" + GO_HEATMAP_JS + "\n" + html[pos:]

    # HTML panel dans #gopage — insérer entre bubble plot et heatmap terme
    # Le panel GO bubble est déjà là, on ajoute le panel heatmap juste après
    HM_HTML = (
        '<div class="panel">\n'
        '  <div class="ph"><h2>Heatmap GO cross-contrastes</h2>'
        '<div style="display:flex;gap:8px;align-items:center;">'
        '<select id="goHmSrc" style="background:var(--bg2);border:1px solid var(--bd);'
        'color:var(--tx);border-radius:4px;padding:3px 8px;font-size:11px;">'
        '<option value="all">All sources</option>'
        '<option value="GO:BP">GO:BP</option>'
        '<option value="GO:MF">GO:MF</option>'
        '<option value="GO:CC">GO:CC</option>'
        '<option value="REAC">Reactome</option>'
        '<option value="KEGG">KEGG</option>'
        '</select>'
        '<button id="goHmExportBtn" class="exp-btn" style="padding:3px 9px;font-size:10px;">&#11015; PNG</button>'
        '</div></div>\n'
        '  <div style="overflow-y:auto;max-height:580px;">'
        '<canvas id="goHmCanvas" style="display:block;"></canvas>'
        '</div>\n'
        '  <div id="goHmTip" style="position:fixed;display:none;background:var(--bg2);'
        'border:1px solid var(--bd);border-radius:6px;padding:6px 10px;font-size:11px;'
        'color:var(--tx);pointer-events:none;z-index:999;max-width:300px;"></div>\n'
        '</div>\n'
    )

    # Insérer la heatmap GO juste après l'ouverture de #gopage
    # (avant goSourcePanels et le bubble plot)
    m = _re.search(r'(id=["\x27]gopage["\x27][^>]*>)', html)
    if m:
        insert_pos = m.end()
        html = html[:insert_pos] + '\n' + HM_HTML + html[insert_pos:]
        print("  patch_go_heatmap_js : heatmap GO cross-contrastes injectée.")

    # Les boutons export/filtre goHmSrc sont branchés via initGOBubble dans QC_INIT_SCRIPT
    # Plus besoin de monkey-patch ici
    return html





# ──────────────────────────────────────────────────────────────────────────────
# Patch JS — Corrélation module-trait WGCNA
# ──────────────────────────────────────────────────────────────────────────────

MODULE_TRAIT_JS = """\
/* ── MODULE-TRAIT WGCNA ── */
function drawModuleTrait(){
  if(!MODULE_TRAIT||!Object.keys(MODULE_TRAIT).length)return;
  const canvas=document.getElementById('modulTraitCanvas');
  if(!canvas)return;

  const modules=Object.keys(MODULE_TRAIT);
  const conditions=Object.keys(MODULE_TRAIT[modules[0]].corr);
  const nR=modules.length, nC=conditions.length;
  const dpr=devicePixelRatio||1;
  const cellW=110, cellH=50, lW=90, topH=80, botH=20;
  const W=lW+nC*cellW+20, H=topH+nR*cellH+botH;
  canvas.width=W*dpr; canvas.height=H*dpr;
  canvas.style.width=W+'px'; canvas.style.height=H+'px';
  const ctx=canvas.getContext('2d');
  ctx.scale(dpr,dpr);
  ctx.clearRect(0,0,W,H);

  const MOD_COLORS={
    turquoise:'#1abc9c',blue:'#3498db',brown:'#a0522d',
    yellow:'#f1c40f',green:'#2ecc71',red:'#e74c3c',black:'#95a5a6',
    pink:'#e91e63',purple:'#9b59b6'
  };

  // Palette corrélation : Blue(-1) → White(0) → Red(+1)
  function corrColor(r){
    const t=Math.max(-1,Math.min(1,r));
    if(t>=0){
      const f=t;
      return 'rgb('+Math.round(255)+','+Math.round(255*(1-f))+','+Math.round(255*(1-f))+')';
    } else {
      const f=-t;
      return 'rgb('+Math.round(255*(1-f))+','+Math.round(255*(1-f))+',255)';
    }
  }

  // Titre
  ctx.fillStyle=THEME.tx;ctx.font='bold 11px sans-serif';ctx.textAlign='center';
  ctx.fillText('Corrélation module–trait (eigengène × condition)',lW+nC*cellW/2,18);

  // En-têtes colonnes (conditions)
  conditions.forEach((cond,ci)=>{
    const x=lW+ci*cellW+cellW/2;
    const col=COND_COLORS[cond]||THEME.tx2;
    ctx.fillStyle=col;ctx.font='bold 10px sans-serif';ctx.textAlign='center';
    const lbl=cond.replace(/Polyculture[._]?/i,'Poly').replace(/Monoculture/i,'Mono');
    // Wrap sur 2 lignes si nécessaire
    ctx.fillText(lbl,x,topH-28);
  });

  // Lignes = modules
  modules.forEach((mod,ri)=>{
    const y=topH+ri*cellH;
    const d=MODULE_TRAIT[mod];
    const modCol=MOD_COLORS[mod]||THEME.tx3;

    // Barre couleur module à gauche
    ctx.fillStyle=modCol;
    ctx.fillRect(0,y+2,6,cellH-4);

    // Label module
    ctx.fillStyle=THEME.tx;ctx.font='bold 9px sans-serif';ctx.textAlign='right';
    ctx.fillText(mod,lW-10,y+cellH/2+4);

    // Cellules
    conditions.forEach((cond,ci)=>{
      const r=d.corr[cond]||0;
      const p=d.pval[cond]||1;
      const x=lW+ci*cellW;

      // Fond coloré
      ctx.fillStyle=corrColor(r);
      ctx.fillRect(x+2,y+2,cellW-4,cellH-4);

      // Valeur r
      const textColor=Math.abs(r)>0.5?'#ffffff':'#333333';
      ctx.fillStyle=textColor;ctx.font='bold 11px sans-serif';ctx.textAlign='center';
      ctx.fillText(r.toFixed(3),x+cellW/2,y+cellH/2);

      // p-value (plus petit, en dessous)
      ctx.font='8px sans-serif';
      const pStr=p<0.001?'p<0.001':'p='+p.toFixed(3);
      const sig=p<0.05?'*':'';
      ctx.fillText(pStr+sig,x+cellW/2,y+cellH/2+13);

      // Bordure
      ctx.strokeStyle=THEME.bg3;ctx.lineWidth=0.5;
      ctx.strokeRect(x+2,y+2,cellW-4,cellH-4);
    });

    // N protéines
    ctx.fillStyle=THEME.tx3;ctx.font='8px sans-serif';ctx.textAlign='left';
    ctx.fillText('n='+d.n,4,y+cellH/2+14);
  });

  // Légende
  const lgX=lW+nC*cellW+4, lgY=topH+10;
  const lgW=16, lgH2=nR*cellH-20;
  const grad=ctx.createLinearGradient(lgX,lgY,lgX,lgY+lgH2);
  grad.addColorStop(0,'rgb(255,0,0)');
  grad.addColorStop(0.5,'rgb(255,255,255)');
  grad.addColorStop(1,'rgb(0,0,255)');
  ctx.fillStyle=grad;
  ctx.fillRect(lgX,lgY,lgW,lgH2);
  ctx.strokeStyle='#30363d';ctx.lineWidth=0.5;
  ctx.strokeRect(lgX,lgY,lgW,lgH2);
  [[0,'+1'],[0.5,'0'],[1,'-1']].forEach(([f,v])=>{
    const y2=lgY+f*lgH2;
    ctx.fillStyle=THEME.tx2;ctx.font='8px sans-serif';ctx.textAlign='left';
    ctx.fillText(v,lgX+lgW+3,y2+3);
  });
  ctx.fillStyle=THEME.tx2;ctx.font='8px sans-serif';ctx.textAlign='center';
  ctx.save();ctx.translate(lgX+lgW/2,lgY+lgH2/2);ctx.rotate(-Math.PI/2);
  ctx.fillText('r Pearson',0,0);ctx.restore();

  // Note * p<0.05
  ctx.fillStyle=THEME.tx3;ctx.font='9px sans-serif';ctx.textAlign='left';
  ctx.fillText('* p < 0.05',lW,topH+nR*cellH+14);

  // Tooltip
  canvas._mtModules=modules;canvas._mtConditions=conditions;
  canvas._mtLW=lW;canvas._mtTopH=topH;
  canvas._mtCellW=cellW;canvas._mtCellH=cellH;
  const tip=document.getElementById('modulTraitTip');
  canvas.onmousemove=function(e){
    const rect=canvas.getBoundingClientRect();
    const mx=(e.clientX-rect.left)*(W/rect.width);
    const my=(e.clientY-rect.top)*(H/rect.height);
    const ri=Math.floor((my-topH)/cellH);
    const ci=Math.floor((mx-lW)/cellW);
    if(ri>=0&&ri<modules.length&&ci>=0&&ci<conditions.length){
      const mod=modules[ri],cond=conditions[ci];
      const d=MODULE_TRAIT[mod];
      if(tip){
        tip.style.display='block';
        tip.style.left=(e.clientX+12)+'px';tip.style.top=(e.clientY-28)+'px';
        tip.innerHTML='<b>'+mod+'</b> × <b>'+cond+'</b><br>'+
          'r = '+d.corr[cond].toFixed(4)+'<br>'+
          'p = '+d.pval[cond]+'<br>'+
          'n = '+d.n+' protéines';
      }
    } else if(tip){tip.style.display='none';}
  };
  canvas.onmouseleave=function(){if(tip)tip.style.display='none';};
}\
"""

MODULE_TRAIT_HTML = (
    '<div class="panel">\n'
    '  <div class="ph"><h2>Corr\u00e9lation module\u2013trait</h2>'
    '<button id="mtExportBtn" class="exp-btn" style="padding:3px 9px;font-size:10px;">&#11015; PNG</button>'
    '</div>\n'
    '  <canvas id="modulTraitCanvas" style="display:block;width:100%;"></canvas>\n'
    '  <div id="modulTraitTip" style="position:fixed;display:none;background:var(--bg2);'
    'border:1px solid var(--bd);border-radius:6px;padding:6px 10px;font-size:11px;'
    'color:var(--tx);pointer-events:none;z-index:999;"></div>\n'
    '</div>\n'
)


def patch_module_trait_js(html):
    """Injecte drawModuleTrait() et son panel dans #wgcna."""
    import re as _re

    # JS
    pos = html.rfind('</script>')
    if pos == -1:
        print("  [warn] patch_module_trait_js : </script> introuvable.")
        return html
    html = html[:pos] + "\n\n" + MODULE_TRAIT_JS + "\n" + html[pos:]

    # HTML : insérer avant le network WGCNA dans #wgcna
    idx_wg = html.find('id="wgcna"')
    if idx_wg < 0:
        print("  [warn] patch_module_trait_js : #wgcna introuvable.")
        return html
    # Trouver la fin de #wgcna (avant <script>)
    chunk = html[idx_wg:]
    m = _re.search(r'(</div>\s*\n)\s*\n\s*<script', chunk)
    if m:
        insert_pos = idx_wg + m.start(1)
        html = html[:insert_pos] + '\n' + MODULE_TRAIT_HTML + html[insert_pos:]
        print("  patch_module_trait_js : corrélation module-trait injectée dans #wgcna.")
    else:
        print("  [warn] patch_module_trait_js : fermeture #wgcna introuvable.")

    # Brancher drawModuleTrait dans monkey-patch showPage('wgcna')
    html = _re.sub(
        r"(if\(id === 'wgcna' && typeof initWGCNANetwork === 'function'\) initWGCNANetwork\(\);)",
        r"\1\n    if(id === 'wgcna' && typeof drawModuleTrait === 'function') { "
        r"drawModuleTrait(); "
        r"var b=document.getElementById('mtExportBtn'); "
        r"if(b)b.onclick=function(){exportCanvas('modulTraitCanvas','proteogen_WGCNA_module_trait');}; }",
        html, count=1
    )
    return html





# ──────────────────────────────────────────────────────────────────────────────
# Patch JS — Hubs WGCNA sur les volcanos (individuel + comparatif)
# ──────────────────────────────────────────────────────────────────────────────

WGCNA_HUB_VOLCANO_JS = """\
/* ── WGCNA HUBS SUR VOLCANO ── */
(function(){

// Couleurs modules WGCNA (identiques à drawModuleTrait)
var MOD_COLORS = {
  turquoise:'#1abc9c', blue:'#3498db', brown:'#a0522d',
  yellow:'#f1c40f', green:'#2ecc71', red:'#e74c3c',
  black:'#95a5a6', pink:'#e91e63', purple:'#9b59b6'
};

// Monkey-patch drawVolcano pour afficher les anneaux hubs
var _origDrawVolcano = window.drawVolcano;
window.drawVolcano = function(){
  if(_origDrawVolcano) _origDrawVolcano.apply(this, arguments);
  if(!WGCNA_HUB_MAP || !Object.keys(WGCNA_HUB_MAP).length) return;

  var canvas = document.getElementById('volcCanvas');
  if(!canvas) return;
  var ctx = canvas.getContext('2d');
  var dpr = devicePixelRatio || 1;
  var W = canvas.width/dpr, H = canvas.height/dpr;

  // Récupérer le contraste actif
  var sel = document.getElementById('volcContrast');
  var c = sel ? sel.value : (CONTRASTS && CONTRASTS[0]);
  if(!c || !VOLCANO[c]) return;
  var pts = VOLCANO[c];

  // Axes et points du volcano tel qu'il vient d'être dessiné (filtre robustesse,
  // inversion du LFC) ; repli sur un recalcul si drawVolcano ne les expose pas.
  var lW=60, rW=20, tH=36, bH=44, PW=W-lW-rW, PH=H-tH-bH;
  var toX, toY;
  if(canvas._sx && canvas._sy && canvas._pts){
    pts = canvas._pts; toX = canvas._sx; toY = canvas._sy;
  } else {
    var allD = pts.map(function(p){return p.d;}).filter(function(v){return v!=null;});
    var allLP = pts.map(function(p){return p.lp;}).filter(function(v){return v!=null;});
    if(!allD.length) return;
    var dMin=Math.min.apply(null,allD), dMax=Math.max.apply(null,allD);
    var pad=(dMax-dMin)*0.05; dMin-=pad; dMax+=pad;
    var lpMax=Math.max.apply(null,allLP)*1.1||4;
    toX = function(d){return lW+(d-dMin)/(dMax-dMin)*PW;};
    toY = function(lp){return tH+PH*(1-lp/lpMax);};
  }

  // Dessiner les anneaux hubs
  pts.forEach(function(p){
    if(!p.name && !p.Genes) return;
    var hub = WGCNA_HUB_MAP[p.name];
    if(!hub) return;
    if(p.d==null || p.lp==null) return;
    var col = MOD_COLORS[hub.mod] || '#fff';
    var x = toX(p.d), y = toY(p.lp);
    var r = 2.5 + hub.hub * 3; // rayon proportionnel au hub score
    ctx.beginPath(); ctx.arc(x, y, r, 0, 2*Math.PI);
    ctx.strokeStyle = col;
    ctx.lineWidth = 1.5;
    ctx.stroke();
  });

  // Légende hubs
  var modsPresent = {};
  pts.forEach(function(p){
    var hub = WGCNA_HUB_MAP[p.name];
    if(hub) modsPresent[hub.mod] = true;
  });
  var mods = Object.keys(modsPresent);
  if(!mods.length) return;
  var lgX = lW+PW+4, lgY = tH+10;
  ctx.fillStyle=THEME.tx2; ctx.font='bold 8px sans-serif'; ctx.textAlign='left';
  ctx.fillText('Hubs WGCNA', lgX, lgY);
  mods.forEach(function(mod, i){
    var col = MOD_COLORS[mod] || '#fff';
    var y2 = lgY + 14 + i*14;
    ctx.beginPath(); ctx.arc(lgX+5, y2, 5, 0, 2*Math.PI);
    ctx.strokeStyle=col; ctx.lineWidth=1.5; ctx.stroke();
    ctx.fillStyle=THEME.tx; ctx.font='8px sans-serif'; ctx.textAlign='left';
    ctx.fillText(mod, lgX+13, y2+3);
  });
};

// Monkey-patch drawVolcanoComp pour afficher les anneaux hubs
var _origDrawVolcanoComp = window.drawVolcanoComp;
window.drawVolcanoComp = function(){
  if(_origDrawVolcanoComp) _origDrawVolcanoComp.apply(this, arguments);
  if(!WGCNA_HUB_MAP || !Object.keys(WGCNA_HUB_MAP).length) return;

  var canvas = document.getElementById('volcCompCanvas');
  if(!canvas) return;
  var ctx = canvas.getContext('2d');
  var dpr = devicePixelRatio||1;
  var W=canvas.width/dpr, H=canvas.height/dpr;

  var checks = document.querySelectorAll('#volcCompChecks input:checked');
  var active=[];
  checks.forEach(function(cb){active.push(cb.value);});
  if(!active.length) return;

  // Recalculer les axes (copie de drawVolcanoComp)
  var lW=60,rW=110,tH=36,bH=44,PW=W-lW-rW,PH=H-tH-bH;
  var allD=[],allLP=[];
  active.forEach(function(c){
    (VOLCANO[c]||[]).forEach(function(p){
      if(p.d!=null) allD.push(p.d);
      if(p.lp!=null) allLP.push(p.lp);
    });
  });
  if(!allD.length) return;
  var dMin=Math.min.apply(null,allD)*1.05, dMax=Math.max.apply(null,allD)*1.05;
  var lpMax=Math.max.apply(null,allLP)*1.1||4;
  function toX(d){return lW+(d-dMin)/(dMax-dMin)*PW;}
  function toY(lp){return tH+PH*(1-lp/lpMax);}

  // Anneaux hubs sur tous les contrastes actifs
  var modsPresent={};
  active.forEach(function(c){
    (VOLCANO[c]||[]).forEach(function(p){
      var hub=WGCNA_HUB_MAP[p.name];
      if(!hub||p.d==null||p.lp==null) return;
      modsPresent[hub.mod]=true;
      var col=MOD_COLORS[hub.mod]||'#fff';
      var x=toX(p.d),y=toY(p.lp);
      var r=2.5+hub.hub*3;
      ctx.beginPath();ctx.arc(x,y,r,0,2*Math.PI);
      ctx.strokeStyle=col;ctx.lineWidth=1.5;ctx.stroke();
    });
  });
};

})();\
"""


def patch_wgcna_hub_volcano_js(html):
    """Injecte les monkey-patches volcano + volcanoComp pour afficher les hubs WGCNA."""
    pos = html.rfind('</script>')
    if pos == -1:
        print("  [warn] patch_wgcna_hub_volcano_js : </script> introuvable.")
        return html
    html = html[:pos] + "\n\n" + WGCNA_HUB_VOLCANO_JS + "\n" + html[pos:]
    print("  patch_wgcna_hub_volcano_js : hubs WGCNA sur volcanos injectés.")
    return html



# ──────────────────────────────────────────────────────────────────────────────
# Patch — PCA : score plot + loading plot interactif (onglet QC / PCA)
# ──────────────────────────────────────────────────────────────────────────────
PCA_LOAD_HTML = """
  <div class="panel" id="pcaLoadPanel" style="margin-top:14px;">
    <div class="ph">
      <h2>PCA — samples and the proteins that drive them</h2>
      <div style="display:flex;align-items:center;gap:8px;">
        <span style="font-size:10px;color:var(--tx2);" id="pcaLoadInfo"></span>
        <button class="exp-btn" onclick="exportCanvas('pcaLoadCanvas','proteogen_PCA_loadings')" style="padding:3px 9px;font-size:10px;">⬇ PNG</button>
      </div>
    </div>
    <div style="font-size:11px;color:var(--tx2);margin:2px 0 8px;">
      Same PCA as the Excel figure (Deimos, standardised imputed data): a protein on the right of
      the loading plot is more abundant in the samples on the right of the score plot. Circled =
      driving proteins (most extreme loadings per direction). Hover for details, click a protein to
      find it in the volcano.
    </div>
    <div id="pcaLoadLegend" style="display:flex;flex-wrap:wrap;gap:10px;font-size:11px;margin-bottom:6px;"></div>
    <div class="row2">
      <div style="position:relative;width:100%;height:420px;"><canvas id="pcaLoadScores"></canvas></div>
      <div style="position:relative;width:100%;height:420px;"><canvas id="pcaLoadCanvas"></canvas></div>
    </div>
    <div id="pcaDrivers" style="display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:10px;margin-top:10px;font-size:11px;"></div>
    <div class="tip" id="pcaLoadTip"></div>
  </div>
"""

PCA_LOAD_JS = r"""
/* ── PCA loading plot (PCA de Deimos : PCA_LOAD) ── */
function _plColor(grp){
  if(!grp) return null;
  if(window.COND_COLORS && COND_COLORS[grp]) return COND_COLORS[grp];
  var m=/^Higher in (.+)$/.exec(grp);
  if(m && window.COND_COLORS && COND_COLORS[m[1]]) return COND_COLORS[m[1]];
  return m ? (grp.indexOf(m[1])>=0 ? '#e74c3c' : '#3498db') : (THEME.tx2||'#888');
}
function _plDark(c){            // couleurs pastel illisibles en texte : assombries
  var m=/^#?([0-9a-f]{6})$/i.exec(String(c||'')); if(!m) return c;
  var n=parseInt(m[1],16), r=(n>>16)&255, g=(n>>8)&255, b=n&255, k=0.62;
  return 'rgb('+Math.round(r*k)+','+Math.round(g*k)+','+Math.round(b*k)+')';
}
function _plSetup(id){
  var c=document.getElementById(id); if(!c) return null;
  var W=c.parentElement.offsetWidth||560, H=c.parentElement.offsetHeight||420, dpr=devicePixelRatio||1;
  c.width=W*dpr; c.height=H*dpr; c.style.width=W+'px'; c.style.height=H+'px';
  var ctx=c.getContext('2d'); ctx.setTransform(dpr,0,0,dpr,0,0);
  return {c:c, ctx:ctx, W:W, H:H};
}
function _plScale(vals, lo, hi){
  var mn=Math.min.apply(null,vals), mx=Math.max.apply(null,vals);
  var pad=(mx-mn)*0.07||1; mn-=pad; mx+=pad;
  return function(v){ return lo+(v-mn)/(mx-mn)*(hi-lo); };
}
function _plFrame(o, pad, sx, sy, xl, yl, title){
  var ctx=o.ctx;
  ctx.fillStyle=THEME.bg2; ctx.fillRect(0,0,o.W,o.H);
  ctx.strokeStyle=THEME.bd2; ctx.lineWidth=0.8; ctx.setLineDash([3,3]);
  ctx.beginPath(); ctx.moveTo(sx(0),pad.t); ctx.lineTo(sx(0),o.H-pad.b); ctx.stroke();
  ctx.beginPath(); ctx.moveTo(pad.l,sy(0)); ctx.lineTo(o.W-pad.r,sy(0)); ctx.stroke();
  ctx.setLineDash([]);
  ctx.fillStyle=THEME.tx2; ctx.font='11px sans-serif'; ctx.textAlign='center';
  ctx.fillText(xl, (pad.l+o.W-pad.r)/2, o.H-8);
  ctx.save(); ctx.translate(13,(pad.t+o.H-pad.b)/2); ctx.rotate(-Math.PI/2); ctx.fillText(yl,0,0); ctx.restore();
  ctx.fillStyle=THEME.tx; ctx.font='bold 12px sans-serif'; ctx.textAlign='left';
  ctx.fillText(title, pad.l, 13);
}
function _plFind(name){
  var s=document.getElementById('volcSearch');
  if(s){ s.value=name; }
  if(typeof showPage==='function') showPage('volcano');
  if(typeof drawVolcano==='function') drawVolcano();
}
window.drawPCALoad=function(){
  if(typeof PCA_LOAD==='undefined' || !PCA_LOAD || !PCA_LOAD.proteins){
    var pn=document.getElementById('pcaLoadPanel'); if(pn) pn.style.display='none'; return;
  }
  var D=PCA_LOAD, pad={l:52,r:14,t:22,b:40};
  var vx=D.var[0]!=null?' ('+D.var[0]+'%)':'', vy=D.var[1]!=null?' ('+D.var[1]+'%)':'';
  // A. scores
  var A=_plSetup('pcaLoadScores'); if(!A) return;
  var sxa=_plScale(D.scores.map(function(p){return p.x;}), pad.l, A.W-pad.r);
  var sya=_plScale(D.scores.map(function(p){return p.y;}), A.H-pad.b, pad.t);
  _plFrame(A, pad, sxa, sya, 'PC1'+vx, 'PC2'+vy, 'A. Score plot — samples');
  D.scores.forEach(function(p){
    var col=(window.COND_COLORS&&COND_COLORS[p.c])||THEME.tx3;
    A.ctx.beginPath(); A.ctx.arc(sxa(p.x),sya(p.y),6,0,Math.PI*2);
    A.ctx.fillStyle=col; A.ctx.fill(); A.ctx.strokeStyle=THEME.bg2; A.ctx.lineWidth=1.5; A.ctx.stroke();
    A.ctx.fillStyle=THEME.tx3; A.ctx.font='8px sans-serif'; A.ctx.textAlign='left';
    A.ctx.fillText(p.s, sxa(p.x)+7, sya(p.y)-5);
  });
  A.c._pts=D.scores; A.c._sx=sxa; A.c._sy=sya;
  // B. loadings
  var B=_plSetup('pcaLoadCanvas'); if(!B) return;
  var sx=_plScale(D.proteins.map(function(p){return p.x;}), pad.l, B.W-pad.r);
  var sy=_plScale(D.proteins.map(function(p){return p.y;}), B.H-pad.b, pad.t);
  _plFrame(B, pad, sx, sy, 'Loading on PC1', 'Loading on PC2', 'B. Loading plot — proteins');
  var ctx=B.ctx;
  D.proteins.forEach(function(p){ if(p.grp) return;
    ctx.fillStyle=THEME.bg4||'#bbb'; ctx.fillRect(sx(p.x)-1, sy(p.y)-1, 2.2, 2.2); });
  D.proteins.forEach(function(p){ if(!p.grp) return;
    ctx.beginPath(); ctx.arc(sx(p.x),sy(p.y),2.4,0,Math.PI*2); ctx.fillStyle=_plColor(p.grp); ctx.fill(); });
  ctx.font='bold 9px sans-serif';
  var placed=[], cx0=sx(0), cy0=sy(0);
  D.proteins.filter(function(p){ return p.drv; }).forEach(function(p){
    var x=sx(p.x), y=sy(p.y);
    ctx.beginPath(); ctx.arc(x,y,5,0,Math.PI*2); ctx.strokeStyle=THEME.tx; ctx.lineWidth=1.1; ctx.stroke();
    // étiquette vers l'intérieur du nuage (jamais coupée par le bord), décalée si elle
    // chevauche une étiquette déjà posée
    var right = x > cx0, w = ctx.measureText(p.g).width, h = 10;
    var lx = right ? x - 8 - w : x + 8, ly = y + 3, tries = 0;
    function hit(){ return placed.some(function(b){ return lx < b.x+b.w && lx+w > b.x && ly-h < b.y && ly > b.y-h; }); }
    while(hit() && tries < 12){ ly += (y > cy0 ? -1 : 1) * (h + 1); tries++; }
    placed.push({x:lx, y:ly, w:w});
    ctx.strokeStyle=THEME.bd; ctx.lineWidth=0.5;
    if(Math.abs(ly-3-y) > 2){ ctx.beginPath(); ctx.moveTo(x,y); ctx.lineTo(right?lx+w:lx, ly-3); ctx.stroke(); }
    ctx.fillStyle=_plDark(_plColor(p.grp)||THEME.tx2); ctx.textAlign='left';
    ctx.fillText(p.g, lx, ly);
  });
  B.c._pts=D.proteins; B.c._sx=sx; B.c._sy=sy;
  var lg=document.getElementById('pcaLoadLegend');
  if(lg){
    var seen={}, h='';
    D.scores.forEach(function(p){ if(seen[p.c]) return; seen[p.c]=1;
      h+='<span><span style="display:inline-block;width:10px;height:10px;border-radius:50%;background:'+
         ((window.COND_COLORS&&COND_COLORS[p.c])||'#999')+';margin-right:4px;vertical-align:-1px;"></span>'+p.c+'</span>'; });
    h+='<span style="color:var(--tx2);"><span style="display:inline-block;width:8px;height:8px;background:'+(THEME.bg4||'#bbb')+
       ';margin-right:4px;"></span>'+D.grey_label+'</span>';
    h+='<span style="color:var(--tx2);">proteins coloured by the condition where they are most abundant'+
       (D.proteins.some(function(p){return /^Higher in /.test(p.grp);})?' (volcano rule)':'')+'</span>';
    lg.innerHTML=h;
  }
  var info=document.getElementById('pcaLoadInfo');
  if(info) info.textContent=D.proteins.length+' proteins drawn ('+D.n_grey_shown+'/'+D.n_grey+' '+D.grey_label.toLowerCase()+')';
  // tooltips + clic
  var tt=document.getElementById('pcaLoadTip');
  function nearest(c, e){
    var r=c.getBoundingClientRect(), mx=e.clientX-r.left, my=e.clientY-r.top, best=null, bd=1e9;
    c._pts.forEach(function(p){ var dx=c._sx(p.x)-mx, dy=c._sy(p.y)-my, d=dx*dx+dy*dy; if(d<bd){bd=d;best=p;} });
    return bd<64 ? best : null;
  }
  B.c.onmousemove=function(e){
    var p=nearest(B.c,e);
    if(!p){ tt.style.display='none'; B.c.style.cursor='default'; return; }
    B.c.style.cursor='pointer';
    tt.innerHTML='<div class="tg">'+p.g+'</div><div class="tl">'+p.n+'</div>'+
      (p.d?'<div class="tl">'+p.d+'</div>':'')+
      '<div class="tl">'+(p.grp||D.grey_label)+'</div>'+
      '<div class="tl">PC1 '+p.x+' · PC2 '+p.y+'</div>'+
      (p.drv?'<div class="tl"><b>driver</b> '+p.drv+'</div>':'');
    tt.style.display='block'; tt.style.left=(e.clientX+14)+'px'; tt.style.top=(e.clientY-10)+'px';
  };
  B.c.onmouseleave=function(){ tt.style.display='none'; };
  B.c.onclick=function(e){ var p=nearest(B.c,e); if(p) _plFind(p.n); };
  A.c.onmousemove=function(e){
    var r=A.c.getBoundingClientRect(), mx=e.clientX-r.left, my=e.clientY-r.top, best=null, bd=1e9;
    A.c._pts.forEach(function(p){ var dx=A.c._sx(p.x)-mx, dy=A.c._sy(p.y)-my, d=dx*dx+dy*dy; if(d<bd){bd=d;best=p;} });
    if(best && bd<100){ tt.innerHTML='<div class="tg">'+best.s+'</div><div class="tl">'+best.c+'</div>';
      tt.style.display='block'; tt.style.left=(e.clientX+14)+'px'; tt.style.top=(e.clientY-10)+'px'; }
    else tt.style.display='none';
  };
  A.c.onmouseleave=function(){ tt.style.display='none'; };
  // tableau des protéines motrices
  var box=document.getElementById('pcaDrivers');
  if(box){
    var byName={}; D.proteins.forEach(function(p){ byName[p.n]=p; });
    var html='';
    ['PC1+','PC1-','PC2+','PC2-'].forEach(function(d){
      var lst=(D.drivers||{})[d]||[]; if(!lst.length) return;
      var side=(D.sides||{})[d]||[];
      html+='<div><div style="font-weight:700;margin-bottom:3px;">'+d+(side.length?' <span style="color:var(--tx2);font-weight:400;">→ '+side.join(', ')+'</span>':'')+'</div>';
      lst.forEach(function(n,i){ var p=byName[n]||{g:n,d:''};
        html+='<div class="pl-drv" data-n="'+n+'" style="cursor:pointer;color:'+(p.grp?_plDark(_plColor(p.grp)):'var(--tx2)')+';white-space:nowrap;overflow:hidden;text-overflow:ellipsis;" title="'+(p.d||'').replace(/"/g,'&quot;')+'">'+
          (i+1)+'. <b>'+p.g+'</b> <span style="color:var(--tx2);">'+(p.d||'')+'</span></div>'; });
      html+='</div>';
    });
    box.innerHTML=html;
    box.querySelectorAll('.pl-drv').forEach(function(el){ el.onclick=function(){ _plFind(el.getAttribute('data-n')); }; });
  }
};
"""


def patch_pca_loadings(html):
    """Ajoute le score plot + loading plot interactif sous la PCA de l'onglet QC et le
    redessine à chaque ouverture de l'onglet. Idempotent."""
    import re as _re
    if 'id="pcaLoadPanel"' in html:
        return html
    i = html.find('id="scatterTip"')
    # fermeture du row2 PCA/scatter : '</div>' à 2 espaces (le panel scatter ferme à 4)
    j = html.find('\n  </div>', i) if i > 0 else -1
    if j > 0:
        html = html[:j + len('\n  </div>')] + '\n' + PCA_LOAD_HTML + html[j + len('\n  </div>'):]
    else:
        print("  [warn] patch_pca_loadings : emplacement introuvable, panneau non injecté.")
        return html
    pos = html.rfind('</script>')
    if pos == -1:
        print("  [warn] patch_pca_loadings : </script> introuvable.")
        return html
    html = html[:pos] + "\n\n" + PCA_LOAD_JS + "\n" + html[pos:]
    html, n = _re.subn(
        r"(if\(id === 'gopage' && typeof initGOBubble === 'function'\) initGOBubble\(\);)",
        r"\1\n    if(id === 'qcpage' && typeof drawPCALoad === 'function') setTimeout(drawPCALoad, 60);",
        html, count=1)
    if not n:
        html = html.replace("if(id==='qcpage')initQC();",
                            "if(id==='qcpage'){initQC();setTimeout(drawPCALoad,60);}", 1)
    print("  patch_pca_loadings : score plot + loading plot injectés dans #qcpage.")
    return html


def patch_volcano_comp_js(html):
    """Injecte le volcano comparatif et branche initVolcanoComp dans showPage."""
    pos = html.rfind('</script>')
    if pos == -1:
        print("  [warn] patch_volcano_comp_js : </script> introuvable.")
        return html
    html = html[:pos] + "\n\n" + DRAW_VOLCANO_COMP_JS + "\n" + html[pos:]

    # Brancher dans monkey-patch showPage — chercher la ligne gopage
    import re as _re
    html = _re.sub(
        r"(if\(id === 'gopage' && typeof initGOBubble === 'function'\) initGOBubble\(\);)",
        r"\1\n    if(id === 'volcano' && typeof initVolcanoComp === 'function') initVolcanoComp();",
        html, count=1
    )
    print("  patch_volcano_comp_js : volcano comparatif injecté.")
    return html


# ──────────────────────────────────────────────────────────────────────────────
# Patch JS — Ranked abundance + CV plot + panneau À propos
# ──────────────────────────────────────────────────────────────────────────────

DRAW_RANKED_CV_JS = """\
/* ── RANKED ABUNDANCE ── */
function drawRankedAbundance(){
  const canvas=document.getElementById('rankedCanvas');
  if(!canvas||!RANKED_DATA||!RANKED_DATA.points||!RANKED_DATA.points.length)return;
  const pts=RANKED_DATA.points;
  const N=RANKED_DATA.n_total||pts.length;  // N total réel pour les axes
  const dpr=devicePixelRatio||1;
  const lW=60,rW=20,tH=36,bH=44,PW=600,PH=300;
  const W=lW+PW+rW,H=tH+PH+bH;
  canvas.width=W*dpr;canvas.height=H*dpr;
  canvas.style.width=W+'px';canvas.style.height=H+'px';
  const ctx=canvas.getContext('2d');
  ctx.scale(dpr,dpr);
  ctx.clearRect(0,0,W,H);

  const vMin=RANKED_DATA.vmin,vMax=RANKED_DATA.vmax;
  function toX(r){return lW+(r-1)/(N-1)*PW;}
  function toY(v){return tH+PH*(1-(v-vMin)/(vMax-vMin));}

  // Grille
  ctx.strokeStyle=THEME.bg3;ctx.lineWidth=1;
  for(let v=Math.ceil(vMin);v<=vMax;v+=2){
    const y=toY(v);
    ctx.beginPath();ctx.moveTo(lW,y);ctx.lineTo(lW+PW,y);ctx.stroke();
    ctx.fillStyle=THEME.tx2;ctx.font='8px sans-serif';ctx.textAlign='right';
    ctx.fillText(v,lW-4,y+3);
  }
  [0.1,0.25,0.5,0.75,0.9].forEach(f=>{
    const x=lW+f*PW;
    ctx.beginPath();ctx.moveTo(x,tH);ctx.lineTo(x,tH+PH);ctx.stroke();
    ctx.fillStyle=THEME.tx2;ctx.font='8px sans-serif';ctx.textAlign='center';
    ctx.fillText(Math.round(f*N),x,tH+PH+12);
  });

  // Titre et axes
  ctx.fillStyle=THEME.tx;ctx.font='bold 11px sans-serif';ctx.textAlign='center';
  ctx.fillText('Ranked protein abundance ('+N+' protéines)',lW+PW/2,18);
  ctx.fillStyle=THEME.tx2;ctx.font='9px sans-serif';
  ctx.fillText('Rang (intensité décroissante)',lW+PW/2,tH+PH+28);
  ctx.fillStyle=THEME.tx2;ctx.save();ctx.translate(12,tH+PH/2);ctx.rotate(-Math.PI/2);
  ctx.fillText('log\\u2082 LFQ (moyenne)',0,0);ctx.restore();

  // Courbe dégradée — pts sous-échantillonnés avec rang réel dans p.r
  for(let i=0;i<pts.length-1;i++){
    const p=pts[i],pn=pts[i+1];
    const f=1-p.r/(N-1);
    const r=Math.round(f*220+35*(1-f));
    const b=Math.round((1-f)*220+35*f);
    ctx.strokeStyle='rgb('+r+',80,'+b+')';
    ctx.lineWidth=1.5;
    ctx.beginPath();ctx.moveTo(toX(p.r),toY(p.v));
    ctx.lineTo(toX(pn.r),toY(pn.v));ctx.stroke();
  }

  // Annotations top 5 et bottom 5
  const annot=[...pts.slice(0,5),...pts.slice(-5)];
  annot.forEach((p,i)=>{
    const x=toX(p.r),y=toY(p.v);
    const isTop=i<5;
    ctx.fillStyle=isTop?'#c0392b':'#2980b9';
    ctx.beginPath();ctx.arc(x,y,4,0,2*Math.PI);ctx.fill();
    if(p.g){
      ctx.fillStyle='#333';ctx.font='bold 8px sans-serif';
      ctx.textAlign=isTop?'left':'right';
      ctx.fillText(p.g.slice(0,12),x+(isTop?6:-6),y+(isTop?-6:10));
    }
  });

  // Tooltip
  const tip=document.getElementById('rankedTip');
  canvas.onmousemove=function(e){
    const rect=canvas.getBoundingClientRect();
    const mx=(e.clientX-rect.left)*(W/rect.width);
    const rank=Math.round((mx-lW)/PW*(N-1))+1;
    const idx=Math.max(0,Math.min(rank-1,pts.length-1));
    const p=pts[idx];
    if(tip&&mx>=lW&&mx<=lW+PW){
      tip.style.display='block';
      tip.style.left=(e.clientX+12)+'px';tip.style.top=(e.clientY-28)+'px';
      tip.innerHTML='<b>'+(p.g||p.n||'—')+'</b><br>Rang '+p.r+
        '<br>'+p.v.toFixed(3)+' log\\u2082 LFQ';
    }
  };
  canvas.onmouseleave=function(){if(tip)tip.style.display='none';};
}

/* ── CV PLOT ── */
function drawCVPlot(){
  const canvas=document.getElementById('cvCanvas');
  if(!canvas||!CV_DATA||!Object.keys(CV_DATA).length)return;
  const sel=document.getElementById('cvCond');
  const cond=sel?sel.value:Object.keys(CV_DATA)[0];
  const d=CV_DATA[cond];
  if(!d||!d.pts)return;

  const dpr=devicePixelRatio||1;
  const lW=55,rW=20,tH=36,bH=44,PW=500,PH=300;
  const W=lW+PW+rW,H=tH+PH+bH;
  canvas.width=W*dpr;canvas.height=H*dpr;
  canvas.style.width=W+'px';canvas.style.height=H+'px';
  const ctx=canvas.getContext('2d');
  ctx.scale(dpr,dpr);
  ctx.clearRect(0,0,W,H);

  const xMin=Math.min(...d.pts.map(p=>p.x));
  const xMax=Math.max(...d.pts.map(p=>p.x));
  const yMax=Math.min(Math.max(...d.pts.map(p=>p.y)),100);
  function toX(v){return lW+(v-xMin)/(xMax-xMin)*PW;}
  function toY(v){return tH+PH*(1-Math.min(v,yMax)/yMax);}

  // Grille
  ctx.strokeStyle=THEME.bg3;ctx.lineWidth=1;
  [0,20,40,60,80,100].forEach(cv=>{
    if(cv>yMax)return;
    const y=toY(cv);
    ctx.beginPath();ctx.moveTo(lW,y);ctx.lineTo(lW+PW,y);ctx.stroke();
    ctx.fillStyle=THEME.tx2;ctx.font='8px sans-serif';ctx.textAlign='right';
    ctx.fillText(cv+'%',lW-4,y+3);
  });

  // Ligne médiane CV
  const medY=toY(d.median);
  ctx.strokeStyle='#e67e22';ctx.lineWidth=1.5;ctx.setLineDash([5,3]);
  ctx.beginPath();ctx.moveTo(lW,medY);ctx.lineTo(lW+PW,medY);ctx.stroke();
  ctx.setLineDash([]);
  ctx.fillStyle='#e67e22';ctx.font='bold 9px sans-serif';ctx.textAlign='left';
  ctx.fillText('médiane '+d.median+'%',lW+4,medY-4);

  // Points
  const col=COND_COLORS[cond]||'#4a90d9';
  d.pts.forEach(p=>{
    ctx.beginPath();ctx.arc(toX(p.x),toY(p.y),2.5,0,2*Math.PI);
    ctx.fillStyle=col+'99';ctx.fill();
  });

  // Titre + axes
  ctx.fillStyle=THEME.tx;ctx.font='bold 11px sans-serif';ctx.textAlign='center';
  ctx.fillText('CV intra-condition — '+cond+' ('+d.n+' prot.)',lW+PW/2,18);
  ctx.fillStyle=THEME.tx2;ctx.font='9px sans-serif';
  ctx.fillText('Intensité log\\u2082 LFQ moyenne',lW+PW/2,tH+PH+28);
  ctx.fillStyle=THEME.tx2;ctx.save();ctx.translate(12,tH+PH/2);ctx.rotate(-Math.PI/2);
  ctx.fillText('CV (%)',0,0);ctx.restore();

  // Tooltip
  const tip=document.getElementById('cvTip');
  canvas.onmousemove=function(e){
    const rect=canvas.getBoundingClientRect();
    const mx=(e.clientX-rect.left)*(W/rect.width);
    const my=(e.clientY-rect.top)*(H/rect.height);
    let best=null,bestD=1e9;
    d.pts.forEach(p=>{
      const dx=toX(p.x)-mx,dy=toY(p.y)-my;
      const dist=Math.sqrt(dx*dx+dy*dy);
      if(dist<bestD){bestD=dist;best=p;}
    });
    if(tip&&best&&bestD<14){
      tip.style.display='block';
      tip.style.left=(e.clientX+12)+'px';tip.style.top=(e.clientY-28)+'px';
      tip.innerHTML='<b>'+(best.g||'—')+'</b><br>Intensité: '+best.x+
        '<br>CV: '+best.y.toFixed(1)+'%';
    } else if(tip){tip.style.display='none';}
  };
  canvas.onmouseleave=function(){if(tip)tip.style.display='none';};
}
function initCVPlot(){
  const sel=document.getElementById('cvCond');
  if(!sel||sel.options.length)return;
  Object.keys(CV_DATA).forEach(c=>{
    const o=document.createElement('option');o.value=c;o.textContent=c;sel.appendChild(o);
  });
  sel.onchange=drawCVPlot;
  drawCVPlot();
}

/* ── PANNEAU À PROPOS ── */
function renderAbout(){
  const el=document.getElementById('aboutPanel');
  if(!el||!ABOUT_DATA)return;
  const d=ABOUT_DATA;
  let html='<div style="display:grid;grid-template-columns:1fr 1fr;gap:14px;">';
  // Génération
  html+='<div class="panel"><div class="ph"><h2>Génération</h2></div>';
  html+='<p style="font-size:11px;color:var(--tx2);">Date : <b style="color:var(--tx);">'+d.generated_at+'</b></p>';
  // Fichiers sources (dédupliqués : stats/go/umap peuvent pointer le même .xlsx)
  html+='<table style="width:100%;border-collapse:collapse;font-size:10px;margin-top:8px;">';
  html+='<tr style="color:var(--tx2);border-bottom:1px solid var(--bd);">';
  html+='<th style="text-align:left;padding:3px 6px;">Fichier</th>';
  html+='<th style="text-align:right;padding:3px 6px;">Taille</th>';
  html+='<th style="text-align:right;padding:3px 6px;">MD5</th></tr>';
  var _seen={};
  Object.entries(d.files).forEach(([k,f])=>{
    if(!f)return;
    var key=f.name+'|'+f.md5;
    if(_seen[key])return;        // évite le doublon (même fichier)
    _seen[key]=true;
    html+='<tr style="border-bottom:1px solid var(--bd);">';
    html+='<td style="padding:3px 6px;color:var(--tx);">'+f.name+'</td>';
    html+='<td style="padding:3px 6px;text-align:right;color:var(--tx2);">'+f.size_kb+' KB</td>';
    html+='<td style="padding:3px 6px;text-align:right;font-family:monospace;color:var(--bl);">'+f.md5+'</td></tr>';
  });
  html+='</table></div>';
  // Paramètres
  html+='<div class="panel"><div class="ph"><h2>Param\\u00e8tres d\\u0027analyse</h2></div>';
  const p=d.params;
  const rows=[
    ['Prot\u00e9ines totales', p.n_proteins],
    ['\u00c9chantillons', p.n_samples],
    ['Conditions', p.n_conditions],
    ['Contrastes', p.n_contrasts],
  ];
  // Seuils choisis (volcanos + ANOVA/heatmap), si disponibles
  if(p.volcano_p!==undefined){
    rows.push(['Seuil Volcanos', p.volcano_p_type+' < '+p.volcano_p+'  |  ratio \u2265 '+p.volcano_ratio]);
  }
  if(p.anova_p!==undefined){
    rows.push(['Seuil ANOVA/Heatmap', p.anova_p_type+' < '+p.anova_p]);
  }
  html+='<table style="width:100%;border-collapse:collapse;font-size:11px;">';
  rows.forEach(([k,v])=>{
    html+='<tr style="border-bottom:1px solid var(--bd);">';
    html+='<td style="padding:4px 6px;color:var(--tx2);">'+k+'</td>';
    html+='<td style="padding:4px 6px;font-weight:700;color:var(--tx);">'+v+'</td></tr>';
  });
  html+='</table>';
  html+='<div style="margin-top:10px;font-size:10px;color:var(--tx2);">Contrastes : ';
  html+=d.contrasts.map(c=>'<span style="display:inline-block;background:var(--bg);border:1px solid var(--bd);border-radius:4px;padding:1px 6px;margin:2px;font-size:9px;">'+c.replace(/_vs_/,' vs ').replace(/_/g,' ')+'</span>').join('');
  html+='</div></div></div>';
  el.innerHTML=html;
}\
"""


INIT_GUARD_JS = """\
/* ── GUARD INIT + réimplémentation renderGO en canvas natif ── */
(function(){

  window.renderGO = function(contrast){
    var c=contrast||(typeof currentGOContrast!=='undefined'?currentGOContrast:null)||(CONTRASTS&&CONTRASTS[0]);
    // Mettre à jour currentGOContrast pour éviter que l'ancien initGO réinitialise
    if(typeof currentGOContrast !== 'undefined') currentGOContrast = c;
    if(!c||!GO_DATA||!GO_DATA[c])return;
    var terms=(typeof goInvertActive!=='undefined'&&goInvertActive)
      ? GO_DATA[c].map(function(t){return Object.assign({},t,{z_score:-(t.z_score||0)});})
      : GO_DATA[c];
    var srcColors={'GO:BP':'#388bfd','GO:MF':'#3fb950','GO:CC':'#d29922',
                   'REAC':'#9b59b6','KEGG':'#e67e22'};
    var srcTitles={'GO:BP':'GO:BP','GO:MF':'GO:MF','GO:CC':'GO:CC',
                   'REAC':'Reactome','KEGG':'KEGG'};

    // Panels par source
    var panelsDiv=document.getElementById('goSourcePanels');
    if(panelsDiv){
      panelsDiv.innerHTML='';
      // Nombre variable de sources (3 à 5) -> flex-wrap plutôt que grille fixe 3 col.
      panelsDiv.style.display='flex';
      panelsDiv.style.flexWrap='wrap';
      panelsDiv.style.gap='14px';
      // N'afficher que les sources réellement présentes pour ce contraste
      var srcOrder=['GO:BP','GO:MF','GO:CC','REAC','KEGG'];
      var presentSrc=srcOrder.filter(function(src){
        return terms.some(function(t){return t.source===src;});
      });
      presentSrc.forEach(function(src){
        var st=terms.filter(function(t){return t.source===src;})
                    .sort(function(a,b){return a.p_value-b.p_value;}).slice(0,10);
        if(!st.length)return;
        var col=srcColors[src]||THEME.tx3;
        var title=srcTitles[src]||src;
        var maxZ=Math.max.apply(null,st.map(function(t){return Math.abs(t.z_score);}));
        var rows=st.map(function(t){
          var pct=Math.abs(t.z_score)/maxZ*100;
          var bc=t.z_score>=0?'#e74c3c':'#3498db';
          var nm=t.term_name.length>30?t.term_name.slice(0,28)+'\u2026':t.term_name;
          var ps=t.p_value<0.001?t.p_value.toExponential(1):'\u00b1'+t.p_value.toFixed(2);
          return '<tr style="border-bottom:1px solid var(--bd);">'+
            '<td style="padding:3px 6px;font-size:10px;color:var(--tx2);max-width:180px;">'+nm+'</td>'+
            '<td style="padding:3px 6px;width:120px;"><div style="height:10px;width:'+pct+'%;background:'+bc+';border-radius:2px;min-width:2px;"></div></td>'+
            '<td style="padding:3px 6px;font-size:10px;color:'+col+';text-align:right;white-space:nowrap;">'+ps+'</td></tr>';
        }).join('');
        var p=document.createElement('div');p.className='panel';p.style.flex='1';
        p.style.minWidth='240px';
        p.innerHTML='<div class="ph"><h2 style="color:'+col+';">'+title+'</h2></div>'+
          '<table style="width:100%;border-collapse:collapse;"><thead><tr style="border-bottom:1px solid var(--bd);">'+
          '<th style="padding:3px 6px;text-align:left;font-size:9px;color:var(--tx2);">Term</th>'+
          '<th style="padding:3px 6px;font-size:9px;color:var(--tx2);">z-score</th>'+
          '<th style="padding:3px 6px;text-align:right;font-size:9px;color:var(--tx2);">p-value</th>'+
          '</tr></thead><tbody>'+rows+'</tbody></table>';
        panelsDiv.appendChild(p);
      });
    }

    // Bar chart Z-score
    var barDiv=document.getElementById('goZChartReplace');
    if(!barDiv){
      barDiv=document.createElement('div');barDiv.id='goZChartReplace';
      barDiv.className='panel';barDiv.style.marginBottom='14px';
      if(panelsDiv&&panelsDiv.parentNode) panelsDiv.parentNode.insertBefore(barDiv,panelsDiv.nextSibling);
    }
    // Vider complètement avant de reconstruire (changement de contraste)
    barDiv.innerHTML='';
    var sorted=terms.slice().sort(function(a,b){return b.z_score-a.z_score;});
    var N=Math.min(sorted.length,20);
    var dpr=devicePixelRatio||1;
    var lW=280,rW=60,tH=44,barH=28,PW=460,bH=40;
    var W=lW+PW+rW,H=tH+N*barH+bH;
    var cv=document.createElement('canvas');cv.id='goZCanvasNative';
    cv.width=W*dpr;cv.height=H*dpr;cv.style.cssText='display:block;width:100%;max-width:'+W+'px;';
    var ctx=cv.getContext('2d');ctx.scale(dpr,dpr);ctx.clearRect(0,0,W,H);
    var maxZ=Math.max.apply(null,sorted.map(function(t){return Math.abs(t.z_score);})) || 0.5;
    var scale=PW*0.44/maxZ;
    var x0=lW+PW/2;
    // Grille verticale
    ctx.strokeStyle=THEME.bg3;ctx.lineWidth=1;
    var step=maxZ>0.4?0.2:0.1;
    for(var gv=-maxZ;gv<=maxZ+0.001;gv+=step){
      gv=Math.round(gv*100)/100;
      var gx=x0+gv*scale;
      ctx.beginPath();ctx.moveTo(gx,tH);ctx.lineTo(gx,tH+N*barH);ctx.stroke();
      ctx.fillStyle=THEME.tx2;ctx.font='9px sans-serif';ctx.textAlign='center';
      ctx.fillText(gv.toFixed(2),gx,tH+N*barH+16);
    }
    // Ligne zéro
    ctx.strokeStyle=THEME.tx3;ctx.lineWidth=2;
    ctx.beginPath();ctx.moveTo(x0,tH-6);ctx.lineTo(x0,tH+N*barH+6);ctx.stroke();
    // Titre
    ctx.fillStyle=THEME.tx;ctx.font='bold 12px sans-serif';ctx.textAlign='center';
    ctx.fillText('Z-score par terme  —  rouge = up · bleu = down',lW+PW/2,24);
    // Barres et labels
    sorted.slice(0,N).forEach(function(t,i){
      var y=tH+i*barH;
      var z=t.z_score;
      var bc=z>=0?'#e74c3c':'#3498db';
      var bW=Math.abs(z)*scale;
      var bX=z>=0?x0:x0-bW;
      // Fond léger de la ligne
      if(i%2===0){ctx.fillStyle='rgba(255,255,255,0.02)';ctx.fillRect(0,y,W,barH);}
      // Barre
      ctx.fillStyle=bc+'dd';ctx.fillRect(bX,y+4,bW,barH-8);
      // Label terme (à gauche)
      var nm=t.term_name.length>38?t.term_name.slice(0,36)+'\u2026':t.term_name;
      ctx.fillStyle=THEME.tx;ctx.font='10px sans-serif';ctx.textAlign='right';
      ctx.fillText(nm,lW-8,y+barH/2+3);
      // Badge source (à droite)
      var sc=srcColors[t.source]||THEME.tx3;
      ctx.fillStyle=sc+'33';
      ctx.beginPath();
      ctx.roundRect ? ctx.roundRect(lW+PW+4,y+6,46,barH-12,3) :
                      ctx.rect(lW+PW+4,y+6,46,barH-12);
      ctx.fill();
      ctx.fillStyle=sc;ctx.font='bold 8px sans-serif';ctx.textAlign='center';
      ctx.fillText(t.source.replace('GO:',''),lW+PW+27,y+barH/2+3);
      // Valeur z au bout de la barre
      ctx.fillStyle=bc;ctx.font='bold 9px sans-serif';
      ctx.textAlign=z>=0?'left':'right';
      var valX=z>=0?bX+bW+3:bX-3;
      ctx.fillText(z.toFixed(3),valX,y+barH/2+3);
    });
    ctx.fillStyle=THEME.tx2;ctx.font='10px sans-serif';ctx.textAlign='center';
    ctx.fillText('Z-score (positif = up-regulated)',lW+PW/2,tH+N*barH+30);
    barDiv.innerHTML='<div class="ph"><h2>Z-score par terme \u2014 rouge=up \u00b7 bleu=down</h2>'+
      '<button id="goZExportBtn" class="exp-btn" style="font-size:9px;padding:2px 7px;">\u2b07 PNG</button></div>';
    barDiv.appendChild(cv);
    var eb=document.getElementById('goZExportBtn');
    if(eb) eb.onclick=function(){exportCanvas('goZCanvasNative','proteogen_GO_zscore');};
  };

  var _goInitDone = false;
  window.initGO=function(){
    // Recréer les boutons si goBtns est vide (une seule fois)
    var wrap=document.getElementById('goBtns');
    var needsInit = wrap && wrap.children.length === 0;
    if(needsInit){
      CONTRASTS.forEach(function(c,i){
        var btn=document.createElement('button');
        btn.className='cbtn'+(i===0?' active':'');
        var parts=c.split('_vs_');
        btn.textContent=parts[0].replace(/_/g,' ')+' vs '+
                        (parts[1]||'').replace(/_/g,' ');
        btn.dataset.c=c;
        btn.onclick=function(){
          document.querySelectorAll('#goBtns .cbtn').forEach(function(b){b.classList.remove('active');});
          btn.classList.add('active');
          renderGO(c);
          // Synchroniser bubble plot et réseau GO
          var bblSel=document.getElementById('goBubbleContrast');
          if(bblSel){bblSel.value=c;if(typeof drawGOBubble==='function')drawGOBubble();
                     if(typeof renderGOTable==='function')renderGOTable();}
          var netSel=document.getElementById('goNetContrast');
          if(netSel){netSel.value=c;if(typeof drawGONetwork==='function')drawGONetwork();}
        };
        wrap.appendChild(btn);
      });
    }
    // Ne rappeler renderGO qu'au premier init
    if(!_goInitDone){
      _goInitDone = true;
      if(typeof currentGOContrast!=='undefined'&&currentGOContrast) renderGO(currentGOContrast);
      else renderGO(CONTRASTS&&CONTRASTS[0]);
    }
  };

  // Re-exécuter les initialisations critiques
  ['initDepGrid','initProtTable','initOverview'].forEach(function(fn){
    try{ if(typeof window[fn]==='function') window[fn](); }catch(e){ console.warn('Init guard:',fn,e.message); }
  });

  // Forcer protContrast si vide
  var sel=document.getElementById('protContrast');
  if(sel&&sel.options.length===0&&typeof CONTRASTS!=='undefined'){
    CONTRASTS.forEach(function(c){var o=document.createElement('option');o.value=c;
      o.textContent=c.replace(/_vs_/g,' vs ').replace(/_/g,' ');sel.appendChild(o);});
    if(typeof renderProtTable==='function') renderProtTable();
  }
})();
"""

def patch_ranked_cv_about_js(html):
    """Injecte drawRankedAbundance(), drawCVPlot()/initCVPlot(), renderAbout(),
    renderQCReport() et la recherche globale avant la dernière </script>.
    """
    QC_REPORT_JS = """\
/* ── QC REPORT ── */
function renderQCReport(){
  const el=document.getElementById('qcReportPanel');
  if(!el||!QC_REPORT)return;
  const d=QC_REPORT;
  const S={'OK':'#3fb950','WARN':'#d29922','FAIL':'#f85149'};
  const SB={'OK':'#3fb95022','WARN':'#d2992222','FAIL':'#f8514922'};
  let html='';
  // Bandeau résumé global
  const sm=d.summary;
  const gs=sm.global_status;
  html+='<div style="display:flex;align-items:center;gap:12px;padding:10px 14px;'+
        'background:'+SB[gs]+';border:1px solid '+S[gs]+';border-radius:6px;margin-bottom:14px;">'+
        '<span style="font-size:20px;">'+(gs==='OK'?'✓':gs==='WARN'?'⚠':'✗')+'</span>'+
        '<div><b style="color:'+S[gs]+';font-size:13px;">Statut global : '+gs+'</b>'+
        '<div style="font-size:11px;color:var(--tx2);margin-top:2px;">'+
        sm.n_ok+' OK &nbsp;'+sm.n_warn+' WARN &nbsp;'+sm.n_fail+' FAIL</div></div></div>';
  // Sections
  html+='<div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(300px,1fr));gap:10px;">';
  d.sections.forEach(function(sec){
    html+='<div class="panel"><div class="ph"><h2>'+sec.title+'</h2></div>';
    html+='<table style="width:100%;border-collapse:collapse;font-size:11px;">';
    sec.metrics.forEach(function(m){
      html+='<tr style="border-bottom:1px solid var(--bd);">'+
        '<td style="padding:5px 6px;color:var(--tx2);">'+m.label+'</td>'+
        '<td style="padding:5px 6px;font-weight:700;color:var(--tx);">'+m.value+
        (m.unit?' <span style="font-weight:400;color:var(--tx2);font-size:10px;">'+m.unit+'</span>':'')+
        '</td>'+
        '<td style="padding:5px 6px;text-align:center;">'+
        '<span style="display:inline-block;padding:1px 8px;border-radius:10px;font-size:10px;font-weight:700;'+
        'background:'+SB[m.status]+';color:'+S[m.status]+';">'+m.status+'</span></td>'+
        '<td style="padding:5px 6px;font-size:10px;color:var(--tx2);">'+
        (m.detail||'')+'</td></tr>';
    });
    html+='</table></div>';
  });
  html+='</div>';
  el.innerHTML=html;
}\
"""

    GLOBAL_SEARCH_JS = """\
/* ── RECHERCHE GLOBALE ── */
(function(){
  var _gsInput=null;
  function buildGlobalSearch(){
    if(document.getElementById('globalSearchInput'))return;
    // Créer la barre de recherche dans le header/nav
    var nav=document.querySelector('nav')||document.querySelector('header');
    if(!nav)return;
    var wrapper=document.createElement('div');
    wrapper.style.cssText='display:inline-flex;align-items:center;gap:6px;margin-left:16px;position:relative;';
    wrapper.innerHTML=
      '<input id="globalSearchInput" type="text" placeholder="Rechercher un gène / accession..." '+
      'style="background:var(--bg2);border:1px solid var(--bd);color:var(--tx);border-radius:20px;'+
      'padding:4px 12px;font-size:11px;width:220px;outline:none;" autocomplete="off">'+
      '<div id="globalSearchResults" style="display:none;position:absolute;top:28px;left:0;'+
      'background:var(--bg2);border:1px solid var(--bd);border-radius:6px;width:380px;'+
      'max-height:320px;overflow-y:auto;z-index:9999;box-shadow:0 4px 16px rgba(0,0,0,.4);"></div>';
    nav.appendChild(wrapper);
    _gsInput=document.getElementById('globalSearchInput');
    _gsInput.addEventListener('input',debounce(runGlobalSearch,250));
    _gsInput.addEventListener('keydown',function(e){
      if(e.key==='Escape'){closeGlobalSearch();}
    });
    document.addEventListener('click',function(e){
      if(!wrapper.contains(e.target))closeGlobalSearch();
    });
  }

  function debounce(fn,ms){var t;return function(){clearTimeout(t);t=setTimeout(fn,ms);};}

  function closeGlobalSearch(){
    var r=document.getElementById('globalSearchResults');
    if(r){r.style.display='none';r.innerHTML='';}
  }

  function runGlobalSearch(){
    var q=(_gsInput.value||'').toLowerCase().trim();
    var res=document.getElementById('globalSearchResults');
    if(!res)return;
    if(q.length<2){res.style.display='none';res.innerHTML='';return;}

    var hits=[];

    // Volcano / Comparaison (VOLCANO contient tous les contrastes)
    Object.entries(VOLCANO||{}).forEach(function(e){
      var contrast=e[0],pts=e[1];
      pts.forEach(function(p){
        if((p.Genes||'').toLowerCase().includes(q)||(p.name||'').toLowerCase().includes(q)){
          hits.push({section:'Volcano',contrast:contrast,label:(p.Genes||p.name),
            detail:'LFC='+p.d+' p='+p.p, page:'volcano',
            action:function(){showPage('volcano');}});
        }
      });
    });

    // Heatmap (WGCNA_ROWS)
    (WGCNA_ROWS||[]).forEach(function(r){
      if((r.g||'').toLowerCase().includes(q)){
        hits.push({section:'WGCNA',contrast:r.mod,label:r.g,
          detail:'HubScore='+r.hub, page:'wgcna',
          action:function(){showPage('wgcna');}});
      }
    });

    // Intersections UpSet
    (INTERSECTIONS||[]).forEach(function(r){
      if((r.g||'').toLowerCase().includes(q)||(r.pg||'').toLowerCase().includes(q)){
        hits.push({section:'Intersections',contrast:'',label:(r.g||r.pg),
          detail:'Nb contrastes='+r.nb, page:'intersect',
          action:function(){showPage('intersect');}});
      }
    });

    // GO terms
    Object.entries(GO_DATA||{}).forEach(function(e){
      var contrast=e[0],terms=e[1];
      terms.forEach(function(t){
        if((t.term_name||'').toLowerCase().includes(q)){
          hits.push({section:'GO',contrast:contrast,label:t.term_name,
            detail:'p='+t.p_value, page:'gopage',
            action:function(){showPage('gopage');}});
        }
      });
    });

    // Dédupliquer et limiter à 30
    var seen=new Set();
    hits=hits.filter(function(h){
      var k=h.section+'|'+h.label;
      if(seen.has(k))return false;
      seen.add(k);return true;
    }).slice(0,30);

    if(!hits.length){
      res.innerHTML='<div style="padding:10px 14px;color:var(--tx2);font-size:11px;">Aucun résultat pour "'+q+'"</div>';
      res.style.display='block';
      return;
    }

    var COL={'Volcano':'#388bfd','WGCNA':'#3fb950','Intersections':'#bc8cff','GO':'#d29922'};
    var html='<div style="padding:6px 10px;font-size:10px;color:var(--tx2);border-bottom:1px solid var(--bd);">'+
      hits.length+' résultat'+(hits.length>1?'s':'')+' pour "'+q+'"</div>';
    hits.forEach(function(h, i){
      var col=COL[h.section]||THEME.tx3;
      html+='<div class="gs-hit" data-idx="'+i+'" style="padding:7px 12px;cursor:pointer;border-bottom:1px solid var(--bd);'+
        'display:flex;gap:10px;align-items:center;">'+
        '<span style="min-width:80px;font-size:9px;font-weight:700;padding:2px 6px;border-radius:10px;'+
        'background:'+col+'22;color:'+col+'">'+h.section+'</span>'+
        '<div><div style="font-size:11px;font-weight:700;color:var(--tx);">'+h.label+'</div>'+
        '<div style="font-size:10px;color:var(--tx2);">'+(h.contrast?h.contrast+' — ':'')+h.detail+'</div></div>'+
        '</div>';
    });
    res.innerHTML=html;
    res.style.display='block';

    // Attacher les clics ET hover après injection
    res.querySelectorAll('.gs-hit').forEach(function(el,i){
      el.addEventListener('mouseover',function(){el.style.background='var(--bg)';});
      el.addEventListener('mouseout', function(){el.style.background='';});
      el.addEventListener('click',function(){
        hits[i].action();
        closeGlobalSearch();
        _gsInput.value='';
      });
    });
  }

  document.addEventListener('DOMContentLoaded',buildGlobalSearch);
  // Fallback si DOMContentLoaded déjà passé
  if(document.readyState==='complete'||document.readyState==='interactive'){
    setTimeout(buildGlobalSearch,100);
  }
})();\
"""

    pos = html.rfind('</script>')
    if pos == -1:
        print("  [warn] patch_ranked_cv_about_js : </script> introuvable.")
        return html
    inject = "\n\n" + DRAW_RANKED_CV_JS + "\n\n" + QC_REPORT_JS + "\n\n" + GLOBAL_SEARCH_JS + "\n\n" + INIT_GUARD_JS + "\n"
    html = html[:pos] + inject + html[pos:]
    print("  patch_ranked_cv_about_js : ranked + CV + about + QC report + recherche globale injectés.")
    return html


# Bloc HTML pour les nouvelles figures dans l'onglet QC + panneau about dans overview
RANKED_CV_HTML = """\
<div class="row2">
  <div class="panel">
    <div class="ph"><h2>Ranked protein abundance</h2><button class="exp-btn" onclick="exportCanvas('rankedCanvas','proteogen_ranked')" style="padding:3px 9px;font-size:10px;">&#11015; PNG</button></div>
    <canvas id="rankedCanvas" style="display:block;width:100%;"></canvas>
    <div id="rankedTip" style="position:fixed;display:none;background:var(--bg2);border:1px solid var(--bd);border-radius:6px;padding:6px 10px;font-size:11px;color:var(--tx);pointer-events:none;z-index:999;"></div>
  </div>
  <div class="panel">
    <div class="ph"><h2>CV intra-condition</h2><div style="display:flex;gap:6px;align-items:center;"><select id="cvCond" style="background:var(--bg2);border:1px solid var(--bd);color:var(--tx);border-radius:4px;padding:3px 8px;font-size:11px;"></select><button class="exp-btn" onclick="exportCanvas('cvCanvas','proteogen_CV_'+document.getElementById('cvCond').value)" style="padding:3px 9px;font-size:10px;">&#11015; PNG</button></div></div>
    <canvas id="cvCanvas" style="display:block;width:100%;"></canvas>
    <div id="cvTip" style="position:fixed;display:none;background:var(--bg2);border:1px solid var(--bd);border-radius:6px;padding:6px 10px;font-size:11px;color:var(--tx);pointer-events:none;z-index:999;"></div>
  </div>
</div>\
"""

ABOUT_HTML = """\
<div class="panel" style="margin-bottom:14px;">
  <div class="ph"><h2>&#8505; À propos de ce dashboard</h2></div>
  <div id="aboutPanel"></div>
</div>\
"""

# Palette de couleurs conditions : correspond aux couleurs pastel du TIFF R/pheatmap.
# L'ordre de fallback suit l'index de CONDITIONS ; le matching par nom prend la priorité.
COND_COLORS_JS = """\
// COND_COLORS déclaré sur window pour portée globale garantie
// (remplace const qui serait limité au script en cas de crash partiel)
window.COND_COLORS = window.COND_COLORS || {};
// 12 teintes distinctes (les 6 premières inchangées) : au-delà de 6 conditions, la
// palette bouclait et deux conditions partageaient la même couleur.
var _COND_PALETTE=['#f5e99a','#e8928a','#c3b8e8','#8ecfc9','#f0b87a','#a8d8a8',
                   '#7fb3d5','#d4a5c9','#b5cf6b','#f4a6c6','#c49c94','#9c9ede'];
(CONDITIONS||[]).forEach((c,i)=>{
  if(c.match(/Monoculture/i))            window.COND_COLORS[c]='#8ecfc9';
  else if(c.match(/Polyculture[._]?1/i)) window.COND_COLORS[c]='#f5e99a';
  else if(c.match(/Polyculture[._]?2/i)) window.COND_COLORS[c]='#c3b8e8';
  else if(c.match(/Polyculture[._]?3/i)) window.COND_COLORS[c]='#e8928a';
  else window.COND_COLORS[c]=_COND_PALETTE[i%_COND_PALETTE.length];
});\
"""

# Nouvelle fonction drawHeatmap :
#   • Palette Blue→White→Red, échelle ±4 (identique au TIFF)
#   • En-têtes de condition en blocs colorés pleine hauteur
#   • Sidebar cluster avec numéro en texte blanc
#   • Séparateurs horizontaux entre clusters
#   • Légende Z-score dégradée à droite
#   • Fond blanc, texte sombre (rendu proche du TIFF R)
DRAW_HEATMAP_JS = """\
function buildCondLegend(){
  const el=document.getElementById('condLegend');
  if(!el)return;
  el.innerHTML='';
  CONDITIONS.forEach(cond=>{
    const col=COND_COLORS[cond]||THEME.tx3;
    const span=document.createElement('span');
    span.style.cssText='display:inline-flex;align-items:center;gap:4px;font-size:10px;';
    span.innerHTML='<span style="display:inline-block;width:10px;height:10px;border-radius:2px;background:'+col+';"></span>'+
      '<span>'+cond.replace(/Polyculture[._]?/i,'Poly').replace(/Monoculture/i,'Mono')+'</span>';
    el.appendChild(span);
  });
}
function drawHeatmap(){
  const clF=document.getElementById('hmCluster').value;
  const nMax=parseInt(document.getElementById('hmN').value);
  const srt=document.getElementById('hmSort').value;
  const search=(document.getElementById('hmSearch').value||'').toLowerCase().trim();
  let data=[...HEATMAP];
  if(clF!=='all')data=data.filter(r=>r.cl===clF);
  if(search)data=data.filter(r=>r.g.toLowerCase().includes(search));
  data=srt==='q'?data.sort((a,b)=>a.q-b.q):data.sort((a,b)=>a.cl.localeCompare(b.cl)||a.q-b.q);
  data=data.slice(0,nMax);
  document.getElementById('hmInfo').textContent=data.length+' protéines';
  // Guard : aucune protéine significative (ex: 2 conditions, pas d'ANOVA)
  if(!data.length){
    const c=document.getElementById('hmCanvas');
    if(c){const ctx=c.getContext('2d');c.width=400;c.height=80;
      ctx.fillStyle=THEME.tx2;ctx.font='13px sans-serif';ctx.textAlign='center';
      ctx.fillText('Aucune protéine significative à afficher',200,45);}
    return;
  }

  const nR=data.length,nC=SAMPLE_COLS.length;
  const cW=22,cH=8,lW=120,lH=130,clW=18,lgW=80;
  const W=clW+lW+nC*cW+lgW+30,H=lH+nR*cH+60;
  const canvas=document.getElementById('hmCanvas');
  const dpr=devicePixelRatio||1;
  canvas.width=W*dpr;canvas.height=H*dpr;
  canvas.style.width=W+'px';canvas.style.height=H+'px';
  const ctx=canvas.getContext('2d');
  ctx.scale(dpr,dpr);
  ctx.fillStyle=THEME.bg2;ctx.fillRect(0,0,W,H);

  // Palette Blue->White->Red, echelle -4..+4 (identique TIFF R)
  function zColor(v){
    const clamped=Math.max(-4,Math.min(4,typeof v==='number'?v:0));
    if(clamped>=0){
      const f=clamped/4;
      return'rgb(255,'+Math.round(255*(1-f))+','+Math.round(255*(1-f))+')';
    } else {
      const f=-clamped/4;
      return'rgb('+Math.round(255*(1-f))+','+Math.round(255*(1-f))+',255)';
    }
  }

  // Sidebar cluster — généré dynamiquement selon les clusters présents
  // (le nombre de clusters dépend du paramètre choisi dans le pipeline).
  const _clPalette=['#5B8FF9','#F6BD16','#5AD8A6','#E8684A','#9270CA',
                    '#FF9D4D','#269A99','#FF99C3','#6DC8EC','#FF6B6B'];
  const CLC={'NA':THEME.tx3};
  const CLText={'NA':'NA'};
  (function(){
    var seen={};
    HEATMAP.forEach(function(r){var c=r.cl; if(c&&c!=='NA')seen[c]=true;});
    var keys=Object.keys(seen).sort();
    keys.forEach(function(k,i){
      CLC[k]=_clPalette[i%_clPalette.length];
      // 'Cluster_4' -> 'Cl.4'
      var m=String(k).match(/(\\d+)$/);
      CLText[k]='Cl.'+(m?m[1]:(i+1));
    });
  })();

  // Titre
  const totalN=HEATMAP.length;
  ctx.fillStyle=THEME.tx;ctx.font='bold 11px sans-serif';ctx.textAlign='center';
  ctx.fillText(
    'Analyse par Clusters - Protéines Significatives (ANOVA, n='+totalN+')',
    (clW+lW+nC*cW)/2, 18
  );

  // En-têtes de condition : blocs colorés pleins (style TIFF)
  let xCursor=clW+lW;
  CONDITIONS.forEach(cond=>{
    const cols=COND_MAP[cond]||[];
    const condW=cols.length*cW;
    const col=COND_COLORS[cond]||'#cccccc';
    ctx.fillStyle=col;
    ctx.fillRect(xCursor,lH-28,condW,22);
    ctx.fillStyle='#222222';ctx.font='bold 9px sans-serif';ctx.textAlign='center';
    ctx.fillText(
      cond.replace(/Polyculture[._]?/i,'Poly').replace(/Monoculture/i,'Mono'),
      xCursor+condW/2, lH-12
    );
    // Séparateur vertical entre groupes
    if(xCursor>clW+lW){
      ctx.strokeStyle='rgba(255,255,255,0.7)';ctx.lineWidth=1.5;
      ctx.beginPath();ctx.moveTo(xCursor,lH-28);ctx.lineTo(xCursor,lH+nR*cH);ctx.stroke();
    }
    xCursor+=condW;
  });

  // Labels colonnes (numéro de réplique, inclinés)
  SAMPLE_COLS.forEach((col,i)=>{
    ctx.save();
    ctx.translate(clW+lW+i*cW+cW/2,lH-32);
    ctx.rotate(-Math.PI/3);
    ctx.fillStyle='#444444';ctx.font='7px sans-serif';ctx.textAlign='right';
    ctx.fillText(col.replace(/^.*_(\\d+)$/,'$1'),0,0);
    ctx.restore();
  });

  // Cellules Z-score
  data.forEach((row,ri)=>{
    const y=lH+ri*cH;
    // Barre latérale cluster
    ctx.fillStyle=CLC[row.cl]||THEME.tx3;
    ctx.fillRect(0,y,clW-2,cH-0.5);
    ctx.fillStyle='#ffffff';ctx.font='bold 6px sans-serif';ctx.textAlign='center';
    ctx.fillText(CLText[row.cl]||'',clW/2,y+cH-1.5);
    // Nom du gène
    ctx.fillStyle=THEME.tx;ctx.font='9px sans-serif';ctx.textAlign='right';
    ctx.fillText(row.g.slice(0,16),clW+lW-5,y+cH-1.5);
    // Valeurs Z-score
    row.v.forEach((val,ci)=>{
      ctx.fillStyle=zColor(val);
      ctx.fillRect(clW+lW+ci*cW,y,cW-0.5,cH-0.5);
    });
  });

  // Séparateurs horizontaux entre clusters
  let prevCl=null;
  data.forEach((row,ri)=>{
    if(prevCl!==null&&row.cl!==prevCl){
      const y=lH+ri*cH;
      ctx.strokeStyle=THEME.bg2;ctx.lineWidth=2;
      ctx.beginPath();ctx.moveTo(0,y);ctx.lineTo(clW+lW+nC*cW,y);ctx.stroke();
    }
    prevCl=row.cl;
  });

  // Légende Z-score (dégradé vertical, droite)
  const lgX=clW+lW+nC*cW+10;
  const lgBarH=120,lgY=lH;
  const grad=ctx.createLinearGradient(lgX,lgY,lgX,lgY+lgBarH);
  grad.addColorStop(0,'rgb(255,0,0)');
  grad.addColorStop(0.5,'rgb(255,255,255)');
  grad.addColorStop(1,'rgb(0,0,255)');
  ctx.fillStyle=grad;
  ctx.fillRect(lgX,lgY,14,lgBarH);
  ctx.strokeStyle=THEME.bd2;ctx.lineWidth=0.5;
  ctx.strokeRect(lgX,lgY,14,lgBarH);
  ctx.fillStyle=THEME.tx2;ctx.font='8px sans-serif';ctx.textAlign='left';
  [[0,4],[0.25,2],[0.5,0],[0.75,-2],[1,-4]].forEach(([f,v])=>{
    const ty=lgY+f*lgBarH;
    ctx.fillText(v,lgX+17,ty+3);
  });
  ctx.fillStyle=THEME.tx2;ctx.font='bold 9px sans-serif';ctx.textAlign='center';
  ctx.save();ctx.translate(lgX+7,lgY+lgBarH/2);ctx.rotate(-Math.PI/2);
  ctx.fillText('Z-score',0,0);ctx.restore();
}\
"""


# ──────────────────────────────────────────────────────────────────────────────
# QC REPORT — métriques de qualité calculées côté Python
# ──────────────────────────────────────────────────────────────────────────────
QC_NA_WARN  = 0.20
QC_NA_FAIL  = 0.40
QC_R_WARN   = 0.95
QC_R_FAIL   = 0.90
QC_CV_WARN  = 20.0
QC_IMP_WARN = 0.30

def _qc_status(val, warn_thr, fail_thr, higher_is_bad=True):
    if higher_is_bad:
        if val >= fail_thr: return "FAIL"
        if val >= warn_thr: return "WARN"
    else:
        if val <= fail_thr: return "FAIL"
        if val <= warn_thr: return "WARN"
    return "OK"


def build_qc_report(stats_path, df_comp, sample_cols, cond_map):
    """Calcule les métriques QC : NA rates, corrélations, CV, imputation."""
    from itertools import combinations as _comb

    cond_to_cols = {}
    for col, cond in cond_map.items():
        if col in df_comp.columns:
            cond_to_cols.setdefault(cond, []).append(col)

    sections = []
    all_statuses = []

    # ── Section 1 : Valeurs manquantes ───────────────────────────────────────
    metrics_na = []
    try:
        df_brut = pd.read_excel(stats_path, sheet_name="raw_data")
        lfq_cols = [c for c in df_brut.columns if "LFQ" in str(c)]
        if lfq_cols:
            na_rates = df_brut[lfq_cols].isna().mean()
            mean_na = float(na_rates.mean())
            max_na  = float(na_rates.max())
            max_col = str(na_rates.idxmax()).replace("LFQ.intensity.", "")
            s_mean = _qc_status(mean_na, QC_NA_WARN, QC_NA_FAIL)
            s_max  = _qc_status(max_na,  QC_NA_WARN, QC_NA_FAIL)
            all_statuses += [s_mean, s_max]
            metrics_na.append({"label": "Taux NA moyen (global)",
                                "value": round(mean_na*100,1), "unit": "%",
                                "status": s_mean, "detail": ""})
            metrics_na.append({"label": "Taux NA max (echantillon)",
                                "value": round(max_na*100,1), "unit": "%",
                                "status": s_max, "detail": max_col})
            n_quant = [(col, int((df_comp[col]>0).sum()))
                       for col in sample_cols if col in df_comp.columns]
            min_n = min(n for _, n in n_quant)
            max_n = max(n for _, n in n_quant)
            min_col = next(col for col, n in n_quant if n == min_n)
            s_q = "OK" if min_n > len(df_comp)*0.7 else "WARN"
            all_statuses.append(s_q)
            metrics_na.append({"label": "Proteines quantifiees min/max",
                                "value": str(min_n)+" / "+str(max_n), "unit": "prot.",
                                "status": s_q, "detail": "min: "+min_col})
    except Exception as e:
        metrics_na.append({"label": "raw_data", "value": "N/A", "unit": "",
                            "status": "WARN", "detail": str(e)[:60]})
    sections.append({"title": "Valeurs manquantes", "metrics": metrics_na})

    # ── Section 2 : Corrélations inter-réplicats ──────────────────────────────
    metrics_r = []
    for cond, cols in cond_to_cols.items():
        if len(cols) < 2:
            continue
        rs = []
        for c1, c2 in _comb(cols, 2):
            sub = df_comp[[c1,c2]].dropna()
            sub = sub[(sub[c1]>0)&(sub[c2]>0)]
            if len(sub) > 1:
                rs.append(float(np.corrcoef(sub[c1], sub[c2])[0,1]))
        if not rs:
            continue
        min_r  = round(min(rs), 4)
        mean_r = round(float(np.mean(rs)), 4)
        s = _qc_status(min_r, QC_R_WARN, QC_R_FAIL, higher_is_bad=False)
        all_statuses.append(s)
        n_w = sum(1 for r in rs if r < QC_R_WARN)
        metrics_r.append({"label": cond,
                           "value": str(mean_r)+" (min "+str(min_r)+")",
                           "unit": "r Pearson", "status": s,
                           "detail": str(n_w)+" paires <"+str(QC_R_WARN) if n_w else ""})
    sections.append({"title": "Correlations inter-replicats", "metrics": metrics_r})

    # ── Section 3 : CV ────────────────────────────────────────────────────────
    metrics_cv = []
    for cond, cols in cond_to_cols.items():
        if len(cols) < 2:
            continue
        sub = df_comp[cols].replace(0, np.nan)
        cv  = (sub.std(axis=1)/sub.mean(axis=1)*100).dropna()
        med = round(float(cv.median()),1)
        pct = round(float((cv>QC_CV_WARN).mean()*100),1)
        s = _qc_status(pct, 5.0, 15.0)
        all_statuses.append(s)
        metrics_cv.append({"label": cond, "value": med, "unit": "% CV median",
                            "status": s,
                            "detail": str(pct)+"% prot. CV>"+str(QC_CV_WARN)+"%"})
    sections.append({"title": "Coefficient de variation (intra-condition)", "metrics": metrics_cv})

    # ── Section 4 : Imputation ────────────────────────────────────────────────
    metrics_imp = []
    if "imputed" in df_comp.columns:
        # La colonne 'imputed' peut être VRAI/FAUX (texte, format R), booléenne
        # ou 0/1. On normalise en booléen avant de compter.
        # NB : tester `dtype == object` ne suffit pas. À partir de pandas 2.1
        # (infer_string) et par défaut en pandas 3.0, une colonne de texte a le
        # dtype `str` et non `object` : le test échouait, la branche numérique
        # transformait "VRAI"/"FAUX" en NaN puis en 0, et le dashboard affichait
        # 0 % d'imputation alors que num_NAs disait le contraire.
        imp_col = df_comp["imputed"]
        if pd.api.types.is_bool_dtype(imp_col):
            n_imp = int(imp_col.sum())
        elif pd.api.types.is_numeric_dtype(imp_col):
            n_imp = int(pd.to_numeric(imp_col, errors="coerce").fillna(0).astype(bool).sum())
        else:
            n_imp = int(imp_col.astype(str).str.strip().str.upper().isin(
                ["VRAI", "TRUE", "1", "OUI", "YES"]).sum())
        n_tot = int(len(df_comp))
        rate  = round(n_imp/n_tot, 4) if n_tot else 0.0
        s = _qc_status(rate, QC_IMP_WARN, 0.50)
        all_statuses.append(s)
        metrics_imp.append({"label": "Proteines avec imputation",
                             "value": round(rate*100,1), "unit": "%",
                             "status": s, "detail": str(n_imp)+"/"+str(n_tot)})
    if "num_NAs" in df_comp.columns:
        mna = round(float(df_comp["num_NAs"].mean()),2)
        # Le seuil doit suivre la taille du plan : 2,83 NA/protéine, c'est 6 % de
        # manquants sur 47 échantillons (bon) mais 47 % sur 6 (mauvais). On juge
        # donc sur la PART de manquants, et on garde le nombre absolu affiché.
        n_samp = len(sample_cols or [])
        if n_samp:
            pct_na = round(mna / n_samp * 100, 1)
            s2 = _qc_status(pct_na, 10.0, 25.0)
            det = str(pct_na) + "% des valeurs, " + str(n_samp) + " echantillons"
        else:
            s2 = "OK" if mna < 2 else "WARN"
            det = ""
        all_statuses.append(s2)
        metrics_imp.append({"label": "NA moyen par proteine",
                             "value": mna, "unit": "NA/prot.", "status": s2, "detail": det})
    if metrics_imp:
        sections.append({"title": "Imputation", "metrics": metrics_imp})

    n_ok   = all_statuses.count("OK")
    n_warn = all_statuses.count("WARN")
    n_fail = all_statuses.count("FAIL")
    return {"sections": sections,
            "summary": {"n_ok": n_ok, "n_warn": n_warn, "n_fail": n_fail,
                        "global_status": "FAIL" if n_fail else ("WARN" if n_warn else "OK")}}



def patch_heatmap_js(html):
    """Remplace dans le HTML final :
    1. COND_COLORS : dans le script qui contient 'const COND_COLORS='
       (script applicatif original, PAS le bloc données JSON).
    2. drawHeatmap() : dans le script qui contient 'function drawHeatmap'.
    Les deux peuvent être dans des scripts différents — on les cible séparément.
    """
    import re as _re

    script_re = _re.compile(r'(<script[^>]*>)(.*?)(</script>)', _re.DOTALL)
    scripts = list(script_re.finditer(html))

    # ── 1. Patch COND_COLORS — script contenant 'const COND_COLORS=' ──────────
    cc_match = None
    for m in scripts:
        body = m.group(2)
        if 'const COND_COLORS=' in body and 'const CONTRASTS=' not in body:
            cc_match = m
            break

    if cc_match:
        body = cc_match.group(2)
        # Injecter le guard Chart.js + neutralisation initGO/renderGO au début du script
        # initGO/renderGO créent des Chart sur goZChart/goSrcChart supprimés → crash
        CHART_GUARD = (
            '/* Guard: Chart.js + COND_COLORS global + neutralisation initGO */\n'
            'if(typeof Chart==="undefined"){\n'
            '  function Chart(){};\n'
            '  Chart.defaults={color:"#8b949e",borderColor:"rgba(139,148,158,0.15)",font:{size:11}};\n'
            '  Chart.register=function(){};\n'
            '}\n'
            'if(Chart.defaults&&!Chart.defaults.font){Chart.defaults.font={size:11};}\n'
            'window.COND_COLORS=window.COND_COLORS||{};\n'
            '// initGO/renderGO utilisent goZChart/goSrcChart supprimés du DOM\n'
            '// On les neutralise avant que le bloc INIT les appelle\n'
            'window.initGO=function(){};\n'
            'window.renderGO=function(){};\n'
        )
        body = CHART_GUARD + body
        p1 = _re.compile(
            r'const COND_COLORS=\{\};.*?CONDITIONS\.forEach.*?\}\s*\);',
            _re.DOTALL
        )
        if p1.search(body):
            body = p1.sub(lambda _: COND_COLORS_JS, body, count=1)
            html = html[:cc_match.start(2)] + body + html[cc_match.end(2):]
            # Re-scanner les scripts après modification
            scripts = list(script_re.finditer(html))
            print("  patch_heatmap_js : COND_COLORS patché.")
        else:
            print("  [warn] patch_heatmap_js : pattern COND_COLORS non trouvé.")
    else:
        print("  [warn] patch_heatmap_js : script COND_COLORS introuvable.")

    # ── 2. Patch drawHeatmap — neutralisation + injection à la fin du script ──
    # Le regex de fin de fonction est fragile (accolades dans les lambdas/strings).
    # Stratégie : renommer l'ancienne fonction _origDrawHeatmap, injecter la nouvelle.
    hm_match = None
    for m in scripts:
        body = m.group(2)
        if 'function drawHeatmap' in body and 'const CONTRASTS=' not in body:
            hm_match = m
            break

    if hm_match:
        body = hm_match.group(2)
        # Renommer l'ancienne fonction pour la neutraliser
        body = body.replace('function drawHeatmap(){', 'function _origDrawHeatmap_unused(){', 1)
        # Injecter la nouvelle drawHeatmap à la fin du script
        body = body + '\n\n' + DRAW_HEATMAP_JS + '\n'
        html = html[:hm_match.start(2)] + body + html[hm_match.end(2):]
        print("  patch_heatmap_js : drawHeatmap() patché (neutralisation + injection).")
    else:
        print("  [warn] patch_heatmap_js : script drawHeatmap introuvable.")

    return html




# ──────────────────────────────────────────────────────────────────────────────
# Patch JS — Violin plot et Missing Values (onglet QC)
# ──────────────────────────────────────────────────────────────────────────────

# drawViolinPlot : distributions log2 LFQ post-imputation
#   • KDE approchée par histogramme lissé (fenêtre gaussienne simple, côté JS)
#   • Whiskers = min/max, boîte = IQR, trait médiane rouge
#   • Groupés et colorés par condition (palette pastel TIFF)
DRAW_VIOLIN_JS = """\
function drawViolinPlot(){
  if(!VIOLIN_DATA||!VIOLIN_DATA.samples)return;
  const canvas=document.getElementById('violinCanvas');
  if(!canvas)return;
  const samples=SAMPLE_COLS;
  const binCenters=VIOLIN_DATA.bin_centers;
  const nS=samples.length;
  const dpr=devicePixelRatio||1;
  const lW=110,bW=28,bPad=3,topH=26,plotH=200,botH=50,lgH=20;
  const W=lW+nS*(bW+bPad)+20, H=topH+plotH+botH+lgH;
  canvas.width=W*dpr; canvas.height=H*dpr;
  canvas.style.width=W+'px'; canvas.style.height=H+'px';
  const ctx=canvas.getContext('2d');
  ctx.scale(dpr,dpr);
  ctx.clearRect(0,0,W,H);

  const yMin=VIOLIN_DATA.vmin, yMax=VIOLIN_DATA.vmax;
  function toY(v){ return topH+plotH*(1-(v-yMin)/(yMax-yMin)); }

  // Grille et axe Y
  ctx.strokeStyle=THEME.bg3; ctx.lineWidth=1;
  for(let v=Math.ceil(yMin);v<=yMax;v+=2){
    const y=toY(v);
    ctx.beginPath(); ctx.moveTo(lW,y); ctx.lineTo(W-10,y); ctx.stroke();
    ctx.fillStyle=THEME.tx2; ctx.font='8px sans-serif'; ctx.textAlign='right';
    ctx.fillText(v, lW-4, y+3);
  }
  ctx.save(); ctx.translate(12, topH+plotH/2); ctx.rotate(-Math.PI/2);
  ctx.fillStyle='#444'; ctx.font='bold 9px sans-serif'; ctx.textAlign='center';
  ctx.fillText('log\u2082 LFQ intensity', 0, 0); ctx.restore();

  // Titre
  ctx.fillStyle='#111'; ctx.font='bold 11px sans-serif'; ctx.textAlign='center';
  ctx.fillText('Distribution des intensités LFQ par échantillon (post-imputation)',
    lW+(W-lW)/2, 18);

  // Lissage gaussien simple (sigma=1 bin)
  function smooth(hist){
    const k=[0.25,0.5,0.25];
    return hist.map((_,i)=>k.reduce((s,w,ki)=>s+w*(hist[i+ki-1]||0),0));
  }

  // Fond coloré par groupe de condition
  let xCur=lW;
  CONDITIONS.forEach(cond=>{
    const cols=(COND_MAP[cond]||[]);
    const gW=cols.length*(bW+bPad);
    ctx.fillStyle=COND_COLORS[cond]||'#ccc';
    ctx.globalAlpha=0.15; ctx.fillRect(xCur,topH,gW,plotH); ctx.globalAlpha=1;
    if(xCur>lW){
      ctx.strokeStyle='#ddd'; ctx.lineWidth=1;
      ctx.beginPath(); ctx.moveTo(xCur,topH); ctx.lineTo(xCur,topH+plotH); ctx.stroke();
    }
    ctx.fillStyle=THEME.tx; ctx.font='bold 9px sans-serif'; ctx.textAlign='center';
    ctx.fillText(
      cond.replace(/Polyculture[._]?/i,'Poly').replace(/Monoculture/i,'Mono'),
      xCur+gW/2, topH+plotH+botH+14
    );
    xCur+=gW;
  });

  // Violins
  samples.forEach((samp,si)=>{
    const d=VIOLIN_DATA.samples[samp];
    if(!d)return;
    const xC=lW+(si+0.5)*(bW+bPad);
    const col=COND_COLORS[d.cond]||'#cccccc';
    const hist=smooth(d.hist);
    const hMax=Math.max(...hist)||1;
    const halfW=(bW/2-2);
    // Contour violin
    ctx.beginPath();
    binCenters.forEach((bc,bi)=>{
      const hw=hist[bi]/hMax*halfW;
      const y=toY(bc);
      bi===0?ctx.moveTo(xC-hw,y):ctx.lineTo(xC-hw,y);
    });
    [...binCenters].reverse().forEach((bc,bi)=>{
      const bi2=binCenters.length-1-bi;
      ctx.lineTo(xC+hist[bi2]/hMax*halfW, toY(bc));
    });
    ctx.closePath();
    ctx.fillStyle=col+'bb'; ctx.fill();
    ctx.strokeStyle=col; ctx.lineWidth=1; ctx.stroke();
    // Boîte IQR + médiane + whiskers
    const [q0,q1,q2,q3,q4]=d.q;
    const yQ1=toY(q1),yQ3=toY(q3),yMed=toY(q2);
    const bxW=8;
    ctx.fillStyle='rgba(255,255,255,0.85)'; ctx.fillRect(xC-bxW/2,yQ3,bxW,yQ1-yQ3);
    ctx.strokeStyle='#444'; ctx.lineWidth=1.2; ctx.strokeRect(xC-bxW/2,yQ3,bxW,yQ1-yQ3);
    ctx.strokeStyle='#cc0000'; ctx.lineWidth=2;
    ctx.beginPath(); ctx.moveTo(xC-bxW/2,yMed); ctx.lineTo(xC+bxW/2,yMed); ctx.stroke();
    ctx.strokeStyle=THEME.tx3; ctx.lineWidth=1;
    ctx.beginPath();
    ctx.moveTo(xC,yQ1); ctx.lineTo(xC,toY(q0));
    ctx.moveTo(xC-3,toY(q0)); ctx.lineTo(xC+3,toY(q0));
    ctx.moveTo(xC,yQ3); ctx.lineTo(xC,toY(q4));
    ctx.moveTo(xC-3,toY(q4)); ctx.lineTo(xC+3,toY(q4));
    ctx.stroke();
    // Numéro réplique
    ctx.save();
    ctx.translate(xC,topH+plotH+8); ctx.rotate(-Math.PI/4);
    ctx.fillStyle=THEME.tx2; ctx.font='8px sans-serif'; ctx.textAlign='right';
    ctx.fillText(samp.replace(/^.*_(\\d+)$/,'$1'),0,0);
    ctx.restore();
  });

  // Légende
  const lgY=topH+plotH+botH+2;
  [['— Médiane','#cc0000'],['□ IQR',THEME.tx2],['| Min/Max',THEME.tx2]].forEach(([lbl,col],i)=>{
    ctx.fillStyle=col; ctx.font='8px sans-serif'; ctx.textAlign='left';
    ctx.fillText(lbl, lW+i*110, lgY);
  });
}\
"""

# drawMissingValues : vue compacte — bar chart taux NA par échantillon
#   • Barre horizontale par échantillon, colorée par condition
#   • Taux NA global en titre
#   • Hauteur fixe ~220px, largeur adaptée au nombre d'échantillons
DRAW_MISSING_JS = """\
function drawMissingValues(){
  const canvas=document.getElementById('missingCanvas');
  if(!canvas)return;
  if(!MISSING_DATA||!MISSING_DATA.matrix||!MISSING_DATA.matrix.length){
    canvas.width=400; canvas.height=80;
    const ctx=canvas.getContext('2d');
    ctx.fillStyle=THEME.bg2; ctx.fillRect(0,0,400,80);
    ctx.fillStyle=THEME.tx3; ctx.font='13px sans-serif'; ctx.textAlign='center';
    ctx.fillText('Données brutes (raw_data) non disponibles',200,45);
    return;
  }
  const lfqCols=MISSING_DATA.lfq_cols;
  const lfqCond=MISSING_DATA.lfq_cond;
  const naRates=MISSING_DATA.na_rates;
  const summ=MISSING_DATA.summary;
  const nC=lfqCols.length;

  // Mise en page compacte
  const dpr=devicePixelRatio||1;
  const lW=130, rW=90, tH=44, bH=20;
  const BAR_H=12, BAR_PAD=2;
  const PW=340;
  const W=lW+PW+rW, H=tH+(BAR_H+BAR_PAD)*nC+bH;
  canvas.width=W*dpr; canvas.height=H*dpr;
  canvas.style.width=W+'px'; canvas.style.height=H+'px';
  const ctx=canvas.getContext('2d');
  ctx.scale(dpr,dpr);
  ctx.clearRect(0,0,W,H);

  // Titre
  ctx.fillStyle=THEME.tx; ctx.font='bold 11px sans-serif'; ctx.textAlign='center';
  ctx.fillText('Valeurs manquantes par échantillon (avant imputation)', lW+PW/2, 16);
  ctx.fillStyle=THEME.tx2; ctx.font='9px sans-serif';
  ctx.fillText(
    summ.prot_with_na+' protéines avec ≥1 NA / '+summ.total_prot+
    ' — taux global : '+Math.round(summ.global_na_rate*100)+'%',
    lW+PW/2, 30
  );

  // Axe X (0–100%)
  ctx.strokeStyle=THEME.bg3; ctx.lineWidth=1;
  [0,25,50,75,100].forEach(pct=>{
    const x=lW+pct/100*PW;
    ctx.beginPath(); ctx.moveTo(x,tH); ctx.lineTo(x,tH+(BAR_H+BAR_PAD)*nC); ctx.stroke();
    ctx.fillStyle=THEME.tx2; ctx.font='8px sans-serif'; ctx.textAlign='center';
    ctx.fillText(pct+'%', x, tH+(BAR_H+BAR_PAD)*nC+12);
  });

  // Barres
  naRates.forEach((r,ci)=>{
    const y=tH+ci*(BAR_H+BAR_PAD);
    const col=COND_COLORS[lfqCond[ci]]||'#aaa';
    const pct=r||0;
    const bW=Math.round(pct*PW);

    // Fond gris clair
    ctx.fillStyle=THEME.bg3;
    ctx.fillRect(lW, y, PW, BAR_H);

    // Barre colorée
    if(bW>0){
      ctx.fillStyle=col+'cc';
      ctx.fillRect(lW, y, bW, BAR_H);
    }

    // Label échantillon (gauche)
    ctx.fillStyle=THEME.tx2; ctx.font='9px sans-serif'; ctx.textAlign='right';
    const lbl=lfqCols[ci].replace(/^LFQ[.]intensity[.]/,'').slice(-18);
    ctx.fillText(lbl, lW-5, y+BAR_H-4);

    // Valeur % (droite)
    ctx.fillStyle=THEME.tx; ctx.font='bold 9px sans-serif'; ctx.textAlign='left';
    ctx.fillText(Math.round(pct*100)+'%', lW+PW+5, y+BAR_H-4);
  });

  // Légende conditions
  const seen=new Set();
  let lgY=tH+4;
  lfqCond.forEach((cond,ci)=>{
    if(seen.has(cond))return; seen.add(cond);
    const col=COND_COLORS[cond]||'#aaa';
    ctx.fillStyle=col;
    ctx.fillRect(lW+PW+50, lgY, 10, 10);
    ctx.fillStyle='#333'; ctx.font='8px sans-serif'; ctx.textAlign='left';
    ctx.fillText(cond.replace(/Polyculture[._]?/i,'Poly').replace(/Monoculture/i,'Mono'),
      lW+PW+63, lgY+9);
    lgY+=16;
  });
}\
"""



# drawMAPlot : A = intensité moyenne log2 LFQ, M = LFC
#   • Même code couleur que le volcano (U=vert, D=rouge, NS=gris)
#   • Ligne M=0 et seuils LFC_THRESH en pointillés
#   • Sélecteur de contraste, tooltip interactif, export PNG
DRAW_MA_JS = """\
function drawMAPlot(){
  if(!MA_DATA||!Object.keys(MA_DATA).length)return;
  const sel=document.getElementById('maContrast');
  const contrast=sel?sel.value:Object.keys(MA_DATA)[0];
  const d=MA_DATA[contrast];
  if(!d||!d.pts)return;

  const canvas=document.getElementById('maCanvas');
  if(!canvas)return;
  const dpr=devicePixelRatio||1;
  const lW=60,rW=20,tH=40,bH=50,PW=700,PH=380;
  const W=lW+PW+rW, H=tH+PH+bH;
  canvas.width=W*dpr; canvas.height=H*dpr;
  canvas.style.width=W+'px'; canvas.style.height=H+'px';
  const ctx=canvas.getContext('2d');
  ctx.scale(dpr,dpr);
  ctx.clearRect(0,0,W,H);

  // Titre
  ctx.fillStyle=THEME.tx; ctx.font='bold 11px sans-serif'; ctx.textAlign='center';
  ctx.fillText('MA plot — '+contrast.replace(/_vs_/,' vs ').replace(/_/g,' '), lW+PW/2, 18);
  ctx.fillStyle=THEME.tx2; ctx.font='9px sans-serif';
  const up=d.pts.filter(p=>p.s==='U').length;
  const dn=d.pts.filter(p=>p.s==='D').length;
  ctx.fillText('UP: '+up+'  DOWN: '+dn+'  (p<0.05, |LFC|>'+d.lfc_thresh+')', lW+PW/2, 32);

  // Plages
  const pts=d.pts;
  const aVals=pts.map(p=>p.a).filter(v=>v!=null);
  const mVals=pts.map(p=>p.m).filter(v=>v!=null);
  const aMin=Math.min(...aVals), aMax=Math.max(...aVals);
  const mAbs=Math.max(Math.abs(Math.min(...mVals)), Math.abs(Math.max(...mVals)))*1.1;
  function toX(a){ return lW+((a-aMin)/(aMax-aMin))*PW; }
  function toY(m){ return tH+PH/2 - (m/mAbs)*(PH/2); }

  // Grille
  ctx.strokeStyle=THEME.bg3; ctx.lineWidth=1;
  for(let v=Math.ceil(aMin);v<=aMax;v+=2){
    ctx.beginPath(); ctx.moveTo(toX(v),tH); ctx.lineTo(toX(v),tH+PH); ctx.stroke();
    ctx.fillStyle=THEME.tx2; ctx.font='8px sans-serif'; ctx.textAlign='center';
    ctx.fillText(v, toX(v), tH+PH+14);
  }
  const mStep=mAbs>4?2:1;
  for(let v=-Math.ceil(mAbs);v<=Math.ceil(mAbs);v+=mStep){
    ctx.beginPath(); ctx.moveTo(lW,toY(v)); ctx.lineTo(lW+PW,toY(v)); ctx.stroke();
    ctx.fillStyle=THEME.tx2; ctx.font='8px sans-serif'; ctx.textAlign='right';
    ctx.fillText(v, lW-4, toY(v)+3);
  }

  // Ligne M=0 (noire), seuils LFC (pointillés orange)
  ctx.strokeStyle='#333'; ctx.lineWidth=1.5;
  ctx.beginPath(); ctx.moveTo(lW,toY(0)); ctx.lineTo(lW+PW,toY(0)); ctx.stroke();
  ctx.setLineDash([5,4]); ctx.strokeStyle='#e67e22'; ctx.lineWidth=1;
  [d.lfc_thresh, -d.lfc_thresh].forEach(v=>{
    ctx.beginPath(); ctx.moveTo(lW,toY(v)); ctx.lineTo(lW+PW,toY(v)); ctx.stroke();
  });
  ctx.setLineDash([]);

  // Points
  const COL={U:'#27ae60',D:'#e74c3c',N:'#aaaaaa'};
  const ALPHA={U:'dd',D:'dd',N:'55'};
  pts.forEach(p=>{
    if(p.a==null||p.m==null)return;
    const x=toX(p.a), y=toY(p.m);
    ctx.fillStyle=(COL[p.s]||'#aaa')+(ALPHA[p.s]||'55');
    ctx.beginPath(); ctx.arc(x,y,p.s==='N'?2:3.5,0,2*Math.PI); ctx.fill();
  });

  // Labels axes
  ctx.fillStyle=THEME.tx2; ctx.font='bold 9px sans-serif'; ctx.textAlign='center';
  ctx.fillText('A = ('+d.label_a+' + '+d.label_b+') / 2  [log\u2082 LFQ]', lW+PW/2, tH+PH+30);
  ctx.fillStyle=THEME.tx2; ctx.save(); ctx.translate(13, tH+PH/2); ctx.rotate(-Math.PI/2);
  ctx.fillText('M = log\u2082 Fold Change', 0, 0); ctx.restore();

  // Légende
  [['UP','#27ae60'],['DOWN','#e74c3c'],['NS',THEME.tx2]].forEach(([l,c],i)=>{
    ctx.fillStyle=c; ctx.beginPath();
    ctx.arc(lW+PW-80+i*55, tH+10, 4, 0, 2*Math.PI); ctx.fill();
    ctx.fillStyle=THEME.tx; ctx.font='8px sans-serif'; ctx.textAlign='left';
    ctx.fillText(l, lW+PW-74+i*55, tH+13);
  });

  // Tooltip interactif
  canvas._maPts=pts; canvas._maToX=toX; canvas._maToY=toY;
  canvas._maLW=lW; canvas._maTH=tH;
  canvas.onmousemove=function(e){
    const rect=canvas.getBoundingClientRect();
    const mx=(e.clientX-rect.left)*(W/rect.width);
    const my=(e.clientY-rect.top)*(H/rect.height);
    let best=null, bestD=1e9;
    pts.forEach(p=>{
      if(p.a==null)return;
      const dx=toX(p.a)-mx, dy=toY(p.m)-my;
      const dist=Math.sqrt(dx*dx+dy*dy);
      if(dist<bestD){bestD=dist;best=p;}
    });
    const tip=document.getElementById('maTip');
    if(tip&&best&&bestD<18){
      tip.style.display='block';
      tip.style.left=(e.clientX+12)+'px'; tip.style.top=(e.clientY-28)+'px';
      tip.innerHTML='<b>'+(best.g||best.n||'—')+'</b><br>'
        +'A='+best.a+'  M='+best.m+'<br>'
        +'p='+( best.p!=null?best.p.toExponential(2):'—')
        +'  padj='+(best.pa!=null?best.pa.toExponential(2):'—');
    } else if(tip){ tip.style.display='none'; }
  };
  canvas.onmouseleave=function(){
    const tip=document.getElementById('maTip');
    if(tip)tip.style.display='none';
  };
}
function initMAPlot(){
  const sel=document.getElementById('maContrast');
  if(!sel||sel.options.length)return;
  Object.keys(MA_DATA).forEach(c=>{
    const o=document.createElement('option'); o.value=c;
    o.textContent=c.replace(/_vs_/,' vs ').replace(/_/g,' '); sel.appendChild(o);
  });
  sel.onchange=drawMAPlot;
  drawMAPlot();
}\
"""

# drawRepScatter : matrice de mini-panels scatter inter-réplicats par condition
#   • Un panel par paire de réplicats (grille n×n)
#   • r de Pearson affiché dans chaque panel
#   • Couleur des points par condition (palette TIFF)
DRAW_REP_SCATTER_JS = """\
function drawRepScatter(){
  if(!REP_SCATTER_DATA||!Object.keys(REP_SCATTER_DATA).length)return;
  const sel=document.getElementById('repScatterCond');
  const cond=sel?sel.value:Object.keys(REP_SCATTER_DATA)[0];
  const d=REP_SCATTER_DATA[cond];
  if(!d||!d.pairs||!d.pairs.length)return;

  const reps=d.reps;
  const n=reps.length;
  // Matrice triangulaire supérieure : n*(n-1)/2 panels
  // On dispose les panels en grille (n-1) colonnes x (n-1) lignes (diagonale = nom réplique)
  const cellSize=110, pad=4, labelH=20;
  const W=n*cellSize+pad, H=n*cellSize+pad+labelH;
  const canvas=document.getElementById('repScatterCanvas');
  if(!canvas)return;
  const dpr=devicePixelRatio||1;
  canvas.width=W*dpr; canvas.height=H*dpr;
  canvas.style.width=W+'px'; canvas.style.height=H+'px';
  const ctx=canvas.getContext('2d');
  ctx.scale(dpr,dpr);
  ctx.clearRect(0,0,W,H);

  // Titre
  ctx.fillStyle=THEME.tx; ctx.font='bold 10px sans-serif'; ctx.textAlign='center';
  ctx.fillText('Corrélations inter-réplicats — '+cond, W/2, 13);

  const col=COND_COLORS[cond]||'#4a90d9';

  // Plage globale pour axes cohérents
  let gMin=Infinity, gMax=-Infinity;
  d.pairs.forEach(p=>p.pts.forEach(pt=>{
    gMin=Math.min(gMin,pt.x,pt.y); gMax=Math.max(gMax,pt.x,pt.y);
  }));
  const gRange=gMax-gMin||1;

  // Lookup paire -> données
  const pairMap={};
  d.pairs.forEach(p=>{ pairMap[p.r1+'|'+p.r2]=p; pairMap[p.r2+'|'+p.r1]=p; });

  // Dessin matrice n×n
  for(let ri=0;ri<n;ri++){
    for(let ci=0;ci<n;ci++){
      const xOff=ci*cellSize+pad, yOff=ri*cellSize+pad+labelH;
      const cs=cellSize-pad;

      if(ri===ci){
        // Diagonale : nom du réplique
        ctx.fillStyle=THEME.bg3; ctx.fillRect(xOff,yOff,cs,cs);
        ctx.fillStyle=THEME.tx; ctx.font='bold 9px sans-serif'; ctx.textAlign='center';
        const label=reps[ri].replace(/^.*_(\\d+)$/,'Rep $1');
        ctx.fillText(label, xOff+cs/2, yOff+cs/2-4);
        ctx.font='8px sans-serif'; ctx.fillStyle=THEME.tx2;
        ctx.fillText(reps[ri].split('_').slice(0,-1).join(' ').replace(/Polyculture\\./,'Poly').replace('Monoculture','Mono'),
          xOff+cs/2, yOff+cs/2+8);
      } else {
        // Panel scatter
        ctx.fillStyle=THEME.bg; ctx.fillRect(xOff,yOff,cs,cs);
        ctx.strokeStyle=THEME.bg3; ctx.lineWidth=0.5;
        ctx.strokeRect(xOff,yOff,cs,cs);

        const pair=pairMap[reps[ci]+'|'+reps[ri]];
        if(!pair){continue;}

        function toXp(v){ return xOff+4+((v-gMin)/gRange)*(cs-8); }
        function toYp(v){ return yOff+cs-4-((v-gMin)/gRange)*(cs-8); }

        // Diagonale de référence (ligne y=x)
        ctx.strokeStyle='#30363d'; ctx.lineWidth=0.8;
        ctx.beginPath(); ctx.moveTo(toXp(gMin),toYp(gMin));
        ctx.lineTo(toXp(gMax),toYp(gMax)); ctx.stroke();

        // Points (garde anti-gel : on plafonne le nb de points dessinés par
        // cellule, au cas où les données ne seraient pas sous-échantillonnées)
        ctx.fillStyle=col+'99';
        var _pp=pair.pts;
        var _step=_pp.length>200?Math.ceil(_pp.length/200):1;
        for(var _k=0;_k<_pp.length;_k+=_step){
          var pt=_pp[_k];
          ctx.beginPath(); ctx.arc(toXp(pt.x),toYp(pt.y),1.8,0,2*Math.PI); ctx.fill();
        }

        // r de Pearson
        const rVal=pair.r;
        const rColor=rVal>0.99?'#27ae60':rVal>0.95?'#f39c12':'#e74c3c';
        ctx.fillStyle=rColor; ctx.font='bold 9px sans-serif'; ctx.textAlign='center';
        ctx.fillText('r='+rVal.toFixed(4), xOff+cs/2, yOff+cs-4);
        ctx.fillStyle=THEME.tx3; ctx.font='7px sans-serif';
        ctx.fillText('n='+pair.n, xOff+cs/2, yOff+10);
      }
    }
  }
}
function initRepScatter(){
  const sel=document.getElementById('repScatterCond');
  if(!sel||sel.options.length)return;
  Object.keys(REP_SCATTER_DATA).forEach(c=>{
    const o=document.createElement('option'); o.value=c; o.textContent=c; sel.appendChild(o);
  });
  sel.onchange=drawRepScatter;
  drawRepScatter();
}\
"""


# ──────────────────────────────────────────────────────────────────────────────
# Patch JS — UMAP interactif
# ──────────────────────────────────────────────────────────────────────────────

DRAW_UMAP_JS = """\
function drawUMAP(){
  if(!UMAP_DATA||!UMAP_DATA.points||!UMAP_DATA.points.length){
    const cv=document.getElementById('umapCanvas');
    if(cv){
      cv.width=400;cv.height=80;
      const ctx=cv.getContext('2d');
      ctx.fillStyle=THEME.bg2;ctx.fillRect(0,0,400,80);
      ctx.fillStyle=THEME.tx3;ctx.font='13px sans-serif';ctx.textAlign='center';
      ctx.fillText('Donnees UMAP non disponibles',200,45);
    }
    return;
  }
  const pts=UMAP_DATA.points;
  const conds=UMAP_DATA.conditions;
  // Palette HSL : teintes regulierement espacees
  const UMAP_COLORS={};
  conds.forEach((c,i)=>{
    const h=Math.round(i*360/conds.length);
    UMAP_COLORS[c]='hsl('+h+',65%,52%)';
  });
  const canvas=document.getElementById('umapCanvas');
  if(!canvas)return;
  const dpr=devicePixelRatio||1;
  const lW=50,rW=200,tH=36,bH=36,PW=480,PH=420;
  const W=lW+PW+rW,H=tH+PH+bH;
  canvas.width=W*dpr;canvas.height=H*dpr;
  canvas.style.width=W+'px';canvas.style.height=H+'px';
  const ctx=canvas.getContext('2d');
  ctx.scale(dpr,dpr);
  ctx.clearRect(0,0,W,H);
  // Plages avec marges 7%
  const u1s=pts.map(p=>p.u1),u2s=pts.map(p=>p.u2);
  const u1Min=Math.min(...u1s),u1Max=Math.max(...u1s);
  const u2Min=Math.min(...u2s),u2Max=Math.max(...u2s);
  const u1R=(u1Max-u1Min)||1,u2R=(u2Max-u2Min)||1;
  const mg=0.07;
  function toX(v){return lW+(v-u1Min+u1R*mg)/(u1R*(1+2*mg))*PW;}
  function toY(v){return tH+PH-(v-u2Min+u2R*mg)/(u2R*(1+2*mg))*PH;}
  // Grille legere
  ctx.strokeStyle=THEME.bg3;ctx.lineWidth=1;
  [0.25,0.5,0.75].forEach(f=>{
    const xv=u1Min+f*u1R,yv=u2Min+f*u2R;
    ctx.beginPath();ctx.moveTo(toX(xv),tH);ctx.lineTo(toX(xv),tH+PH);ctx.stroke();
    ctx.beginPath();ctx.moveTo(lW,toY(yv));ctx.lineTo(lW+PW,toY(yv));ctx.stroke();
  });
  // Axes zero
  ctx.strokeStyle='#30363d';ctx.lineWidth=1.5;
  if(u1Min<0&&u1Max>0){ctx.beginPath();ctx.moveTo(toX(0),tH);ctx.lineTo(toX(0),tH+PH);ctx.stroke();}
  if(u2Min<0&&u2Max>0){ctx.beginPath();ctx.moveTo(lW,toY(0));ctx.lineTo(lW+PW,toY(0));ctx.stroke();}
  // Labels axes
  ctx.fillStyle=THEME.tx2;ctx.font='9px sans-serif';ctx.textAlign='center';
  ctx.fillText('UMAP1',lW+PW/2,tH+PH+22);
  ctx.save();ctx.translate(14,tH+PH/2);ctx.rotate(-Math.PI/2);
  ctx.fillStyle=THEME.tx2;ctx.fillText('UMAP2',0,0);ctx.restore();
  // Titre
  ctx.fillStyle=THEME.tx;ctx.font='bold 11px sans-serif';ctx.textAlign='center';
  ctx.fillText('UMAP - '+pts.length+' echantillons, '+conds.length+' conditions',lW+PW/2,20);
  // Ellipses de confiance (centroide +/- 1 sigma)
  conds.forEach(cond=>{
    const cp=pts.filter(p=>p.cond===cond);
    if(cp.length<3)return;
    const mu1=cp.reduce((s,p)=>s+p.u1,0)/cp.length;
    const mu2=cp.reduce((s,p)=>s+p.u2,0)/cp.length;
    const s1=Math.sqrt(cp.reduce((s,p)=>s+(p.u1-mu1)**2,0)/cp.length)||0.01;
    const s2=Math.sqrt(cp.reduce((s,p)=>s+(p.u2-mu2)**2,0)/cp.length)||0.01;
    const col=UMAP_COLORS[cond]||THEME.tx3;
    ctx.save();
    ctx.strokeStyle=col;ctx.lineWidth=1.2;ctx.setLineDash([4,3]);ctx.globalAlpha=0.5;
    ctx.beginPath();
    ctx.ellipse(toX(mu1),toY(mu2),
      s1/(u1R*(1+2*mg))*PW,s2/(u2R*(1+2*mg))*PH,0,0,2*Math.PI);
    ctx.stroke();
    ctx.setLineDash([]);ctx.restore();
  });
  // Points
  pts.forEach(p=>{
    const col=UMAP_COLORS[p.cond]||THEME.tx3;
    const x=toX(p.u1),y=toY(p.u2);
    ctx.beginPath();ctx.arc(x,y,6,0,2*Math.PI);
    ctx.fillStyle=col+'dd';ctx.fill();
    ctx.strokeStyle=col;ctx.lineWidth=1;ctx.stroke();
    ctx.fillStyle=THEME.tx2;ctx.font='7px sans-serif';ctx.textAlign='center';
    ctx.fillText(p.sample.replace(/^.*_(\\d+)$/,'$1'),x,y-8);
  });
  // Legende
  const lgX=lW+PW+12,lgY=tH+10;
  ctx.fillStyle=THEME.tx2;ctx.font='bold 9px sans-serif';ctx.textAlign='left';
  ctx.fillText('Conditions',lgX,lgY);
  conds.forEach((cond,i)=>{
    const col=UMAP_COLORS[cond]||THEME.tx3;
    const y=lgY+18+i*22;
    ctx.fillStyle=col;ctx.beginPath();ctx.arc(lgX+7,y-4,6,0,2*Math.PI);ctx.fill();
    ctx.fillStyle=THEME.tx;ctx.font='9px sans-serif';ctx.textAlign='left';
    ctx.fillText(cond.slice(0,24),lgX+18,y);
  });
  // Tooltip
  canvas._umapPts=pts;canvas._umapToX=toX;canvas._umapToY=toY;
  const tip=document.getElementById('umapTip');
  canvas.onmousemove=function(e){
    const rect=canvas.getBoundingClientRect();
    const mx=(e.clientX-rect.left)*(W/rect.width);
    const my=(e.clientY-rect.top)*(H/rect.height);
    let best=null,bestD=1e9;
    pts.forEach(p=>{
      const dx=toX(p.u1)-mx,dy=toY(p.u2)-my;
      const d=Math.sqrt(dx*dx+dy*dy);
      if(d<bestD){bestD=d;best=p;}
    });
    if(tip&&best&&bestD<14){
      tip.style.display='block';
      tip.style.left=(e.clientX+12)+'px';tip.style.top=(e.clientY-28)+'px';
      tip.innerHTML='<b>'+best.sample+'</b><br><span style="color:'+THEME.tx3+'">'+best.cond+'</span>'+
        '<br><span style="font-size:9px">UMAP1='+best.u1.toFixed(3)+'  UMAP2='+best.u2.toFixed(3)+'</span>';
    } else if(tip){tip.style.display='none';}
  };
  canvas.onmouseleave=function(){if(tip)tip.style.display='none';};
}\
"""


def patch_umap_js(html):
    """Injecte drawUMAP() dans le HTML final avant </script>.
    Non-bloquant si la balise est absente.
    """
    pos = html.rfind('</script>')
    if pos == -1:
        print("  [warn] patch_umap_js : balise </script> introuvable.")
        return html
    html = html[:pos] + "\n\n" + DRAW_UMAP_JS + "\n" + html[pos:]
    print("  patch_umap_js : drawUMAP() injectee (%d chars)." % len(DRAW_UMAP_JS))
    return html


def patch_qc_figures(html):
    """Injecte drawViolinPlot(), drawMissingValues(), drawMAPlot() et drawRepScatter()
    dans le HTML final. Insertion juste avant la dernière balise </script>.
    Non-bloquant si la balise n'est pas trouvée.
    """
    new_funcs = (
        "\n\n" + DRAW_VIOLIN_JS +
        "\n\n" + DRAW_MISSING_JS +
        "\n\n" + DRAW_MA_JS +
        "\n\n" + DRAW_REP_SCATTER_JS +
        "\n"
    )
    pos = html.rfind('</script>')
    if pos == -1:
        print("  [warn] patch_qc_figures : balise </script> introuvable, figures QC non injectées.")
        return html
    html = html[:pos] + new_funcs + html[pos:]
    # Corriger l'affichage du r de Pearson (obj.r peut être NaN depuis SCATTER_DATA calculé en JS)
    html = html.replace(
        "ctx.fillText('r = '+(obj.r||'').toFixed(4),",
        "ctx.fillText('r = '+((typeof obj.r==='number'&&!isNaN(obj.r))?obj.r.toFixed(4):'n/a'),"
    )
    # Fix overlap titre/comptages dans drawVolcano — déplacer UP/DOWN à gauche
    html = html.replace(
        "ctx.fillStyle='rgba(63,185,80,.9)';ctx.fillText('↑ '+su,pad.l+pw-52,pad.t+16);",
        "ctx.fillStyle='rgba(63,185,80,.9)';ctx.fillText('↑ '+su,pad.l+6,pad.t+16);"
    ).replace(
        "ctx.fillStyle='rgba(248,81,73,.9)';ctx.fillText('↓ '+sd,pad.l+pw-52,pad.t+32);",
        "ctx.fillStyle='rgba(248,81,73,.9)';ctx.fillText('↓ '+sd,pad.l+6,pad.t+32);"
    )
    # Ajouter filtre LFC min dans la table DEP
    html = html.replace(
        '<div class="radio-grp">\n      <input type="radio" name="ptypeProt" id="pp_pval" value="p" checked>',
        '<span class="clbl">|LFC| ≥</span>'
        '<input type="range" id="protLFC" min="0" max="3" step="0.1" value="0.26" style="width:80px;" oninput="document.getElementById(\'protLFCVal\').textContent=parseFloat(this.value).toFixed(2);renderProtTable()">'
        '<span class="sv" id="protLFCVal">0.26</span>'
        '<div class="radio-grp">\n      <input type="radio" name="ptypeProt" id="pp_pval" value="p" checked>'
    )
    # Adapter renderProtTable pour utiliser le filtre LFC
    html = html.replace(
        "const fc=0.26;\n  let pts=(VOLCANO[c]||[]).filter(p=>{",
        "const fc=parseFloat((document.getElementById('protLFC')||{value:'0.26'}).value)||0.26;\n  let pts=(VOLCANO[c]||[]).filter(p=>{"
    )
    # Ajouter tri par colonne dans la table DEP
    html = html.replace(
        '<table class="pt"><thead><tr>\n      <th>Protéine</th><th>Gène</th><th>Description</th><th>Statut</th>\n      <th>LFC</th><th>p.val</th><th>p.adj</th><th>Pi score</th><th>Robustesse</th>\n    </tr></thead>',
        '<table class="pt"><thead><tr>'
        '<th>Protéine</th><th>Gène</th><th>Description</th><th>Statut</th>'
        '<th style="cursor:pointer;user-select:none;" onclick="sortProtTable(\'lfc\')" id="th_lfc">LFC ↕</th>'
        '<th style="cursor:pointer;user-select:none;" onclick="sortProtTable(\'p\')"   id="th_p">p.val ↕</th>'
        '<th style="cursor:pointer;user-select:none;" onclick="sortProtTable(\'padj\')" id="th_padj">p.adj ↕</th>'
        '<th style="cursor:pointer;user-select:none;" onclick="sortProtTable(\'pi\')"  id="th_pi">Pi score ↕</th>'
        '<th style="cursor:pointer;user-select:none;" onclick="sortProtTable(\'rob\')" id="th_rob">Robustesse ↕</th>'
        '</tr></thead>'
    )
    # Injecter la logique de tri dans renderProtTable
    html = html.replace(
        ".sort((a,b)=>parseFloat(a.p)-parseFloat(b.p));",
        ".sort((a,b)=>{\n"
        "    var col=window._protSortCol||'p', asc=window._protSortAsc!==false;\n"
        "    var va,vb;\n"
        "    if(col==='lfc'){va=Math.abs(parseFloat(a.d));vb=Math.abs(parseFloat(b.d));}\n"
        "    else if(col==='p'){va=parseFloat(a.p);vb=parseFloat(b.p);}\n"
        "    else if(col==='padj'){va=parseFloat(a.padj);vb=parseFloat(b.padj);}\n"
        "    else if(col==='pi'){va=parseFloat(a.pi)||0;vb=parseFloat(b.pi)||0;}\n"
        "    else if(col==='rob'){va=parseInt(a.r)||0;vb=parseInt(b.r)||0;}\n"
        "    else{va=parseFloat(a.p);vb=parseFloat(b.p);}\n"
        "    return asc?(va-vb):(vb-va);\n"
        "  });"
    )
    # Injecter la fonction sortProtTable
    html = html.replace(
        "function renderProtTable(){",
        "window._protSortCol='p'; window._protSortAsc=true;\n"
        "window.sortProtTable=function(col){\n"
        "  if(window._protSortCol===col){ window._protSortAsc=!window._protSortAsc; }\n"
        "  else { window._protSortCol=col; window._protSortAsc=(col==='p'||col==='padj'); }\n"
        "  // Mettre à jour les flèches dans les en-têtes\n"
        "  ['lfc','p','padj','pi','rob'].forEach(function(c){\n"
        "    var th=document.getElementById('th_'+c); if(!th)return;\n"
        "    var name={'lfc':'LFC','p':'p.val','padj':'p.adj','pi':'Pi score','rob':'Robustesse'}[c];\n"
        "    th.textContent=name+(window._protSortCol===c?(window._protSortAsc?' ↑':' ↓'):' ↕');\n"
        "  });\n"
        "  renderProtTable();\n"
        "};\n"
        "function renderProtTable(){"
    )
    print("  patch_qc_figures : violin + missing + MA plot + scatter réplicats injectés (%d chars)" % len(new_funcs))
    return html


# ──────────────────────────────────────────────────────────────────────────────
# Patch JS — UpSet plot interactif (clic sur barre → tableau protéines)
# ──────────────────────────────────────────────────────────────────────────────

# Stratégie :
#   • Réécriture complète de initUpset() dans le template
#   • Chaque barre mémorise sa signature exacte (ensemble de contrastes actifs)
#   • Clic → filtre INTERSECTIONS sur la signature → peuple #upsetDetail
#   • Barre sélectionnée surlignée, redraw partiel via une fonction dédiée
#   • Hover tooltip conservé sur les barres non sélectionnées
DRAW_UPSET_JS = """\
/* ── UPSET INTERACTIF (patch) ── */
(function(){
// Remplace initUpset dès que le DOM est prêt ; si la fonction d'origine a déjà
// été appelée (upsetDrawn=true) on repart d'un état propre.
const _origInit = typeof initUpset === 'function' ? initUpset : null;

window.initUpset = function(){
  // reset au cas où le template aurait déjà exécuté l'ancienne version
  const canvas = document.getElementById('upsetCanvas');
  if(!canvas) return;

  const U = UPSET_DATA;
  const SETS = U.sets, INTERS = U.intersections,
        SET_SIZES = U.set_sizes, FULL = U.full_labels;
  const nS = SETS.length, nI = INTERS.length;

  // Guard : UpSet nécessite ≥2 contrastes
  if(nS < 2 || !nI){
    const dpr = devicePixelRatio||1;
    canvas.width=500*dpr; canvas.height=80*dpr;
    canvas.style.width='500px'; canvas.style.height='80px';
    const ctx=canvas.getContext('2d'); ctx.scale(dpr,dpr);
    ctx.clearRect(0,0,500,80);
    ctx.fillStyle=THEME.tx2; ctx.font='13px sans-serif'; ctx.textAlign='center';
    ctx.fillText(nS<2
      ? 'UpSet nécessite au moins 2 contrastes'
      : 'Aucune intersection à afficher', 250, 45);
    return;
  }
  const BAR_H=180, DOT_H=22, COL_W=46, LBL_W=52, SET_W=80, PAD_T=24, PAD_B=10;
  const MATRIX_H = nS*DOT_H + PAD_B;
  const TOTAL_H  = PAD_T + BAR_H + MATRIX_H + 42;
  const TOTAL_W  = SET_W + LBL_W + nI*COL_W + 20;
  const dpr = devicePixelRatio || 1;
  canvas.width  = TOTAL_W*dpr; canvas.height = TOTAL_H*dpr;
  canvas.style.width  = TOTAL_W + 'px';
  canvas.style.height = TOTAL_H + 'px';

  const ctx = canvas.getContext('2d');
  ctx.scale(dpr, dpr);

  const maxCnt = Math.max(...INTERS.map(x=>x.count), 1);
  const maxSz  = Math.max(...Object.values(SET_SIZES), 1);
  const colX   = i => SET_W + LBL_W + i*COL_W + COL_W/2;
  const rowY   = s => PAD_T + BAR_H + s*DOT_H + DOT_H/2;
  const barBot = PAD_T + BAR_H;

  // ── Lookup signature → protéines (depuis INTERSECTIONS) ──
  // INTERSECTIONS utilise les clés c1..cN dans l'ordre de CONTRASTS
  // UPSET_DATA.full_labels mappe label court -> nom contraste complet
  // On reconstruit : pour chaque protéine, un Set de labels courts actifs
  const shortLabels = SETS;  // ["M/P1","M/P2",...]

  // Pré-indexer : signature (labels actifs triés, join '|') -> [protéines]
  const sigIndex = {};
  INTERSECTIONS.forEach(row => {
    const active = shortLabels.filter((_,si) => {
      // La colonne dans INTERSECTIONS est 'c1','c2',...
      const key = 'c' + (si+1);
      return row[key] === 'X';
    });
    const sig = active.slice().sort().join('|');
    if(!sigIndex[sig]) sigIndex[sig] = [];
    sigIndex[sig].push(row);
  });

  let selectedSig = null;  // signature actuellement sélectionnée

  // ── Dessin ──
  function draw(highlightIdx) {
    ctx.fillStyle = THEME.bg2; ctx.fillRect(0, 0, TOTAL_W, TOTAL_H);

    // Barres d'intersection
    INTERS.forEach((inter, i) => {
      const x  = colX(i);
      const bh = Math.round(inter.count / maxCnt * (BAR_H - 8));
      const by = barBot - bh;
      const isHL = (i === highlightIdx);

      // Fond surligné si sélectionné
      if(isHL){
        ctx.fillStyle = 'rgba(56,139,253,0.12)';
        ctx.fillRect(x - COL_W/2 + 1, PAD_T, COL_W - 2, BAR_H + MATRIX_H);
      }

      ctx.fillStyle = isHL ? '#60a5fa' : 'rgba(56,139,253,.75)';
      ctx.beginPath();
      ctx.roundRect(x - COL_W/2 + 6, by, COL_W - 12, bh, 3);
      ctx.fill();

      ctx.fillStyle = isHL ? '#ffffff' : THEME.tx;
      ctx.font = 'bold 9px sans-serif'; ctx.textAlign = 'center';
      ctx.fillText(inter.count, x, by - 3);
    });

    // Graduations axe Y
    ctx.fillStyle = THEME.tx3; ctx.font = '9px sans-serif'; ctx.textAlign = 'right';
    [0,.25,.5,.75,1].forEach(f => {
      const val = Math.round(f * maxCnt);
      const y   = barBot - Math.round(f * (BAR_H - 8));
      ctx.fillText(val, SET_W + LBL_W - 4, y + 3);
      ctx.strokeStyle = THEME.bd; ctx.lineWidth = .5;
      ctx.beginPath(); ctx.moveTo(SET_W+LBL_W, y); ctx.lineTo(TOTAL_W-10, y); ctx.stroke();
    });

    // Bandes alternées matrice
    SETS.forEach((_, si) => {
      ctx.fillStyle = si%2===0 ? 'rgba(255,255,255,.02)' : 'transparent';
      ctx.fillRect(SET_W+LBL_W, rowY(si)-DOT_H/2, nI*COL_W, DOT_H);
    });

    // Labels sets (axe gauche)
    SETS.forEach((s, si) => {
      ctx.fillStyle = THEME.tx; ctx.font = '11px sans-serif'; ctx.textAlign = 'right';
      ctx.fillText(s, SET_W+LBL_W-8, rowY(si)+4);
    });

    // Barres set sizes (gauche)
    SETS.forEach((s, si) => {
      const y  = rowY(si);
      const bw = Math.round((SET_SIZES[s]||0) / maxSz * (SET_W-8));
      ctx.fillStyle = 'rgba(188,140,255,.6)';
      ctx.beginPath();
      ctx.roundRect(SET_W-4-bw, y-DOT_H/2+3, bw, DOT_H-6, 2);
      ctx.fill();
      ctx.fillStyle = THEME.tx2; ctx.font = '9px sans-serif'; ctx.textAlign = 'right';
      ctx.fillText(SET_SIZES[s]||0, SET_W-8-bw, y+4);
    });

    // Points + lignes de connexion matrice
    INTERS.forEach((inter, i) => {
      const x = colX(i);
      const isHL = (i === highlightIdx);
      const actIdx = inter.sets
        .map(s => SETS.indexOf(s))
        .filter(idx => idx >= 0)
        .sort((a,b) => a-b);

      if(actIdx.length > 1){
        ctx.strokeStyle = isHL ? '#60a5fa' : 'rgba(56,139,253,.85)';
        ctx.lineWidth = isHL ? 2.5 : 2;
        ctx.beginPath();
        ctx.moveTo(x, rowY(actIdx[0]));
        ctx.lineTo(x, rowY(actIdx[actIdx.length-1]));
        ctx.stroke();
      }
      SETS.forEach((s, si) => {
        const isA = inter.sets.includes(s);
        ctx.beginPath(); ctx.arc(x, rowY(si), isA ? 6 : 4, 0, Math.PI*2);
        ctx.fillStyle = isA ? (isHL ? '#60a5fa' : '#388bfd') : THEME.bg4;
        ctx.fill();
        if(isA){
          ctx.strokeStyle = isHL ? 'rgba(96,165,250,.5)' : 'rgba(56,139,253,.35)';
          ctx.lineWidth = 1.5; ctx.stroke();
        }
      });
    });

    // Instruction clic (première fois)
    if(selectedSig === null){
      ctx.fillStyle = 'rgba(139,148,158,0.7)'; ctx.font = '9px sans-serif';
      ctx.textAlign = 'center';
      ctx.fillText('↑ Cliquez sur une barre pour voir les protéines',
        SET_W + LBL_W + nI*COL_W/2, TOTAL_H - 6);
    }
  }

  draw(null);

  // ── Recherche de l'index de barre le plus proche du pointeur ──
  function barAt(mx) {
    for(let i = 0; i < nI; i++){
      if(Math.abs(mx - colX(i)) < COL_W/2) return i;
    }
    return -1;
  }

  // ── Tooltip hover ──
  const tt = document.getElementById('tooltip');
  canvas.addEventListener('mousemove', e => {
    const rect = canvas.getBoundingClientRect();
    const mx = (e.clientX - rect.left) * (TOTAL_W / rect.width);
    const my = (e.clientY - rect.top)  * (TOTAL_H / rect.height);
    const idx = (my < barBot) ? barAt(mx) : -1;
    canvas.style.cursor = idx >= 0 ? 'pointer' : 'default';
    if(idx >= 0 && tt){
      const inter = INTERS[idx];
      tt.innerHTML = '<div class="tg">' + inter.count + ' protéines</div>' +
        '<div class="tl" style="margin-top:3px;">' +
        inter.sets.map(s => FULL[s]||s).join('<br>') + '</div>' +
        '<div style="font-size:9px;margin-top:4px;color:'+THEME.tx2+';">Cliquez pour filtrer</div>';
      tt.style.display = 'block';
      tt.style.left = (e.clientX + 14) + 'px';
      tt.style.top  = (e.clientY - 10) + 'px';
    } else if(tt) {
      tt.style.display = 'none';
    }
  });
  canvas.addEventListener('mouseleave', () => {
    if(tt) tt.style.display = 'none';
    canvas.style.cursor = 'default';
  });

  // ── Clic : filtre le tableau de protéines ──
  canvas.addEventListener('click', e => {
    const rect = canvas.getBoundingClientRect();
    const mx = (e.clientX - rect.left) * (TOTAL_W / rect.width);
    const my = (e.clientY - rect.top)  * (TOTAL_H / rect.height);
    if(my >= barBot) return;  // clic dans la matrice de points : ignoré
    const idx = barAt(mx);
    if(idx < 0) return;

    const inter = INTERS[idx];
    const sig   = inter.sets.slice().sort().join('|');

    if(selectedSig === sig){
      // Deuxième clic sur la même barre : désélection
      selectedSig = null;
      draw(null);
      renderUpsetDetail(null);
      return;
    }
    selectedSig = sig;
    draw(idx);
    renderUpsetDetail(inter, sigIndex[sig] || []);
  });
};

// ── Panneau de détail (tableau protéines de l'intersection) ──
window.renderUpsetDetail = function(inter, rows){
  let panel = document.getElementById('upsetDetail');
  if(!panel){
    // Créer le panneau s'il n'existe pas encore dans le template
    panel = document.createElement('div');
    panel.id = 'upsetDetail';
    panel.style.cssText =
      'margin-top:14px;padding:10px 14px;background:'+THEME.bg+';border:1px solid #30363d;' +
      'border-radius:6px;font-size:11px;';
    const canvas = document.getElementById('upsetCanvas');
    if(canvas && canvas.parentNode) canvas.parentNode.appendChild(panel);
  }

  if(!inter || !rows || !rows.length){
    panel.innerHTML = '';
    panel.style.display = 'none';
    return;
  }

  const U = UPSET_DATA;
  const FULL = U.full_labels;
  const title = inter.sets.map(s => FULL[s]||s)
    .map(s => s.replace(/_vs_/g,' vs ').replace(/_/g,' '))
    .join(' ∩ ');

  // En-tête
  let html = '<div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:8px;">' +
    '<span style="font-weight:700;color:'+THEME.tx+';">' + inter.count + ' protéines — ' + title + '</span>' +
    '<div style="display:flex;gap:6px;">' +
    '<button onclick="exportUpsetCSV()" style="background:none;border:1px solid #388bfd;color:#388bfd;border-radius:4px;padding:2px 8px;cursor:pointer;font-size:10px;">⬇ CSV</button>' +
    '<button onclick="renderUpsetDetail(null)" style="background:none;border:1px solid #30363d;color:'+THEME.tx2+';border-radius:4px;padding:2px 8px;cursor:pointer;font-size:10px;">✕ Fermer</button>' +
    '</div></div>';

  // Champ de recherche dans le panneau
  html += '<input id="upsetDetailSearch" type="text" placeholder="Filtrer gène / description…" ' +
    'oninput="filterUpsetDetail()" ' +
    'style="width:100%;box-sizing:border-box;background:'+THEME.bg2+';border:1px solid #30363d;' +
    'color:'+THEME.tx+';border-radius:4px;padding:4px 8px;font-size:10px;margin-bottom:8px;">';

  // Tableau
  html += '<div style="overflow-y:auto;max-height:320px;">' +
    '<table style="width:100%;border-collapse:collapse;" id="upsetDetailTable">' +
    '<thead><tr style="position:sticky;top:0;background:'+THEME.bg2+';">' +
    '<th style="text-align:left;padding:4px 6px;color:'+THEME.tx2+';font-weight:600;border-bottom:1px solid '+THEME.bd2+';">Gène</th>' +
    '<th style="text-align:left;padding:4px 6px;color:'+THEME.tx2+';font-weight:600;border-bottom:1px solid '+THEME.bd2+';">Accession</th>' +
    '<th style="text-align:left;padding:4px 6px;color:'+THEME.tx2+';font-weight:600;border-bottom:1px solid '+THEME.bd2+';">Description</th>' +
    '<th style="text-align:center;padding:4px 6px;color:'+THEME.tx2+';font-weight:600;border-bottom:1px solid '+THEME.bd2+';">Nb contrastes</th>' +
    '</tr></thead><tbody id="upsetDetailBody"></tbody></table></div>';

  panel.innerHTML = html;
  panel.style.display = 'block';

  // Stocker les lignes et la signature pour le filtre et l'export
  panel._rows = rows;
  panel._sig  = inter.sets.slice().sort().join('_vs_');
  _renderUpsetRows(rows);
};

function _renderUpsetRows(rows){
  const tbody = document.getElementById('upsetDetailBody');
  if(!tbody) return;
  tbody.innerHTML = '';
  rows.slice(0, 500).forEach(r => {
    const tr = document.createElement('tr');
    tr.style.borderBottom = '1px solid '+THEME.bd2;
    tr.innerHTML =
      '<td style="padding:3px 6px;font-weight:600;color:'+THEME.tx+';">' + (r.g||'—') + '</td>' +
      '<td style="padding:3px 6px;font-family:monospace;font-size:10px;color:'+THEME.tx2+';">' + (r.pg||'') + '</td>' +
      '<td style="padding:3px 6px;color:'+THEME.tx2+';font-size:10px;" title="' + (r.desc||'') + '">' +
        ((r.desc||'').slice(0,55)||(r.desc?'…':'—')) + '</td>' +
      '<td style="text-align:center;padding:3px 6px;">' +
        '<span style="font-weight:700;color:' + (r.nb>=4?'#3fb950':r.nb>=2?'#d29922':THEME.tx2) + '">' +
        r.nb + '</span></td>';
    tbody.appendChild(tr);
  });
  const info = document.getElementById('upsetDetailInfo');
  if(info) info.textContent = rows.length + ' protéines' + (rows.length>500?' (500 affichées)':'');
}

window.filterUpsetDetail = function(){
  const panel = document.getElementById('upsetDetail');
  if(!panel || !panel._rows) return;
  const q = (document.getElementById('upsetDetailSearch').value||'').toLowerCase().trim();
  const filtered = q
    ? panel._rows.filter(r =>
        (r.g||'').toLowerCase().includes(q) ||
        (r.pg||'').toLowerCase().includes(q) ||
        (r.desc||'').toLowerCase().includes(q))
    : panel._rows;
  _renderUpsetRows(filtered);
};

window.exportUpsetCSV = function(){
  const panel = document.getElementById('upsetDetail');
  if(!panel || !panel._rows || !panel._rows.length) return;
  const q = (document.getElementById('upsetDetailSearch') || {}).value || '';
  const qn = q.toLowerCase().trim();
  const rows = qn
    ? panel._rows.filter(r =>
        (r.g||'').toLowerCase().includes(qn) ||
        (r.pg||'').toLowerCase().includes(qn) ||
        (r.desc||'').toLowerCase().includes(qn))
    : panel._rows;
  // En-tête CSV
  const lines = ['Accession,Gene,Description,Nb_Contrastes'];
  rows.forEach(r => {
    const esc = v => '"' + String(v||'').replace(/"/g,'""') + '"';
    lines.push([esc(r.pg), esc(r.g), esc(r.desc), r.nb].join(','));
  });
  const blob = new Blob([lines.join('\\n')], {type:'text/csv;charset=utf-8;'});
  const url  = URL.createObjectURL(blob);
  const a    = document.createElement('a');
  a.href = url;
  // Nom de fichier : intersection active
  const sig = panel._sig || 'intersection';
  a.download = 'proteogen_upset_' + sig.replace(/[^a-z0-9]/gi,'_') + '.csv';
  a.click();
  URL.revokeObjectURL(url);
};

})();
/* ── FIN UPSET INTERACTIF ── */\
"""


def patch_upset_js(html):
    """Remplace la fonction initUpset() du template par la version interactive
    (clic barre → tableau protéines filtré). Injection juste avant </script>.
    Non-bloquant si la balise n'est pas trouvée.
    """
    import re as _re

    # Neutraliser l'ancienne initUpset dans le template (évite le double-init)
    # On renomme _origInitUpset pour garder une référence sans l'exécuter
    pattern = _re.compile(
        r'(?<!\w)function\s+initUpset\s*\(\s*\)\s*\{',
        _re.DOTALL
    )
    if pattern.search(html):
        html = pattern.sub('function _origInitUpset(){', html, count=1)
        print("  patch_upset_js : ancienne initUpset() neutralisée.")
    else:
        print("  [warn] patch_upset_js : initUpset() non trouvée dans le template, injection directe.")

    # Injecter la nouvelle version avant la dernière </script>
    pos = html.rfind('</script>')
    if pos == -1:
        print("  [warn] patch_upset_js : balise </script> introuvable.")
        return html
    html = html[:pos] + "\n\n" + DRAW_UPSET_JS + "\n" + html[pos:]
    print("  patch_upset_js : UpSet interactif injecté (%d chars)." % len(DRAW_UPSET_JS))
    return html


# ──────────────────────────────────────────────────────────────────────────────
# Patch JS — WGCNA Network (graphe étoile hub-centric, canvas)
# ──────────────────────────────────────────────────────────────────────────────

# drawWGCNANetwork :
#   • Hub central (grand cercle coloré par module) + spokes (petits cercles)
#   • Arêtes d'épaisseur proportionnelle au HubScore
#   • Sélecteur de module — redessine instantanément
#   • Tooltip au survol : gène, HubScore, description
#   • Avertissement "edges simulés — TOM non disponible" affiché dans le canvas
DRAW_WGCNA_NETWORK_JS = """\
function drawWGCNANetwork(){
  if(!WGCNA_NET||!Object.keys(WGCNA_NET).length)return;
  const sel=document.getElementById('wgcnaNetMod');
  const mod=sel?sel.value:Object.keys(WGCNA_NET)[0];
  const d=WGCNA_NET[mod];
  if(!d)return;

  const canvas=document.getElementById('wgcnaNetCanvas');
  if(!canvas)return;
  const dpr=devicePixelRatio||1;
  const W=680, H=580;
  canvas.width=W*dpr; canvas.height=H*dpr;
  canvas.style.width=W+'px'; canvas.style.height=H+'px';
  const ctx=canvas.getContext('2d');
  ctx.scale(dpr,dpr);
  ctx.fillStyle=THEME.bg; ctx.fillRect(0,0,W,H);

  // Couleur du module (CSS named color si reconnue, sinon fallback)
  const MOD_COLORS={
    turquoise:'#1abc9c',blue:'#3498db',brown:'#a0522d',
    yellow:'#f1c40f',green:'#2ecc71',red:'#e74c3c',black:'#95a5a6',
    pink:'#e91e63',purple:'#9b59b6',orange:'#e67e22',grey:'#7f8c8d'
  };
  const modCol=MOD_COLORS[mod]||('#'+Math.abs(mod.split('').reduce(
    (h,c)=>Math.imul(31,h)+c.charCodeAt(0)|0,0)).toString(16).padStart(6,'0').slice(-6));

  const cx=W/2, cy=H/2;
  const R_HUB=32, R_NODE=10;
  const ORBIT=Math.min(cx,cy)-R_NODE-24;

  // Positions des spokes sur un cercle
  const nodes=d.nodes;
  const nN=nodes.length;
  const positions=nodes.map((_,i)=>{
    const a=-Math.PI/2 + (2*Math.PI*i/nN);
    return {x:cx+ORBIT*Math.cos(a), y:cy+ORBIT*Math.sin(a)};
  });

  // Arêtes hub → spokes (épaisseur ∝ HubScore normalisé)
  nodes.forEach((node,i)=>{
    const p=positions[i];
    ctx.strokeStyle=modCol+'88';
    ctx.lineWidth=Math.max(0.5, node.w*3.5);
    ctx.beginPath(); ctx.moveTo(cx,cy); ctx.lineTo(p.x,p.y); ctx.stroke();
  });

  // Nœuds spokes
  nodes.forEach((node,i)=>{
    const p=positions[i];
    const r=R_NODE*0.6 + R_NODE*0.4*node.w;
    ctx.beginPath(); ctx.arc(p.x,p.y,r,0,2*Math.PI);
    ctx.fillStyle=modCol+'cc'; ctx.fill();
    ctx.strokeStyle=modCol; ctx.lineWidth=1; ctx.stroke();
    // Label court
    ctx.fillStyle=THEME.tx; ctx.font='7px sans-serif'; ctx.textAlign='center';
    const lbl=(node.g||'').slice(0,8);
    ctx.fillText(lbl, p.x, p.y+r+10);
  });

  // Hub central
  ctx.beginPath(); ctx.arc(cx,cy,R_HUB,0,2*Math.PI);
  const grad=ctx.createRadialGradient(cx-4,cy-4,4,cx,cy,R_HUB);
  grad.addColorStop(0,'#ffffff33');
  grad.addColorStop(1,modCol);
  ctx.fillStyle=grad; ctx.fill();
  ctx.strokeStyle='#ffffff44'; ctx.lineWidth=2; ctx.stroke();
  // Label hub — gène + HubScore
  ctx.fillStyle='#ffffff'; ctx.font='bold 9px sans-serif'; ctx.textAlign='center';
  ctx.fillText((d.hub.g||'').slice(0,10), cx, cy-5);
  ctx.font='8px sans-serif'; ctx.fillStyle='#ffffffcc';
  ctx.fillText('hub '+d.hub.hub.toFixed(3), cx, cy+7);
  // Description hub (sous le cercle, wrappée sur 2 lignes max)
  if(d.hub.desc){
    ctx.fillStyle=THEME.tx; ctx.font='8px sans-serif'; ctx.textAlign='center';
    const words=d.hub.desc.split(' ');
    let line='', lines=[];
    words.forEach(w=>{
      const test=line?line+' '+w:w;
      if(ctx.measureText(test).width>140&&line){lines.push(line);line=w;}
      else line=test;
    });
    if(line)lines.push(line);
    lines.slice(0,2).forEach((l,i)=>ctx.fillText(l, cx, cy+R_HUB+14+i*13));
  }

  // Titre et infos
  ctx.fillStyle=THEME.tx; ctx.font='bold 12px sans-serif'; ctx.textAlign='center';
  ctx.fillText('Module '+mod+' — '+d.n_total+' protéines', W/2, 22);

  // Avertissement TOM
  ctx.fillStyle=THEME.tx3; ctx.font='9px sans-serif'; ctx.textAlign='center';
  ctx.fillText('⚠ Edges simulés par HubScore (matrice TOM non exportée)', W/2, H-8);

  // Légende HubScore
  ctx.fillStyle=THEME.tx2; ctx.font='8px sans-serif'; ctx.textAlign='left';
  ctx.fillText('Épaisseur arête ∝ HubScore  ('+d.h_min.toFixed(2)+' – '+d.h_max.toFixed(2)+')',
    10, H-8);

  // Stocker positions pour tooltip
  canvas._wgcnaPos=positions; canvas._wgcnaNodes=nodes;
  canvas._wgcnaHub={x:cx,y:cy,r:R_HUB,data:d.hub};
  canvas._wgcnaR=R_NODE;

  const tip=document.getElementById('wgcnaNetTip');
  canvas.onmousemove=function(e){
    const rect=canvas.getBoundingClientRect();
    const mx=(e.clientX-rect.left)*(W/rect.width);
    const my=(e.clientY-rect.top)*(H/rect.height);
    // Hub ?
    const h=canvas._wgcnaHub;
    const dh=Math.sqrt((mx-h.x)**2+(my-h.y)**2);
    if(dh<=h.r+4){
      if(tip){
        tip.style.display='block';
        tip.style.left=(e.clientX+12)+'px'; tip.style.top=(e.clientY-28)+'px';
        tip.innerHTML='<b>'+h.data.g+'</b> <span style="color:#f1c40f">HUB</span><br>'
          +'HubScore: '+h.data.hub+'<br>'
          +'<span style="color:'+THEME.tx2+';font-size:9px;">'+h.data.desc+'</span>';
      }
      canvas.style.cursor='pointer';
      return;
    }
    // Spokes
    let best=null, bestD=1e9;
    canvas._wgcnaPos.forEach((p,i)=>{
      const dist=Math.sqrt((mx-p.x)**2+(my-p.y)**2);
      if(dist<bestD){bestD=dist;best=i;}
    });
    const rN=canvas._wgcnaR;
    if(best!==null && bestD<=rN+6){
      const node=canvas._wgcnaNodes[best];
      if(tip){
        tip.style.display='block';
        tip.style.left=(e.clientX+12)+'px'; tip.style.top=(e.clientY-28)+'px';
        tip.innerHTML='<b>'+node.g+'</b><br>'
          +'HubScore: '+node.hub+'<br>'
          +'<span style="color:'+THEME.tx2+';font-size:9px;">'+node.desc+'</span>';
      }
      canvas.style.cursor='pointer';
    } else {
      if(tip)tip.style.display='none';
      canvas.style.cursor='default';
    }
  };
  canvas.onmouseleave=function(){
    if(tip)tip.style.display='none';
    canvas.style.cursor='default';
  };
}
function initWGCNANetwork(){
  const sel=document.getElementById('wgcnaNetMod');
  if(!sel||sel.options.length)return;
  Object.keys(WGCNA_NET).forEach(mod=>{
    const o=document.createElement('option'); o.value=mod;
    o.textContent=mod.charAt(0).toUpperCase()+mod.slice(1)+
      ' ('+WGCNA_NET[mod].n_total+' prot.)';
    sel.appendChild(o);
  });
  sel.onchange=drawWGCNANetwork;
  drawWGCNANetwork();
}\
"""


WGCNA_TOP5_PATCH_JS = """\
/* ── WGCNA TOP5 : description complète + export XLSX ── */
(function(){
  // Surcharge renderWGCNATable pour ajouter description complète + bouton export
  var _origRender = window.renderWGCNATable;
  window.renderWGCNATable = function(){
    if(_origRender) _origRender();
    // Ajouter/mettre à jour le bouton export WGCNA si absent
    if(!document.getElementById('wgcnaExportBtn')){
      var countDiv = document.getElementById('wgcnaCount');
      if(countDiv){
        var btn = document.createElement('button');
        btn.id = 'wgcnaExportBtn';
        btn.className = 'exp-btn';
        btn.textContent = '\\u2b07 Export XLSX';
        btn.style.cssText = 'margin-left:12px;padding:3px 10px;font-size:10px;';
        btn.onclick = exportWGCNATable;
        countDiv.parentNode && countDiv.parentNode.insertBefore(btn, countDiv.nextSibling);
      }
    }
  };

  // Export XLSX de la table WGCNA filtrée (gène, module, HubScore, description)
  window.exportWGCNATable = function(){
    var mod = document.getElementById('wgcnaMod').value;
    var search = (document.getElementById('wgcnaSearch').value||'').toLowerCase().trim();
    var rows = WGCNA_ROWS.slice();
    if(mod !== 'all') rows = rows.filter(function(r){ return r.mod === mod; });
    if(search) rows = rows.filter(function(r){
      return r.g.toLowerCase().includes(search) || (r.desc||'').toLowerCase().includes(search);
    });
    rows.sort(function(a,b){ return b.hub - a.hub; });
    var data = rows.map(function(r){
      return {
        'Gene':        r.g,
        'Module':      r.mod,
        'HubScore':    r.hub,
        'Description': r.desc || ''
      };
    });
    var fn = 'proteogen_WGCNA_' + (mod === 'all' ? 'tous_modules' : mod) + '.xlsx';
    if(typeof makeWb === 'function' && typeof xls === 'function'){
      xls(makeWb([{name: 'WGCNA_' + mod.slice(0,25), data: data}]), fn);
    } else {
      // Fallback CSV si XLSX non disponible
      var lines = ['Gene,Module,HubScore,Description'];
      data.forEach(function(r){
        lines.push([r.Gene, r.Module, r.HubScore,
          '"' + (r.Description||'').replace(/"/g,'""') + '"'].join(','));
      });
      var blob = new Blob([lines.join('\\n')], {type:'text/csv'});
      var a = document.createElement('a');
      a.href = URL.createObjectURL(blob);
      a.download = fn.replace('.xlsx','.csv');
      a.click();
    }
  };

  // Patch renderWGCNATable pour afficher la description complète dans le titre de colonne
  // et étendre la troncature à 80 chars au lieu de 55
  var _origRender2 = window.renderWGCNATable;
  window.renderWGCNATable = function(){
    var mod = document.getElementById('wgcnaMod').value;
    var search = (document.getElementById('wgcnaSearch').value||'').toLowerCase().trim();
    var rows = WGCNA_ROWS.slice();
    if(mod !== 'all') rows = rows.filter(function(r){ return r.mod === mod; });
    if(search) rows = rows.filter(function(r){
      return r.g.toLowerCase().includes(search) || (r.desc||'').toLowerCase().includes(search);
    });
    rows.sort(function(a,b){ return b.hub - a.hub; });
    var modColors = {blue:'#388bfd',turquoise:'#00bcd4',green:'#3fb950',yellow:'#d29922',
                     red:'#f85149',brown:'#cd853f',black:THEME.tx2};
    var tbody = document.getElementById('wgcnaBody');
    if(!tbody) return;
    tbody.innerHTML = '';
    rows.slice(0,300).forEach(function(r){
      var tr = document.createElement('tr');
      var desc = r.desc || '';
      var shortDesc = desc.length > 80 ? desc.slice(0,78) + '\\u2026' : desc;
      tr.innerHTML =
        '<td style="color:'+THEME.tx+';font-weight:600;">' + r.g + '</td>' +
        '<td><span style="display:inline-block;padding:2px 8px;border-radius:10px;font-size:10px;' +
          'background:' + (modColors[r.mod]||THEME.tx3) + '22;color:' + (modColors[r.mod]||THEME.tx3) +
          ';font-weight:600;">' + r.mod + '</span></td>' +
        '<td style="color:var(--bl);font-weight:600;">' + r.hub.toFixed(4) + '</td>' +
        '<td style="font-size:11px;color:var(--tx2);" title="' + desc.replace(/"/g,"&quot;") + '">' +
          shortDesc + '</td>';
      tbody.appendChild(tr);
    });
    var countEl = document.getElementById('wgcnaCount');
    if(countEl) countEl.textContent = rows.length + ' protéines (max 300 affichées)';
    // Bouton export
    if(!document.getElementById('wgcnaExportBtn')){
      var btn = document.createElement('button');
      btn.id = 'wgcnaExportBtn';
      btn.className = 'exp-btn';
      btn.textContent = '\\u2b07 Export XLSX';
      btn.style.cssText = 'margin-left:12px;padding:3px 10px;font-size:10px;';
      btn.onclick = exportWGCNATable;
      if(countEl) countEl.parentNode && countEl.parentNode.insertBefore(btn, countEl.nextSibling);
    }
  };
})();\
"""




# ──────────────────────────────────────────────────────────────────────────────
# Patch JS — GO Bubble plot + Table filtrée
# ──────────────────────────────────────────────────────────────────────────────

GO_BUBBLE_JS = """\
/* ── GO BUBBLE PLOT + TABLE ── */
function drawGOBubble(){
  if(!GO_BUBBLE||!Object.keys(GO_BUBBLE).length)return;
  const sel=document.getElementById('goBubbleContrast');
  const srcSel=document.getElementById('goBubbleSrc');
  const contrast=sel?sel.value:Object.keys(GO_BUBBLE)[0];
  const srcFilter=srcSel?srcSel.value:'all';
  let data=(GO_BUBBLE[contrast]||[]);
  if(srcFilter!=='all') data=data.filter(d=>d.src===srcFilter);
  data=data.slice().sort((a,b)=>b.lp-a.lp).slice(0,40);
  if(!data.length)return;

  const canvas=document.getElementById('goBubbleCanvas');
  if(!canvas)return;
  const dpr=devicePixelRatio||1;
  const lW=200,rW=80,tH=36,bH=50,PW=520,PH=Math.max(300,data.length*22);
  const W=lW+PW+rW,H=tH+PH+bH;
  canvas.width=W*dpr;canvas.height=H*dpr;
  canvas.style.width=W+'px';canvas.style.height=H+'px';
  const ctx=canvas.getContext('2d');
  ctx.scale(dpr,dpr);
  ctx.clearRect(0,0,W,H);

  // Plages
  const lpMax=Math.max(...data.map(d=>d.lp))*1.1||1;
  const isMax=Math.max(...data.map(d=>d.is))||1;
  const SRC_COL={'GO:BP':'#388bfd','GO:MF':'#3fb950','GO:CC':'#d29922','?':THEME.tx2};
  const R_MIN=5,R_MAX=20;

  function toX(lp){return lW+lp/lpMax*PW;}
  function toY(i){return tH+i*22+11;}
  function toR(is){return Math.min(R_MIN+(is/isMax)*(R_MAX-R_MIN), R_MAX);}

  // Titre
  ctx.fillStyle=THEME.tx;ctx.font='bold 11px sans-serif';ctx.textAlign='center';
  ctx.fillText('GO Enrichment — '+contrast.replace(/_vs_/,' vs ').replace(/_/g,' '),
    lW+PW/2, 20);

  // Grille X
  ctx.strokeStyle=THEME.bg3;ctx.lineWidth=1;
  [0,1,2,3,4].forEach(v=>{
    if(v>lpMax)return;
    const x=toX(v);
    ctx.beginPath();ctx.moveTo(x,tH);ctx.lineTo(x,tH+PH);ctx.stroke();
    ctx.fillStyle=THEME.tx2;ctx.font='8px sans-serif';ctx.textAlign='center';
    ctx.fillText(v,x,tH+PH+14);
  });
  ctx.fillStyle=THEME.tx2;ctx.font='9px sans-serif';ctx.textAlign='center';
  ctx.fillText('-log\\u2081\\u2080(p-value)',lW+PW/2,tH+PH+30);

  // Ligne p=0.05
  const x05=toX(-Math.log10(0.05));
  ctx.strokeStyle='#f85149';ctx.lineWidth=1;ctx.setLineDash([4,3]);
  ctx.beginPath();ctx.moveTo(x05,tH);ctx.lineTo(x05,tH+PH);ctx.stroke();
  ctx.setLineDash([]);
  ctx.fillStyle='#f85149';ctx.font='8px sans-serif';ctx.textAlign='left';
  ctx.fillText('p=0.05',x05+3,tH+10);

  // Points et labels
  data.forEach((d,i)=>{
    const x=toX(d.lp),y=toY(i);
    const r=toR(d.is);
    const col=SRC_COL[d.src]||THEME.tx2;
    // z_score : opacité/couleur du remplissage
    const alpha=d.z>=0?'cc':'66';
    ctx.beginPath();ctx.arc(x,y,r,0,2*Math.PI);
    ctx.fillStyle=col+alpha;ctx.fill();
    ctx.strokeStyle=col;ctx.lineWidth=1;ctx.stroke();
    // Label terme
    ctx.fillStyle=THEME.tx;ctx.font='9px sans-serif';ctx.textAlign='right';
    const lbl=d.term.length>32?d.term.slice(0,30)+'\\u2026':d.term;
    ctx.fillText(lbl,lW-8,y+3);
    // Source badge
    ctx.fillStyle=col;ctx.font='bold 7px sans-serif';ctx.textAlign='left';
    ctx.fillText(d.src.replace('GO:',''),lW+PW+4,y+3);
  });

  // Légende taille (valeurs dérivées du max réel pour rester cohérentes)
  const lgX=lW+PW+30,lgY=tH+60;
  ctx.fillStyle=THEME.tx2;ctx.font='bold 8px sans-serif';ctx.textAlign='center';
  ctx.fillText('Taille',lgX,lgY-14);
  var _legVals=[Math.max(1,Math.round(isMax)),
                Math.max(1,Math.round(isMax/2)),
                Math.max(1,Math.round(isMax/4))];
  _legVals=_legVals.filter((v,i,a)=>a.indexOf(v)===i);  // dédoublonne
  var _accY=lgY;
  _legVals.forEach(function(is){
    var r=toR(is);
    var y2=_accY+r;
    ctx.beginPath();ctx.arc(lgX,y2,r,0,2*Math.PI);
    ctx.fillStyle='#388bfd44';ctx.fill();
    ctx.strokeStyle='#388bfd';ctx.lineWidth=1;ctx.stroke();
    ctx.fillStyle=THEME.tx2;ctx.font='7px sans-serif';ctx.textAlign='left';
    ctx.fillText(is,lgX+r+5,y2+3);
    _accY=y2+r+10;
  });

  // Stocker pour tooltip
  canvas._goData=data;canvas._goToX=toX;canvas._goToY=toY;canvas._goToR=toR;
  const tip=document.getElementById('goBubbleTip');
  canvas.onmousemove=function(e){
    const rect=canvas.getBoundingClientRect();
    const mx=(e.clientX-rect.left)*(W/rect.width);
    const my=(e.clientY-rect.top)*(H/rect.height);
    let best=null,bestD=1e9;
    data.forEach((d,i)=>{
      const dx=toX(d.lp)-mx,dy=toY(i)-my;
      const dist=Math.sqrt(dx*dx+dy*dy);
      if(dist<bestD){bestD=dist;best={d,i};}
    });
    if(tip&&best&&bestD<toR(best.d.is)+6){
      tip.style.display='block';
      tip.style.left=(e.clientX+12)+'px';tip.style.top=(e.clientY-28)+'px';
      const d=best.d;
      tip.innerHTML='<b>'+d.term+'</b><br>'+d.src+' · '+d.tid+'<br>'+
        'p='+d.p.toExponential(2)+'  z='+d.z+'  n='+d.is;
    } else if(tip){tip.style.display='none';}
  };
  canvas.onmouseleave=function(){if(tip)tip.style.display='none';};
  // Clic → filtrer table
  canvas.onclick=function(e){
    const rect=canvas.getBoundingClientRect();
    const mx=(e.clientX-rect.left)*(W/rect.width);
    const my=(e.clientY-rect.top)*(H/rect.height);
    data.forEach((d,i)=>{
      const dx=toX(d.lp)-mx,dy=toY(i)-my;
      if(Math.sqrt(dx*dx+dy*dy)<toR(d.is)+6){
        var si=document.getElementById('goTableSearch');
        if(si){si.value=d.term;filterGOTable();}
      }
    });
  };
}

function initGOBubble(){
  const sel=document.getElementById('goBubbleContrast');
  if(!sel||sel.options.length)return;
  Object.keys(GO_BUBBLE).forEach(c=>{
    const o=document.createElement('option');o.value=c;
    o.textContent=c.replace(/_vs_/,' vs ').replace(/_/g,' ');sel.appendChild(o);
  });
  sel.onchange=function(){drawGOBubble();renderGOTable();};
  const srcSel=document.getElementById('goBubbleSrc');
  if(srcSel){srcSel.onchange=function(){drawGOBubble();renderGOTable();};}
  drawGOBubble();
  renderGOTable();
}

function renderGOTable(){
  if(!GO_BUBBLE||!Object.keys(GO_BUBBLE).length)return;
  const sel=document.getElementById('goBubbleContrast');
  const srcSel=document.getElementById('goBubbleSrc');
  const contrast=sel?sel.value:Object.keys(GO_BUBBLE)[0];
  const srcFilter=srcSel?srcSel.value:'all';
  const q=(document.getElementById('goTableSearch').value||'').toLowerCase().trim();
  let data=(GO_BUBBLE[contrast]||[]).slice();
  if(srcFilter!=='all') data=data.filter(d=>d.src===srcFilter);
  if(q) data=data.filter(d=>d.term.toLowerCase().includes(q)||d.tid.toLowerCase().includes(q));
  data.sort((a,b)=>a.p-b.p);
  const SRC_COL={'GO:BP':'#388bfd','GO:MF':'#3fb950','GO:CC':'#d29922'};
  const tbody=document.getElementById('goTableBody');
  if(!tbody)return;
  tbody.innerHTML='';
  data.slice(0,200).forEach(d=>{
    const tr=document.createElement('tr');
    tr.style.borderBottom='1px solid var(--bd)';
    tr.style.cursor='pointer';
    const col=SRC_COL[d.src]||THEME.tx3;
    tr.innerHTML=
      '<td style="padding:4px 6px;font-size:10px;"><span style="display:inline-block;'+
        'padding:1px 6px;border-radius:10px;background:'+col+'22;color:'+col+
        ';font-weight:700;font-size:9px;">'+d.src.replace('GO:','')+'</span></td>'+
      '<td style="padding:4px 6px;font-size:11px;color:var(--tx);">'+d.term+'</td>'+
      '<td style="padding:4px 6px;font-family:monospace;font-size:9px;color:var(--tx2);">'+d.tid+'</td>'+
      '<td style="padding:4px 6px;text-align:right;font-size:10px;color:var(--tx);">'+d.p.toExponential(2)+'</td>'+
      '<td style="padding:4px 6px;text-align:right;font-size:10px;color:'+(d.z>=0?'#3fb950':'#388bfd')+';font-weight:700;">'+d.z.toFixed(3)+'</td>'+
      '<td style="padding:4px 6px;text-align:center;font-size:10px;color:var(--tx);">'+d.is+'</td>'+
      '<td style="padding:4px 6px;text-align:right;font-size:10px;color:var(--tx2);">'+(d.gr*100).toFixed(1)+'%</td>';
    tr.onclick=function(){
      var si=document.getElementById('goTableSearch');
      if(si){si.value=d.term;filterGOTable();}
    };
    tbody.appendChild(tr);
  });
  const cnt=document.getElementById('goTableCount');
  if(cnt)cnt.textContent=data.length+' termes';
}

window.filterGOTable=function(){renderGOTable();drawGOBubble();};

function exportGOBubble(){
  exportCanvas('goBubbleCanvas','proteogen_GO_bubble_'+
    (document.getElementById('goBubbleContrast').value||''));
}
function exportGOTable(){
  const sel=document.getElementById('goBubbleContrast');
  const c=sel?sel.value:Object.keys(GO_BUBBLE)[0];
  const data=(GO_BUBBLE[c]||[]).slice().sort((a,b)=>a.p-b.p);
  const lines=['Source,Term,Term_ID,p_value,z_score,intersection_size,gene_ratio,genes'];
  data.forEach(d=>{
    const esc=v=>'"'+String(v||'').replace(/"/g,'""')+'"';
    lines.push([d.src,esc(d.term),d.tid,d.p,d.z,d.is,d.gr,esc(d.genes)].join(','));
  });
  const blob=new Blob([lines.join('\\n')],{type:'text/csv'});
  const a=document.createElement('a');
  a.href=URL.createObjectURL(blob);
  a.download='proteogen_GO_'+c+'.csv';
  a.click();
}\
"""


def patch_go_bubble_js(html):
    """Injecte drawGOBubble, renderGOTable et les helpers GO avant </script>."""
    pos = html.rfind('</script>')
    if pos == -1:
        print("  [warn] patch_go_bubble_js : </script> introuvable.")
        return html
    html = html[:pos] + "\n\n" + GO_BUBBLE_JS + "\n" + html[pos:]
    print("  patch_go_bubble_js : GO bubble + table injectés.")
    return html


# HTML à injecter dans #gopage (remplace la section images statiques)
GO_BUBBLE_HTML = """\
<!-- Suppression des images GO statiques, remplacement par bubble plot + table -->
<div class="panel">
  <div class="ph">
    <h2>GO Enrichment — Bubble Plot</h2>
    <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap;">
      <select id="goBubbleContrast" style="background:var(--bg2);border:1px solid var(--bd);color:var(--tx);border-radius:4px;padding:3px 8px;font-size:11px;"></select>
      <select id="goBubbleSrc" style="background:var(--bg2);border:1px solid var(--bd);color:var(--tx);border-radius:4px;padding:3px 8px;font-size:11px;">
        <option value="all">All sources</option>
        <option value="GO:BP">GO:BP</option>
        <option value="GO:MF">GO:MF</option>
        <option value="GO:CC">GO:CC</option>
        <option value="REAC">Reactome</option>
        <option value="KEGG">KEGG</option>
      </select>
      <button class="exp-btn" onclick="exportGOBubble()" style="padding:3px 9px;font-size:10px;">&#11015; PNG</button>
    </div>
  </div>
  <canvas id="goBubbleCanvas" style="display:block;width:100%;"></canvas>
  <div id="goBubbleTip" style="position:fixed;display:none;background:var(--bg2);border:1px solid var(--bd);border-radius:6px;padding:6px 10px;font-size:11px;color:var(--tx);pointer-events:none;z-index:999;max-width:320px;"></div>
</div>

<div class="panel">
  <div class="ph">
    <h2>Termes GO enrichis</h2>
    <div style="display:flex;gap:8px;align-items:center;">
      <input id="goTableSearch" type="text" placeholder="Filtrer terme / ID..." oninput="filterGOTable()"
        style="background:var(--bg2);border:1px solid var(--bd);color:var(--tx);border-radius:4px;padding:3px 8px;font-size:11px;width:200px;">
      <span id="goTableCount" style="font-size:10px;color:var(--tx2);"></span>
      <button class="exp-btn" onclick="exportGOTable()" style="padding:3px 9px;font-size:10px;">&#11015; CSV</button>
    </div>
  </div>
  <div style="overflow-y:auto;max-height:400px;">
    <table style="width:100%;border-collapse:collapse;">
      <thead><tr style="position:sticky;top:0;background:var(--bg2);">
        <th style="padding:4px 6px;text-align:left;font-size:10px;color:var(--tx2);border-bottom:1px solid var(--bd);font-weight:600;">Source</th>
        <th style="padding:4px 6px;text-align:left;font-size:10px;color:var(--tx2);border-bottom:1px solid var(--bd);font-weight:600;">Terme</th>
        <th style="padding:4px 6px;text-align:left;font-size:10px;color:var(--tx2);border-bottom:1px solid var(--bd);font-weight:600;">ID</th>
        <th style="padding:4px 6px;text-align:right;font-size:10px;color:var(--tx2);border-bottom:1px solid var(--bd);font-weight:600;">p-value</th>
        <th style="padding:4px 6px;text-align:right;font-size:10px;color:var(--tx2);border-bottom:1px solid var(--bd);font-weight:600;">z-score</th>
        <th style="padding:4px 6px;text-align:center;font-size:10px;color:var(--tx2);border-bottom:1px solid var(--bd);font-weight:600;">N gènes</th>
        <th style="padding:4px 6px;text-align:right;font-size:10px;color:var(--tx2);border-bottom:1px solid var(--bd);font-weight:600;">Gene ratio</th>
      </tr></thead>
      <tbody id="goTableBody"></tbody>
    </table>
  </div>
</div>\
"""

def patch_wgcna_network_js(html):
    """Injecte drawWGCNANetwork(), initWGCNANetwork() et WGCNA_TOP5_PATCH_JS avant </script>."""
    pos = html.rfind('</script>')
    if pos == -1:
        print("  [warn] patch_wgcna_network_js : </script> introuvable.")
        return html
    inject = "\n\n" + DRAW_WGCNA_NETWORK_JS + "\n\n" + WGCNA_TOP5_PATCH_JS + "\n"
    html = html[:pos] + inject + html[pos:]
    print("  patch_wgcna_network_js : network WGCNA + top5 patch injectés (%d chars)." % len(inject))
    return html


# ──────────────────────────────────────────────────────────────────────────────
# Patch HTML — injection des canvas/UI de l'onglet QC dans le template
# ──────────────────────────────────────────────────────────────────────────────

# Bloc HTML complet de l'onglet QC : inséré dans le premier <div class="tab-content">
# du dashboard. Les canvas sont liés aux fonctions JS injectées par patch_qc_figures()
# et patch_umap_js(). Les appels JS se font via onclick/onload.
QC_TAB_HTML = (
    '<div class="panel">\n'
    '  <div class="ph"><h2>&#9989; Rapport de Contr\u00f4le Qualit\u00e9</h2></div>\n'
    '  <div id="qcReportPanel"></div>\n'
    '</div>\n'
) + RANKED_CV_HTML + """
<div class="panel">
  <div class="ph"><h2>UMAP</h2><button class="exp-btn" onclick="exportCanvas('umapCanvas','proteogen_UMAP')" style="padding:3px 9px;font-size:10px;">&#11015; PNG</button></div>
  <canvas id="umapCanvas" style="display:block;width:100%;"></canvas>
  <div id="umapTip" style="position:fixed;display:none;background:var(--bg2);border:1px solid var(--bd);border-radius:6px;padding:6px 10px;font-size:11px;color:var(--tx);pointer-events:none;z-index:999;"></div>
</div>
<div class="row2">
  <div class="panel">
    <div class="ph"><h2>Distribution LFQ (post-imputation)</h2><button class="exp-btn" onclick="exportCanvas('violinCanvas','proteogen_violin')" style="padding:3px 9px;font-size:10px;">&#11015; PNG</button></div>
    <canvas id="violinCanvas" style="display:block;width:100%;"></canvas>
  </div>
  <div class="panel">
    <div class="ph"><h2>Valeurs manquantes (avant imputation)</h2><button class="exp-btn" onclick="exportCanvas('missingCanvas','proteogen_missing')" style="padding:3px 9px;font-size:10px;">&#11015; PNG</button></div>
    <canvas id="missingCanvas" style="display:block;width:100%;"></canvas>
  </div>
</div>
<div class="row2">
  <div class="panel">
    <div class="ph"><h2>MA Plot</h2><div style="display:flex;gap:6px;align-items:center;"><select id="maContrast" style="background:var(--bg2);border:1px solid var(--bd);color:var(--tx);border-radius:4px;padding:3px 8px;font-size:11px;"></select><button class="exp-btn" onclick="exportCanvas('maCanvas','proteogen_MA_'+document.getElementById('maContrast').value)" style="padding:3px 9px;font-size:10px;">&#11015; PNG</button></div></div>
    <canvas id="maCanvas" style="display:block;width:100%;"></canvas>
    <div id="maTip" style="position:fixed;display:none;background:var(--bg2);border:1px solid var(--bd);border-radius:6px;padding:6px 10px;font-size:11px;color:var(--tx);pointer-events:none;z-index:999;"></div>
  </div>
  <div class="panel">
    <div class="ph"><h2>Corr. inter-r\u00e9plicats</h2><div style="display:flex;gap:6px;align-items:center;"><select id="repScatterCond" style="background:var(--bg2);border:1px solid var(--bd);color:var(--tx);border-radius:4px;padding:3px 8px;font-size:11px;"></select><button class="exp-btn" onclick="exportCanvas('repScatterCanvas','proteogen_repl_'+document.getElementById('repScatterCond').value)" style="padding:3px 9px;font-size:10px;">&#11015; PNG</button></div></div>
    <canvas id="repScatterCanvas" style="display:block;width:100%;"></canvas>
  </div>
</div>
"""

WGCNA_NET_HTML = """\
<div class="panel">
  <div class="ph"><h2>Network de co-expression (hub-centric)</h2><div style="display:flex;gap:6px;align-items:center;"><select id="wgcnaNetMod" style="background:var(--bg2);border:1px solid var(--bd);color:var(--tx);border-radius:4px;padding:3px 8px;font-size:11px;"></select><button class="exp-btn" onclick="exportCanvas('wgcnaNetCanvas','proteogen_WGCNA_'+document.getElementById('wgcnaNetMod').value)" style="padding:3px 9px;font-size:10px;">&#11015; PNG</button></div></div>
  <canvas id="wgcnaNetCanvas" style="display:block;width:100%;"></canvas>
  <div id="wgcnaNetTip" style="position:fixed;display:none;background:var(--bg2);border:1px solid var(--bd);border-radius:6px;padding:6px 10px;font-size:11px;color:var(--tx);pointer-events:none;z-index:999;"></div>
  <p style="font-size:9px;color:var(--tx2);margin-top:8px;">&#9888; Edges simul\u00e9s par HubScore \u2014 matrice TOM non export\u00e9e</p>
</div>
"""


# Script d'initialisation des figures QC (appelé au clic sur l'onglet QC)
QC_INIT_SCRIPT = """\
<script>
(function(){
  var _qcInit = false;
  function onQcTab(){
    if(_qcInit) return;
    _qcInit = true;
    // requestAnimationFrame garantit que le layout est calculé (offsetWidth > 0)
    // avant de dessiner — critique sous Firefox (display:none -> block)
    // Chaque rendu est isolé : une fonction qui plante ne doit pas emporter
    // tout l'onglet (sinon clic = page figée sans message).
    function _safe(name, fn){
      try { if(typeof fn === 'function') fn(); }
      catch(e){ console.error('[QC] '+name+' a échoué :', e); }
    }
    requestAnimationFrame(function(){
      _safe('drawUMAP', window.drawUMAP);
      _safe('drawViolinPlot', window.drawViolinPlot);
      _safe('initMAPlot', window.initMAPlot);
      _safe('initRepScatter', window.initRepScatter);
      _safe('drawMissingValues', window.drawMissingValues);
      _safe('drawRankedAbundance', window.drawRankedAbundance);
      _safe('initCVPlot', window.initCVPlot);
      _safe('renderQCReport', window.renderQCReport);
      requestAnimationFrame(function(){
        _safe('drawPCA', window.drawPCA);
        _safe('drawScatter', window.drawScatter);
      });
    });
  }
  // Monkey-patch showPage — exécuté immédiatement (en fin de body)
  var _orig = window.showPage;
  window.showPage = function(id){
    if(_orig) _orig(id);
    if(id === 'qcpage') onQcTab();
    if(id === 'wgcna' && typeof initWGCNANetwork === 'function') initWGCNANetwork();
    if(id === 'overview' && typeof renderAbout === 'function') renderAbout();
    if(id === 'gopage'){
      if(typeof initGO === 'function') initGO();
      if(typeof initGOBubble === 'function') initGOBubble();
      if(typeof drawGOHeatmap === 'function') requestAnimationFrame(function(){
        drawGOHeatmap();
        var b=document.getElementById('goHmExportBtn');
        if(b) b.onclick=function(){exportCanvas('goHmCanvas','proteogen_GO_heatmap');};
        var s=document.getElementById('goHmSrc');
        if(s) s.onchange=drawGOHeatmap;
        // Brancher renderGO sur le sélecteur de contrastes GO
        var goBtns=document.querySelectorAll('#goBtns button');
        goBtns.forEach(function(btn){
          btn.addEventListener('click',function(){
            if(typeof renderGO==='function') setTimeout(function(){
              var c=typeof currentGOContrast!=='undefined'?currentGOContrast:null;
              renderGO(c);
            },50);
          });
        });
      });
    }
    if(id === 'volcano' && typeof initVolcanoComp === 'function') initVolcanoComp();
  };
  // Appel initial si overview est déjà active au chargement
  if(typeof renderAbout === 'function') renderAbout();
})();
</script>\
"""




def patch_gopage_html(html):
    """Supprime les images GO statiques et le bloc goFigImg/goFigsPanel,
    puis injecte le bubble plot + table dans #gopage.
    """
    import re as _re

    # Supprimer goFigsPanel s'il reste
    p1 = _re.compile(r'<div[^>]*id=[\x22\x27]goFigsPanel[\x22\x27][^>]*>.*?</div>\s*\n\s*</div>', _re.DOTALL)
    if p1.search(html):
        html = p1.sub('', html, count=1)
        print("  patch_gopage_html : goFigsPanel supprimé.")

    # Supprimer le bloc goFigNoData + goFigImg (résidu si pas dans goFigsPanel)
    p2 = _re.compile(r'<div[^>]*id=[\x22\x27]goFigNoData[\x22\x27].*?</div>\s*\n\s*<div[^>]*>\s*\n\s*<img[^>]*id=[\x22\x27]goFigImg[\x22\x27].*?</div>\s*\n\s*</div>', _re.DOTALL)
    if p2.search(html):
        html = p2.sub('', html, count=1)
        print("  patch_gopage_html : bloc goFigImg supprimé.")

    # Supprimer les radio buttons goFigTabs
    p3 = _re.compile(r'<div[^>]*id=[\x22\x27]goFigTabs[\x22\x27].*?</div>', _re.DOTALL)
    if p3.search(html):
        html = p3.sub('', html, count=1)

    # Neutraliser les références JS aux éléments GO supprimés du DOM
    for stub in [
        ("const img=document.getElementById('goFigImg');",
         "const img=document.getElementById('goFigImg')||{style:{},src:'',alt:''};"),
        ("const noData=document.getElementById('goFigNoData');",
         "const noData=document.getElementById('goFigNoData')||{style:{}};"),
        ("document.querySelectorAll('input[name=\"goFig\"]').forEach(r=>r.onchange=",
         "//removed: document.querySelectorAll('input[name=\"goFig\"]').forEach(r=>r.onchange="),
    ]:
        html = html.replace(stub[0], stub[1])

    # Supprimer les panels Chart.js natifs (goZChart + goSrcChart)
    # remplacés par le bubble plot et la heatmap cross-contrastes
    for panel_id in ['goZChart', 'goSrcChart']:
        p_chart = _re.compile(
            r'<div class=["\x27]panel["\x27][^>]*>(?:(?!</div>).)*' + panel_id + r'.*?</div>\s*</div>',
            _re.DOTALL
        )
        if p_chart.search(html):
            html = p_chart.sub('', html, count=1)
            print(f"  patch_gopage_html : panel {panel_id} supprimé.")

    # Injecter GO_BUBBLE_HTML avant <!-- HEATMAP -->
    m = _re.search(r'(</div>)\s*\n\s*<!-- HEATMAP -->', html)
    if m:
        insert_pos = m.start(1)
        html = html[:insert_pos] + '\n' + GO_BUBBLE_HTML + '\n' + html[insert_pos:]
        print("  patch_gopage_html : GO bubble + table injectés dans #gopage.")
    else:
        print("  [warn] patch_gopage_html : fermeture gopage introuvable.")

    return html


def patch_qc_tab_html(html):
    """Injecte les canvas QC dans #qcpage et le network WGCNA dans #wgcna.

    Pour #qcpage : le template a une structure imbriquée (row2 > panel > ph > ...).
    On cherche la fermeture du dernier panel natif (Scatter) et on insère après.

    Pour #wgcna : on cherche la fermeture du premier panel natif et on insère après.

    Idempotent sur umapCanvas.
    """
    import re as _re

    if 'id="umapCanvas"' in html:
        print("  patch_qc_tab_html : déjà injecté, skip.")
        if 'onQcTab' not in html:
            pos = html.find('<!--PROTEOGEN_BODY_END-->')
            if pos == -1:
                real_body = _re.search(r'</body\s*>\s*</html\s*>', html, _re.IGNORECASE)
                pos = real_body.start() if real_body else -1
            if pos != -1:
                html = html[:pos] + QC_INIT_SCRIPT + '\n' + html[pos:]
        return html

    # ── 0. Injection du panneau About dans #overview ───────────────────────────
    if 'id="aboutPanel"' not in html:
        idx_ov = html.find('id="overview"')
        if idx_ov > 0:
            # Insérer après le div#kpiGrid (premier panel de l'overview)
            idx_kpi = html.find('id="kpiGrid"', idx_ov)
            if idx_kpi > 0:
                end_kpi = html.find('</div>', idx_kpi) + 6
                html = html[:end_kpi] + '\n' + ABOUT_HTML + html[end_kpi:]
                print('  patch_qc_tab_html : panneau About injecté dans #overview.')

    # ── 1. Injection dans #qcpage ─────────────────────────────────────────────
    # La jonction entre qcpage et la page suivante est : </div>\n\n<!-- WGCNA -->\n
    # On insère juste avant cette jonction
    m_qc = _re.search(r'(id=["\']qcpage["\'].*?)(</div>\s*\n\s*<!--[^>]*-->\s*\n\s*<div[^>]+id=["\']wgcna["\'])',
                      html, _re.DOTALL)
    if m_qc:
        insert_pos = m_qc.start(2)
        html = html[:insert_pos] + '\n' + QC_TAB_HTML + '\n' + html[insert_pos:]
        print("  patch_qc_tab_html : figures QC injectées dans #qcpage.")
    else:
        # fallback : avant le marqueur de body
        pos = html.find('<!--PROTEOGEN_BODY_END-->')
        if pos == -1:
            real_body = _re.search(r'</body\s*>\s*</html\s*>', html, _re.IGNORECASE)
            pos = real_body.start() if real_body else -1
        if pos != -1:
            html = html[:pos] + QC_TAB_HTML + '\n' + html[pos:]
        print("  patch_qc_tab_html : figures QC injectées avant </body> (fallback).")

    # ── 2. Injection dans #wgcna ──────────────────────────────────────────────
    if 'id="wgcnaNetCanvas"' not in html:
        idx_wg = html.find('id="wgcna"')
        if idx_wg == -1:
            idx_wg = html.find("id='wgcna'")
        if idx_wg > 0:
            # La page wgcna est la dernière — elle se ferme juste avant <script>
            chunk = html[idx_wg:]
            m_end = _re.search(r'(</div>\s*\n)\s*\n\s*<script', chunk)
            if m_end:
                insert_pos = idx_wg + m_end.start(1)
                html = html[:insert_pos] + '\n' + WGCNA_NET_HTML + '\n' + html[insert_pos:]
                print("  patch_qc_tab_html : network WGCNA injecté dans #wgcna.")
            else:
                print("  [warn] patch_qc_tab_html : fermeture de #wgcna introuvable.")

    # ── 3. Script d'init — injecté tel quel, wgcna déjà géré dedans ─────────
    pos_body = html.find('<!--PROTEOGEN_BODY_END-->')
    # Fallback si le marqueur n'est pas là : chercher </body> suivi de </html>
    if pos_body == -1:
        real_body = _re.search(r'</body\s*>\s*</html\s*>', html, _re.IGNORECASE)
        pos_body = real_body.start() if real_body else -1
    if pos_body != -1:
        html = html[:pos_body] + QC_INIT_SCRIPT + '\n' + html[pos_body:]
        print("  patch_qc_tab_html : QC_INIT_SCRIPT injecté avant </body>.")

    return html


# ──────────────────────────────────────────────────────────────────────────────
# Injection + écriture
# ──────────────────────────────────────────────────────────────────────────────
def inject(template_html, data):
    # Règle du skill : concaténation, JAMAIS de f-string pour injecter du JSON
    block = (
        "const CONTRASTS="     + json.dumps(data['contrasts'], ensure_ascii=False)   + ";\n"
        "const PROTEOME_DATA=" + json.dumps(data['proteome_data'], ensure_ascii=False) + ";\n"
        "const VOLC_INDEX="    + json.dumps(data.get('volc_index', {"prot": [], "xy": {}}), ensure_ascii=False) + ";\n"
        "const GO_DATA="       + json.dumps(data['go_data'], ensure_ascii=False)     + ";\n"
        "const HEATMAP="       + json.dumps(data['heatmap'], ensure_ascii=False)     + ";\n"
        "const SAMPLE_COLS="   + json.dumps(data['sample_cols'], ensure_ascii=False) + ";\n"
        "const CONDITIONS="    + json.dumps(data['conditions'], ensure_ascii=False)  + ";\n"
        "const COND_MAP="      + json.dumps(data['cond_map'], ensure_ascii=False)    + ";\n"
        "const STATS="         + json.dumps(data['stats'], ensure_ascii=False)       + ";\n"
        "const INTERSECTIONS=" + json.dumps(data['intersections'], ensure_ascii=False) + ";\n"
        "const UPSET_DATA="    + json.dumps(data['upset'], ensure_ascii=False)       + ";\n"
        "const TOP20_PI="      + json.dumps(data['top20_pi'], ensure_ascii=False)    + ";\n"
        "const WGCNA_ROWS="    + json.dumps(data['wgcna_rows'], ensure_ascii=False)  + ";\n"
        "const WGCNA_TOP5="    + json.dumps(data['wgcna_top5'], ensure_ascii=False)  + ";\n"
        "const PCA_DATA="      + json.dumps(data['pca'], ensure_ascii=False)         + ";\n"
        "const WGCNA_HUB_MAP="  + json.dumps(data['wgcna_hub_map'], ensure_ascii=False) + ";\n"
        "const GO_NETWORK="    + json.dumps(data['go_network'], ensure_ascii=False)  + ";\n"
        "const GO_HEATMAP="    + json.dumps(data['go_heatmap'], ensure_ascii=False)  + ";\n"
        "const GO_BUBBLE="     + json.dumps(data['go_bubble'], ensure_ascii=False)   + ";\n"
        "const GO_IMAGES="     + json.dumps({}, ensure_ascii=False)                 + ";\n"  # images GO supprimées
        "const CHORD_DATA="    + json.dumps(data['chord'], ensure_ascii=False)       + ";\n"
        "const WGCNA_MODS="       + json.dumps(data['wgcna_mods'], ensure_ascii=False)    + ";\n"
        "const MODULE_TRAIT="      + json.dumps(data['module_trait'], ensure_ascii=False)  + ";\n"
        "const VIOLIN_DATA="      + json.dumps(data['violin'], ensure_ascii=False)         + ";\n"
        "const MISSING_DATA="     + json.dumps(data['missing'], ensure_ascii=False)        + ";\n"
        "const WGCNA_NET="        + json.dumps(data['wgcna_net'], ensure_ascii=False)        + ";\n"
        "const UMAP_DATA="        + json.dumps(data['umap'], ensure_ascii=False)           + ";\n"
        "const REP_SCATTER_DATA=" + json.dumps(data['rep_scatter'], ensure_ascii=False)   + ";\n"
        "const RANKED_DATA="      + json.dumps(data['ranked'], ensure_ascii=False)        + ";\n"
        "const CV_DATA="          + json.dumps(data['cv_plot'], ensure_ascii=False)       + ";\n"
        "const ABOUT_DATA="       + json.dumps(data['about'], ensure_ascii=False)         + ";\n"
        "const VOLCANO_BH="       + json.dumps({'grid': BH_GRID, 'cuts': data.get('volcano_bh', {})}, ensure_ascii=False) + ";\n"
        "const PCA_LOAD="         + json.dumps(data.get('pca_load'), ensure_ascii=False) + ";\n"
        "const QC_REPORT="        + json.dumps(data['qc_report'], ensure_ascii=False)     + ";\n"
        "const FULL_DE="          + json.dumps(data.get('full_de', {'n': [], 'c': {}}), ensure_ascii=False) + ";\n"
        "const DEP_RULE="         + json.dumps(data.get('dep_rule', {}), ensure_ascii=False) + ";\n"
        "const SAMPLE_LABELS="    + json.dumps(SAMPLE_LABELS, ensure_ascii=False) + ";\n"
        "const SCATTER_R="        + json.dumps(data.get('scatter_r', {}), ensure_ascii=False) + ";\n"
        "const GSEA_DATA="        + json.dumps(data.get('gsea', {}), ensure_ascii=False) + ";\n"
        # PROTEOME_DATA contient lp précalculé — VOLCANO et SCATTER_DATA sont des vues dérivées.
        # Les points dessinés sont SOUS-ÉCHANTILLONNÉS (max ~1500/contraste) pour
        # éviter de figer le navigateur au rendu de l'onglet QC/PCA.
        "var _NS_MAX=2500;"
        "function _subsample(arr){if(arr.length<=_NS_MAX)return arr;"
        "var step=Math.ceil(arr.length/_NS_MAX),out=[];"
        "for(var i=0;i<arr.length;i+=step)out.push(arr[i]);return out;}\n"
        "const MA_DATA=(function(){"
        "var r={};Object.keys(PROTEOME_DATA).forEach(function(c){"
        "var pts=_subsample(PROTEOME_DATA[c].filter(function(p){return p.x!=null&&p.y!=null;})).map(function(p){"
        "return {a:Math.round((p.x+p.y)/2*1000)/1000,m:p.d,s:p.s,g:p.g,n:p.name,p:p.p,pa:p.padj};});"
        "r[c]={pts:pts,lfc_thresh:(DEP_RULE.lfc!=null?DEP_RULE.lfc:0.26),"
        "label_a:c.split('_vs_')[0].replace(/_/g,' '),"
        "label_b:(c.split('_vs_')[1]||'').replace(/_/g,' ')};"
        "});return r;})();\n"
        "const SCATTER_DATA=(function(){"
        "var r={};Object.keys(PROTEOME_DATA).forEach(function(c){"
        "var pts=PROTEOME_DATA[c];var xa=pts.map(function(p){return p.x;});"
        "var xb=pts.map(function(p){return p.y;});"
        "var mask=pts.map(function(p){return p.x>0&&p.y>0;});"
        "var xa2=xa.filter(function(_,i){return mask[i];});"
        "var xb2=xb.filter(function(_,i){return mask[i];});"
        "var n=xa2.length,sx=0,sy=0,sxy=0,sx2=0,sy2=0;"
        "for(var i=0;i<n;i++){sx+=xa2[i];sy+=xb2[i];sxy+=xa2[i]*xb2[i];sx2+=xa2[i]*xa2[i];sy2+=xb2[i]*xb2[i];}"
        "var rr=n>1?(sxy-sx*sy/n)/Math.sqrt((sx2-sx*sx/n)*(sy2-sy*sy/n)):0;"
        # r calculé sur TOUS les points ; seuls les points DESSINÉS sont échantillonnés
        "var mapped=_subsample(pts).map(function(p){"
        "return {x:p.x,y:p.y,s:p.s,g:p.g,n:p.name,d:p.desc,lfc:p.d,pv:p.p,pa:p.padj};});"
        "r[c]={pts:mapped,r:(SCATTER_R[c]!=null?SCATTER_R[c]:Math.round(rr*10000)/10000),"
        "label_a:c.split('_vs_')[0].replace(/_/g,' '),"
        "label_b:(c.split('_vs_')[1]||'').replace(/_/g,' ')};"
        "});return r;})();\n"
        # VOLCANO = PROTEOME_DATA (même structure, lp déjà présent)
        "const VOLCANO=PROTEOME_DATA;\n"
    )
    if '__DATA_INJECTION__' not in template_html:
        raise ValueError("Placeholder __DATA_INJECTION__ absent du template.")
    # Sécurité : empêcher une chaîne '</script>' présente dans une valeur (desc, terme...)
    # de fermer prématurément la balise <script>. '<\/' reste valide en JS.
    block = block.replace('</', '<\\/')
    return template_html.replace('__DATA_INJECTION__', block)


AUDIT_FIX_JS = r"""<script>
/* ── Audit du 06/11/2026 : filtres et exports alignés sur le classeur Deimos ──
   Règle de sélection = celle du run (DEP_RULE) ; comptes, tableau DEP, recherche et
   exports sur TOUTES les protéines (FULL_DE) ; seul le nuage du volcano reste
   échantillonné. Les définitions ci-dessous remplacent celles du modèle. */
(function(){
  var R = (typeof DEP_RULE !== 'undefined' && DEP_RULE) || {};
  var RULE = {ptype: R.ptype || 'p', p: (R.p != null ? R.p : 0.05),
              lfc: (R.lfc != null ? R.lfc : 0.26), n_iter: R.n_iter || 0, text: R.text || ''};
  window.DEIMOS_RULE = RULE;
  function geneOf(p){ return (p && (p.g || p.Genes)) || ''; }
  window.geneOf = geneOf;
  // Règle de Deimos (volcano_status) : statistique < seuil ET |log2FC| >= seuil
  window.isSig = function(p, fc, ptype, thresh){
    var pv = ptype === 'padj' ? parseFloat(p.padj) : parseFloat(p.p);
    return !isNaN(pv) && pv < thresh && Math.abs(parseFloat(p.d)) >= fc;
  };
  var _rows = {};
  window.fullRows = function(c){
    if(_rows[c]) return _rows[c];
    var F = (typeof FULL_DE !== 'undefined') ? FULL_DE : null, col = F && F.c ? F.c[c] : null;
    if(!col) return (VOLCANO[c] || []);
    var out = [];
    for(var i = 0; i < F.n.length; i++){
      if(col.d[i] === null || col.p[i] === null) continue;
      out.push({name: F.n[i], g: F.g[i], desc: F.desc[i], d: col.d[i], p: col.p[i],
                padj: col.q ? col.q[i] : null, pi: col.pi ? col.pi[i] : null,
                r: (col.r && col.r[i] != null) ? col.r[i] : 0,
                lp: -Math.log10(Math.max(col.p[i], 1e-300))});
    }
    return (_rows[c] = out);
  };
  window.fullView = function(){ var o = {}; CONTRASTS.forEach(function(c){ o[c] = fullRows(c); }); return o; };
  window.fullCounts = function(c, fc, ptype, thresh, rob){
    var u = 0, d = 0;
    fullRows(c).forEach(function(p){ if((p.r || 0) >= rob && isSig(p, fc, ptype, thresh)){ if(p.d > 0) u++; else d++; } });
    return {u: u, d: d};
  };
  function num(v){ var x = parseFloat(v); return isNaN(x) ? '' : x; }
  function rowOut(p, status){
    return {'Protein': p.name, 'Gene': geneOf(p), 'Description': p.desc || '', 'Status': status,
            'LFC': num(p.d), 'p.val': num(p.p), 'p.adj': num(p.padj), 'Pi score': num(p.pi),
            'Robustness': (p.r == null ? '' : p.r)};
  }
  window.depRow = function(p){ return rowOut(p, parseFloat(p.d) > 0 ? 'Up' : 'Down'); };
  function byP(a, b){ return parseFloat(a.p) - parseFloat(b.p); }
  function fmtP(v){ var x = parseFloat(v); return isNaN(x) ? '—' : x.toExponential(2); }

  // Classeurs : noms de feuilles valides et uniques (31 caractères au plus)
  window.makeWb = function(sheets){
    var wb = XLSX.utils.book_new(), used = {};
    sheets.forEach(function(s){
      var ws = XLSX.utils.json_to_sheet(s.data);
      if(s.data.length){
        ws['!cols'] = Object.keys(s.data[0]).map(function(k){
          var w = k.length;
          s.data.slice(0, 50).forEach(function(r){ w = Math.max(w, String(r[k] == null ? '' : r[k]).length); });
          return {wch: Math.min(45, w)};
        });
      }
      var base = String(s.name).replace(/[\\\/\?\*\[\]:]/g, '_').slice(0, 31), name = base, k = 2;
      while(used[name.toLowerCase()]){ var suf = '~' + (k++); name = base.slice(0, 31 - suf.length) + suf; }
      used[name.toLowerCase()] = 1;
      XLSX.utils.book_append_sheet(wb, ws, name);
    });
    return wb;
  };

  // ── Volcano ── (bouton « Inverser » : les exports suivent l'affichage —
  //    log2FC de signe opposé, Up/Down permutés, contraste B_vs_A dans le nom)
  function volcOrient(rows){
    if(typeof invertActive === 'undefined' || !invertActive) return rows;
    return rows.map(function(p){ var q = Object.assign({}, p); q.d = -p.d; return q; });
  }
  function volcName(){
    var c = activeContrast, parts = c.split('_vs_');
    return (typeof invertActive !== 'undefined' && invertActive && parts.length === 2)
      ? parts[1] + '_vs_' + parts[0] : c;
  }
  window.volcOrient = volcOrient;
  window.exportVolcAll = function(){
    var c = activeContrast, name = volcName();
    var data = volcOrient(fullRows(c)).slice().sort(byP).map(function(p){
      return rowOut(p, isSig(p, RULE.lfc, RULE.ptype, RULE.p) ? (p.d > 0 ? 'Up' : 'Down') : 'NS');
    });
    xls(makeWb([{name: 'All', data: data}, {name: 'Contrast', data: [{'Contrast': name.replace('_vs_', ' vs '),
        'LFC': 'log2(' + name.split('_vs_')[0] + ' / ' + (name.split('_vs_')[1] || '') + ')',
        'Inverted': (name !== c) ? 'yes (Deimos contrast: ' + c + ')' : 'no'}]}]),
        'proteogen_all_' + name.slice(0, 25) + '.xlsx');
  };
  window.exportVolcSig = function(){
    var f = getVolcFilter(), c = activeContrast, name = volcName();
    var data = volcOrient(fullRows(c).filter(function(p){ return (p.r || 0) >= f.rob && isSig(p, f.fc, f.ptype, f.thresh); }))
      .slice().sort(byP).map(depRow);
    xls(makeWb([{name: 'DEP', data: data}, {name: 'Contrast', data: [{'Contrast': name.replace('_vs_', ' vs '),
        'LFC': 'log2(' + name.split('_vs_')[0] + ' / ' + (name.split('_vs_')[1] || '') + ')',
        'Inverted': (name !== c) ? 'yes (Deimos contrast: ' + c + ')' : 'no'}]}]),
        'proteogen_DEP_' + name.slice(0, 25) + '.xlsx');
  };
  window.exportAllDEP = function(){
    var sum = [], sheets = [];
    CONTRASTS.forEach(function(c){
      var rows = fullRows(c).filter(function(p){ return isSig(p, RULE.lfc, RULE.ptype, RULE.p); }).slice().sort(byP);
      var up = rows.filter(function(p){ return p.d > 0; }).length;
      sum.push({'Contrast': c, 'Up': up, 'Down': rows.length - up, 'Total': rows.length, 'Rule': RULE.text});
      sheets.push({name: c, data: rows.map(depRow)});
    });
    xls(makeWb([{name: 'Summary', data: sum}].concat(sheets)), 'proteogen_DEP_tous_contrastes.xlsx');
  };

  // ── Tableau DEP : même filtre pour l'affichage et l'export ──
  window.protFilter = function(){
    var c = document.getElementById('protContrast').value;
    var dir = document.getElementById('protDir').value;
    var rob = parseInt(document.getElementById('protRob').value) || 0;
    var pt = document.querySelector('input[name="ptypeProt"]:checked');
    var ptype = pt ? pt.value : RULE.ptype;
    var thresh = parseFloat(document.getElementById('protPThresh').value);
    var le = document.getElementById('protLFC');
    var fc = le ? parseFloat(le.value) : RULE.lfc;
    var q = (document.getElementById('protSearch').value || '').toLowerCase().trim();
    var rows = fullRows(c).filter(function(p){
      if(!isSig(p, fc, ptype, thresh)) return false;
      if(dir === 'U' && !(p.d > 0)) return false;
      if(dir === 'D' && !(p.d < 0)) return false;
      if((p.r || 0) < rob) return false;
      if(q && geneOf(p).toLowerCase().indexOf(q) < 0 && (p.name || '').toLowerCase().indexOf(q) < 0 &&
         (p.desc || '').toLowerCase().indexOf(q) < 0) return false;
      return true;
    });
    return {c: c, rows: rows, fc: fc, ptype: ptype, thresh: thresh};
  };
  window.renderProtTable = function(){
    var f = protFilter(), col = window._protSortCol || 'p', asc = window._protSortAsc !== false;
    var key = {lfc: function(p){ return Math.abs(parseFloat(p.d)); }, padj: function(p){ return parseFloat(p.padj); },
               pi: function(p){ return parseFloat(p.pi) || 0; }, rob: function(p){ return parseInt(p.r) || 0; }}[col]
              || function(p){ return parseFloat(p.p); };
    var pts = f.rows.slice().sort(function(a, b){ var va = key(a), vb = key(b); return asc ? (va - vb) : (vb - va); });
    var tbody = document.getElementById('protBody'); tbody.innerHTML = '';
    var nIt = RULE.n_iter;
    pts.slice(0, 300).forEach(function(p){
      var isU = p.d > 0, ds = p.desc || '', rr = p.r || 0, rf = nIt > 0 ? rr / nIt : 0;
      var tr = document.createElement('tr');
      tr.innerHTML = '<td class="mono">' + p.name + '</td>' +
        '<td style="color:' + THEME.tx + ';font-weight:600;">' + (geneOf(p) || '—') + '</td>' +
        '<td style="font-size:11px;color:var(--tx2);" title="' + ds.replace(/"/g, '&quot;') + '">' +
          ds.slice(0, 40) + (ds.length > 40 ? '…' : '') + '</td>' +
        '<td>' + (isU ? '<span class="badge bu">↑ Up</span>' : '<span class="badge bd2c">↓ Down</span>') + '</td>' +
        '<td style="color:' + (isU ? '#3fb950' : '#f85149') + ';font-weight:600;">' + parseFloat(p.d).toFixed(3) + '</td>' +
        '<td style="color:var(--tx2);">' + fmtP(p.p) + '</td>' +
        '<td style="color:var(--tx2);">' + fmtP(p.padj) + '</td>' +
        '<td style="color:var(--bl);">' + (p.pi == null ? '—' : parseFloat(p.pi).toFixed(3)) + '</td>' +
        '<td><span style="color:' + (rf >= 0.75 ? '#3fb950' : rf >= 0.4 ? '#d29922' : THEME.tx2) + '">' +
          rr + (nIt > 0 ? '/' + nIt : '') + '</span></td>';
      tbody.appendChild(tr);
    });
    var cnt = document.getElementById('protCount');
    if(cnt) cnt.textContent = f.rows.length + ' DEP proteins (' + (f.ptype === 'padj' ? 'p.adj' : 'p.value') +
      ' < ' + f.thresh + ' & |log2FC| ≥ ' + (+f.fc).toFixed(3) + ')' +
      (f.rows.length > 300 ? ' — first 300 shown; the export contains all of them' : '');
  };
  window.exportProtFiltered = function(){
    var f = protFilter();
    xls(makeWb([{name: 'DEP_filtered', data: f.rows.slice().sort(byP).map(depRow)}]),
        'proteogen_table_DEP_' + f.c.slice(0, 25) + '.xlsx');
  };

  // ── Intersections : une colonne par contraste, avec son nom ──
  function interRow(r){
    var o = {'Protein': r.pg, 'Gene': r.g, 'Description': r.desc || '', 'N conditions': r.nb};
    CONTRASTS.forEach(function(c, i){ o[c] = r['c' + (i + 1)] === 'X' ? 'X' : ''; });
    return o;
  }
  window.exportInterAll = function(){
    xls(makeWb([{name: 'Intersections_full', data: INTERSECTIONS.slice().sort(function(a, b){ return b.nb - a.nb; }).map(interRow)}]),
        'proteogen_intersections_all.xlsx');
  };
  window.exportInterFiltered = function(){
    var nbMin = parseInt(document.getElementById('nbMin').value);
    var q = (document.getElementById('interSearch').value || '').toLowerCase().trim();
    var rows = INTERSECTIONS.filter(function(r){ return r.nb >= nbMin; });
    if(q) rows = rows.filter(function(r){ return (r.g || '').toLowerCase().indexOf(q) >= 0 ||
      (r.pg || '').toLowerCase().indexOf(q) >= 0 || (r.desc || '').toLowerCase().indexOf(q) >= 0; });
    xls(makeWb([{name: 'Intersections', data: rows.map(interRow)}]), 'proteogen_intersections_filtered.xlsx');
  };

  // ── Heatmap : libellés d'origine des échantillons, p.adj de l'ANOVA ──
  function hmRow(r){
    var o = {'Protein': r.pg, 'Gene': r.g, 'Cluster': r.cl, 'ANOVA p.adj': r.q};
    SAMPLE_COLS.forEach(function(s, i){ o[(SAMPLE_LABELS && SAMPLE_LABELS[s]) || s] = r.v[i]; });
    return o;
  }
  window.exportHmAll = function(){
    xls(makeWb([{name: 'Heatmap_full', data: HEATMAP.slice().sort(function(a, b){ return a.cl.localeCompare(b.cl) || a.q - b.q; }).map(hmRow)}]),
        'proteogen_heatmap_complet.xlsx');
  };
  window.exportHmFiltered = function(){
    var clF = document.getElementById('hmCluster').value, nMax = parseInt(document.getElementById('hmN').value);
    var q = (document.getElementById('hmSearch').value || '').toLowerCase().trim();
    var rows = HEATMAP.slice();
    if(clF !== 'all') rows = rows.filter(function(r){ return r.cl === clF; });
    if(q) rows = rows.filter(function(r){ return (r.g || '').toLowerCase().indexOf(q) >= 0 || (r.pg || '').toLowerCase().indexOf(q) >= 0; });
    rows = rows.sort(function(a, b){ return a.q - b.q; }).slice(0, nMax);
    xls(makeWb([{name: 'Heatmap_Zscore', data: rows.map(hmRow)}]), 'proteogen_heatmap_filtered.xlsx');
  };

  // ── GO : contraste par défaut si la page GO n'a pas encore été ouverte ──
  window.exportGOTable = function(){
    var sel = document.getElementById('goBubbleContrast');
    var keys = Object.keys(GO_BUBBLE || {}).filter(function(k){ return (GO_BUBBLE[k] || []).length; });
    var c = (sel && sel.value) ? sel.value : keys[0];
    if(!c) return;
    var lines = ['Source,Term,Term_ID,p_value,z_score,intersection_size,gene_ratio,genes'];
    var esc = function(v){ return '"' + String(v == null ? '' : v).replace(/"/g, '""') + '"'; };
    (GO_BUBBLE[c] || []).slice().sort(function(a, b){ return a.p - b.p; }).forEach(function(d){
      lines.push([d.src, esc(d.term), d.tid, d.p, d.z, d.is, d.gr, esc(d.genes)].join(','));
    });
    var a = document.createElement('a');
    a.href = URL.createObjectURL(new Blob([lines.join('\n')], {type: 'text/csv'}));
    a.download = 'proteogen_GO_' + c + '.csv';
    document.body.appendChild(a); a.click(); a.remove();
  };
  window.exportWGCNA = function(){
    var data = WGCNA_ROWS.map(function(r){ return {'Gene': r.g, 'Module': r.mod, 'HubScore': r.hub, 'Description': r.desc || ''}; });
    xls(makeWb([{name: 'WGCNA (grey excluded)', data: data}]), 'proteogen_WGCNA.xlsx');
  };

  // ── Page GO : un contraste sans terme significatif n'affiche rien (la vue du
  //    contraste précédent restait affichée : panneaux, z-scores, bulles, réseau) ──
  function goLabel(c){ return c ? String(c).replace(/_vs_/g, ' vs ').replace(/_/g, ' ') : 'this contrast'; }
  function goMsg(c){ return 'No significant GO / pathway term for ' + goLabel(c) + ' (q < 0.05).'; }
  function goHas(obj, c){ var v = obj && c ? obj[c] : null; return !!(v && (v.length || (v.nodes && v.nodes.length))); }
  function blankCanvas(id, msg){
    var cv = document.getElementById(id); if(!cv) return;
    var par = cv.parentElement || {}, dpr = window.devicePixelRatio || 1;
    var W = Math.max(320, (par.clientWidth || cv.offsetWidth || 600) - 24), H = 70;
    cv.width = W * dpr; cv.height = H * dpr; cv.style.width = W + 'px'; cv.style.height = H + 'px';
    var ctx = cv.getContext('2d'); ctx.scale(dpr, dpr); ctx.clearRect(0, 0, W, H);
    ctx.fillStyle = THEME.tx3 || '#888'; ctx.font = '13px sans-serif'; ctx.textAlign = 'center';
    ctx.fillText(msg, W / 2, H / 2 + 4);
  }
  function goCurrent(selId, obj){
    var sel = document.getElementById(selId);
    var c = sel && sel.value ? sel.value : null;
    if(!c && typeof currentGOContrast !== 'undefined') c = currentGOContrast;
    return c;
  }
  if(typeof window.renderGO === 'function'){
    var _rgo = window.renderGO;
    window.renderGO = function(contrast){
      var c = contrast || (typeof currentGOContrast !== 'undefined' ? currentGOContrast : null) || (CONTRASTS && CONTRASTS[0]);
      if(typeof currentGOContrast !== 'undefined') currentGOContrast = c;
      var zb = document.getElementById('goZChartReplace');
      if(goHas(GO_DATA, c)){ if(zb) zb.style.display = ''; _rgo.call(this, c); }
      else {
        var pd = document.getElementById('goSourcePanels');
        if(pd) pd.innerHTML = '<div class="panel" style="padding:18px;color:var(--tx3);font-size:13px;flex:1 1 100%;">' + goMsg(c) + '</div>';
        if(zb){ zb.innerHTML = ''; zb.style.display = 'none'; }
        if(typeof goZChart !== 'undefined' && goZChart){ try { goZChart.destroy(); } catch(e){} }
      }
      if(typeof showGOFig === 'function'){ try { showGOFig(c); } catch(e){} }
    };
  }
  if(typeof window.drawGOBubble === 'function'){
    var _dgb = window.drawGOBubble;
    window.drawGOBubble = function(){
      var c = goCurrent('goBubbleContrast'), src = (document.getElementById('goBubbleSrc') || {}).value || 'all';
      var d = (GO_BUBBLE && c && GO_BUBBLE[c]) || [];
      if(src !== 'all') d = d.filter(function(x){ return x.src === src; });
      if(!d.length){ blankCanvas('goBubbleCanvas', goMsg(c) + (src !== 'all' ? ' [' + src + ']' : '')); return; }
      return _dgb.apply(this, arguments);
    };
  }
  if(typeof window.renderGOTable === 'function'){
    var _rgt = window.renderGOTable;
    window.renderGOTable = function(){
      var c = goCurrent('goBubbleContrast');
      if(!goHas(GO_BUBBLE, c)){
        var tb = document.getElementById('goTableBody');
        if(tb) tb.innerHTML = '<tr><td colspan="8" style="padding:10px;color:var(--tx3);">' + goMsg(c) + '</td></tr>';
        var gc = document.getElementById('goTableCount'); if(gc) gc.textContent = '0 terms';
        return;
      }
      return _rgt.apply(this, arguments);
    };
  }
  if(typeof window.drawGONetwork === 'function'){
    var _dgn = window.drawGONetwork;
    window.drawGONetwork = function(){
      var c = goCurrent('goNetContrast');
      if(!goHas(typeof GO_NETWORK !== 'undefined' ? GO_NETWORK : null, c)){ blankCanvas('goNetCanvas', goMsg(c)); return; }
      return _dgn.apply(this, arguments);
    };
  }
  if(typeof window.drawGOHeatmap === 'function'){
    var _dgh = window.drawGOHeatmap;
    window.drawGOHeatmap = function(){
      var src = (document.getElementById('goHmSrc') || {}).value || 'all';
      var t = (GO_HEATMAP && GO_HEATMAP.terms) || [];
      if(src !== 'all') t = t.filter(function(x){ return x.src === src; });
      if(!t.length){ blankCanvas('goHmCanvas', 'No significant term' + (src !== 'all' ? ' for ' + src : '') + ' in any contrast.'); return; }
      return _dgh.apply(this, arguments);
    };
  }

  // ── Curseurs : valeurs exactes de la règle (plus de crans qui déplacent le seuil) ──
  function setRange(id, val, labelId, digits){
    var e = document.getElementById(id); if(!e) return;
    e.step = 'any'; if(+e.max < val) e.max = val; e.value = val;
    var l = document.getElementById(labelId); if(!l) return;
    // Depuis le 07/12/2026 ces repères sont des champs de saisie : y ecrire
    // textContent n'a aucun effet visible et le champ garde sa valeur d'origine.
    if(l.tagName === 'INPUT') l.value = (+val).toFixed(digits);
    else l.textContent = (+val).toFixed(digits);
  }
  function setRadio(name, v){ var r = document.querySelector('input[name="' + name + '"][value="' + v + '"]'); if(r) r.checked = true; }
  setRange('fcSlider', RULE.lfc, 'fcVal', 3);
  setRange('pThresh', RULE.p, 'pThreshVal', 3);
  setRadio('ptype', RULE.ptype);
  setRange('protLFC', RULE.lfc, 'protLFCVal', 3);
  setRange('protPThresh', RULE.p, 'protPThreshVal', 3);
  setRadio('ptypeProt', RULE.ptype);
  // Le gabarit installe desormais un gestionnaire plus complet sur fcSlider
  // (il ecrit le champ, met a jour le ratio lie et realigne le curseur). On ne
  // le remplace plus : on se contente d'aligner le ratio sur la valeur posee.
  if(typeof _syncFcPair === 'function') _syncFcPair('lfc');
  if(typeof _syncSlider === 'function') _syncSlider('pThresh', 'pThreshVal');
  // Robustesse : compte 0..n_iter (et non un pourcentage)
  ['robSlider', 'protRob'].forEach(function(id){
    var e = document.getElementById(id); if(!e) return;
    if(RULE.n_iter > 0){ e.max = RULE.n_iter; e.step = 1; }
    else { e.max = 0; e.disabled = true; e.title = 'Robustness score not computed (n_iter_robustness = 0)'; }
    e.value = 0;
    // La robustesse est un COMPTE sur n_iter, pas un pourcentage : le champ de
    // saisie doit avoir la meme borne, sinon il autoriserait un seuil
    // inatteignable qui viderait le volcan sans explication.
    var box = document.getElementById(id === 'robSlider' ? 'robVal' : 'protRobVal');
    if(box && box.tagName === 'INPUT'){
      box.max = e.max; box.value = 0; box.disabled = !!e.disabled;
      if(e.disabled) box.title = e.title;
    }
  });
  // Tableau DEP : rebrancher les contrôles sur les nouvelles fonctions, sans doublons
  var _ipt = window.initProtTable;
  window.initProtTable = function(){ var s = document.getElementById('protContrast'); if(s) s.innerHTML = ''; return _ipt && _ipt(); };
  var sel = document.getElementById('protContrast');
  if(sel){ var seen = {}; Array.from(sel.options).forEach(function(o){ if(seen[o.value]) o.remove(); else seen[o.value] = 1; });
           sel.onchange = renderProtTable; }
  var el;
  if((el = document.getElementById('protDir'))) el.onchange = renderProtTable;
  if((el = document.getElementById('protSearch'))) el.oninput = renderProtTable;
  if((el = document.getElementById('protRob'))) el.oninput = function(){ document.getElementById('protRobVal').textContent = this.value; renderProtTable(); };
  if((el = document.getElementById('protPThresh'))) el.oninput = function(){ document.getElementById('protPThreshVal').textContent = (+this.value).toFixed(3); renderProtTable(); };
  if((el = document.getElementById('protLFC'))) el.oninput = function(){ document.getElementById('protLFCVal').textContent = (+this.value).toFixed(3); renderProtTable(); };
  document.querySelectorAll('input[name="ptypeProt"]').forEach(function(r){ r.onchange = renderProtTable; });
  // Tuiles des contrastes (page Volcano) : initDepGrid rappelé -> rangée dupliquée
  var _idg = window.initDepGrid;
  window.initDepGrid = function(){ var w = document.getElementById('depGrid'); if(w) w.innerHTML = ''; return _idg && _idg(); };
  try { initDepGrid(); } catch(e){}
  // Libellés : la règle réelle
  document.querySelectorAll('.clbl').forEach(function(s){ if(s.textContent.trim() === 'threshold ≤') s.textContent = 'threshold <'; });
  document.querySelectorAll('.ph span').forEach(function(s){ if(/LFC\|\s*>\s*0\.26/.test(s.textContent)) s.textContent = RULE.text; });
  document.querySelectorAll('span').forEach(function(s){
    if(s.children.length === 0 && /NS subsampled/.test(s.textContent))
      s.textContent = 'Hover a point for details · non-significant points subsampled for display; search, counts, DEP table and exports cover every protein';
  });
  document.querySelectorAll('h2').forEach(function(h){
    if(/^PCA — ANOVA significant proteins/.test(h.textContent))
      h.textContent = 'PCA — samples (' + ((typeof PCA_DATA !== 'undefined' && PCA_DATA.source) || 'Deimos') + ')';
  });
  try { renderProtTable(); } catch(e){}
  try { drawVolcano(); } catch(e){}
})();
</script>
"""


def patch_audit_2026_11(html):
    """Corrections de l'audit du 06/11/2026 (claude/audit_dashboard_deimos_2026-11-06.md) :
    gène lu dans p.g, comptes du volcano sur toutes les protéines, bornes de la règle de
    Deimos, graduations de l'axe X, recherche globale sur toutes les protéines, puis le
    script AUDIT_FIX_JS (exports, tableau DEP, curseurs, intersections, heatmap)."""
    # PROTEOME_DATA porte le gène dans 'g' (le JS lisait 'Genes') : p.Genes -> (p.g||p.Genes),
    # y compris sur un chemin (best.p.Genes -> (best.p.g||best.p.Genes))
    import re as _re
    pat = _re.compile(r'(?<![\w$.])((?:[A-Za-z_$][\w$]*\.)*p)\.Genes\b')
    n0 = len(pat.findall(html))
    html = pat.sub(lambda m: f"({m.group(1)}.g||{m.group(1)}.Genes)", html)
    i = html.find("function drawVolcano(){")
    if i >= 0:
        seg_end = html.find("\nfunction ", i + 10)
        seg = html[i:seg_end if seg_end > 0 else len(html)]
        new = seg.replace("const isU=sig&&p.d>fc,isD=sig&&p.d<-fc;",
                          "const isU=sig&&p.d>0,isD=sig&&p.d<0;")
        new = new.replace(
            "[-3,-2,-1,0,1,2,3].filter(v=>v>=xmin&&v<=xmax)",
            "(function(){var st=Math.max(1,Math.ceil((xmax-xmin)/8)),t=[];"
            "for(var v=Math.ceil(xmin/st)*st;v<=xmax;v+=st)t.push(v);return t;})()")
        new = new.replace(
            "ctx.font='bold 12px sans-serif';ctx.textAlign='left';",
            "if(typeof fullCounts==='function'){var _fcn=fullCounts(activeContrast,fc,ptype,thresh,rob);"
            "su=invertActive?_fcn.d:_fcn.u;sd=invertActive?_fcn.u:_fcn.d;}"
            "ctx.font='bold 12px sans-serif';ctx.textAlign='left';", 1)
        html = html[:i] + new + html[i + len(seg):]
    # PCA de la page QC : graduations adaptées à l'étendue (elles étaient fixées à -2..2)
    tick = ("(function(a,b){var r=b-a,st=Math.pow(10,Math.floor(Math.log10(r/4))),m=r/4/st;"
            "st*=(m>=5?5:m>=2?2:1);var t=[];for(var v=Math.ceil(a/st)*st;v<=b;v+=st)"
            "t.push(Math.round(v/st)*st);return t;})")
    html = html.replace(
        "[-2,-1,0,1,2].filter(v=>v>=xmn&&v<=xmx).forEach(v=>{ctx.textAlign='center';ctx.fillText(v.toFixed(0),sx(v),H-22);});",
        tick + "(xmn,xmx).forEach(v=>{ctx.textAlign='center';ctx.fillText(+v.toPrecision(3),sx(v),H-22);});")
    html = html.replace(
        "[-2,-1,0,1,2].filter(v=>v>=ymn&&v<=ymx).forEach(v=>{ctx.fillText(v.toFixed(0),pad.l-4,sy(v)+3);});",
        tick + "(ymn,ymx).forEach(v=>{ctx.fillText(+v.toPrecision(3),pad.l-4,sy(v)+3);});")
    html = html.replace(
        "Object.entries(VOLCANO||{}).forEach(function(e){\n      var contrast=e[0],pts=e[1];",
        "Object.entries((typeof fullView==='function'?fullView():VOLCANO)||{}).forEach(function(e){\n"
        "      var contrast=e[0],pts=e[1];")
    marker = '<!--PROTEOGEN_BODY_END-->'
    if marker in html:
        html = html.replace(marker, AUDIT_FIX_JS + marker, 1)
    else:
        pos = html.rfind('</body>')
        html = html[:pos] + AUDIT_FIX_JS + html[pos:]
    print(f"  patch_audit_2026_11 : règle de Deimos, toutes protéines, gènes ({n0} accès), "
          f"intersections, heatmap, curseurs.")
    return html



# ──────────────────────────────────────────────────────────────────────────────
# GSEA (07/11/2026) — onglets GSEA_* de Deimos : NES, table, leading edge en protéines
# ──────────────────────────────────────────────────────────────────────────────
_GSEA_ID = re.compile(r'^((?:GO|KEGG|REAC|WP|HP|HPA|MIRNA|CORUM|TF):[^\s]+)\s+(.*)$')
_GSEA_ID_TAIL = re.compile(r'^(.*?)\s*\(((?:GO|R-[A-Z]{3})[:\-][\w\-.]+)\)\s*$')


def gsea_term_parts(term):
    """'GO:BP__GO:0009414 response to water deprivation' -> (source, id, nom) ;
    'GO_Biological_Process_2023__translation (GO:0006412)' -> (lib, GO:0006412, nom)."""
    t = str(term)
    src, rest = (t.split('__', 1) if '__' in t else ('', t))
    m = _GSEA_ID.match(rest)
    if m:
        return src, m.group(1), m.group(2).strip()
    m = _GSEA_ID_TAIL.match(rest)
    if m:
        return src, m.group(2), m.group(1).strip()
    return src, '', rest.strip()


def map_gsea_sheet(sheet, contrasts):
    """Onglet GSEA_* -> contraste : _manifest (section gsea_sheet), sinon le nom que
    construit export_gsea_sheets (GSEA_ + contraste, '_vs_' -> 'v', sans '_')."""
    if _GSEA_MANIFEST.get(sheet) in contrasts:
        return _GSEA_MANIFEST[sheet]
    for c in contrasts:
        if ('GSEA_' + c.replace('_vs_', 'v').replace('_', ''))[:31] == sheet:
            return c
    return None


def read_gsea_table(path, sheet):
    """(table, provenance) : la table de gseapy commence à la colonne 'Term' (le graphe
    NES occupe la gauche de l'onglet), la provenance est en A1."""
    raw = pd.read_excel(path, sheet_name=sheet, header=None)
    if raw.empty:
        return pd.DataFrame(), ''
    head = [str(v).strip() if pd.notna(v) else '' for v in raw.iloc[0]]
    prov = head[0] if head and head[0] and head[0] != 'Term' else ''
    if 'Term' not in head:
        return pd.DataFrame(), prov
    j = head.index('Term')
    cols = [h for h in head[j:] if h]
    tab = raw.iloc[1:, j:j + len(cols)]
    tab.columns = cols
    return tab.dropna(subset=['Term']).reset_index(drop=True), prov


def build_gsea(path, contrasts, df_comp):
    """{contraste: {prov, fdr_max, terms: [...]}} pour la page GSEA (vide sans GSEA)."""
    out = {}
    if not path:
        return out
    try:
        xl = pd.ExcelFile(path)
    except Exception:
        return out
    sheets = [s for s in xl.sheet_names if s.startswith('GSEA_')]
    if not sheets:
        return out
    # repli pour les classeurs sans colonne Lead_proteins : symbole (Genes) -> accession
    gene2prot = {}
    if 'name' in df_comp.columns and 'Genes' in df_comp.columns:
        for n, g in zip(df_comp['name'].astype(str), df_comp['Genes'].fillna('').astype(str)):
            k = g.split(';')[0].strip().upper()
            if k:
                gene2prot.setdefault(k, []).append(n)

    def _f(v, nd=None):
        try:
            x = float(v)
        except (TypeError, ValueError):
            return None
        if x != x:
            return None
        return _sig4(x) if nd is None else round(x, nd)

    for sh in sheets:
        c = map_gsea_sheet(sh, contrasts)
        if not c or c in out:
            continue
        try:
            tab, prov = read_gsea_table(path, sh)
        except Exception as e:                                        # noqa: BLE001
            print(f"  [WARN] GSEA sheet {sh} unreadable ({type(e).__name__}) — skipped.")
            continue
        if tab.empty or 'NES' not in tab.columns:
            continue
        mq = re.search(r'FDR\s*<=\s*([0-9.]+)', prov)
        mperm = re.search(r'(\d+)\s+permutations', prov)
        terms = []
        for _, r in tab.iterrows():
            src, tid, name = gsea_term_parts(r['Term'])
            lead = '' if pd.isna(r.get('Lead_genes')) else str(r.get('Lead_genes'))
            if 'Lead_proteins' in tab.columns and pd.notna(r.get('Lead_proteins')):
                lp = [x for x in str(r['Lead_proteins']).split(';') if x]
            else:
                lp = []
                for g in lead.split(';'):
                    lp += gene2prot.get(g.strip().upper(), [])
                lp = list(dict.fromkeys(lp))
            terms.append({'n': name, 'id': tid, 's': src or 'gene set',
                          'nes': _f(r.get('NES'), 3), 'es': _f(r.get('ES'), 3),
                          'p': _f(r.get('NOM p-val')), 'q': _f(r.get('FDR q-val')),
                          'fwer': _f(r.get('FWER p-val')),
                          'tag': safe_str(r.get('Tag %')), 'gene': safe_str(r.get('Gene %')),
                          'lead': lead, 'lp': lp})
        terms = [t for t in terms if t['nes'] is not None]
        if terms:
            out[c] = {'prov': prov, 'fdr_max': float(mq.group(1)) if mq else None,
                      'n_perm': int(mperm.group(1)) if mperm else None,
                      'sheet': sh, 'terms': terms}
    if out:
        n = sum(len(v['terms']) for v in out.values())
        print(f"  GSEA : {n} voies sur {len(out)} contraste(s) "
              f"({sum(1 for s in sheets if s in _GSEA_MANIFEST)} onglet(s) par le _manifest)")
    return out


GSEA_PAGE_HTML = """
<!-- GSEA (07/11/2026) -->
<div id="gseapage" class="page">
  <div style="display:flex;align-items:center;gap:6px;flex-wrap:wrap;margin-bottom:14px;">
    <div style="display:flex;gap:6px;flex-wrap:wrap;flex:1;" id="gseaBtns"></div>
    <button id="btnGseaInvert" class="exp-btn" onclick="toggleGseaInvert()"
      title="Inverser le signe du NES (A vs B → B vs A) — affichage et exports">⇄ Inverser</button>
  </div>
  <div id="gseaEmpty" class="wg-ph" style="display:none;"></div>
  <div id="gseaBody">
  <div class="panel">
    <div class="ph">
      <h2 id="gseaTitle">GSEA</h2>
      <div class="exp-bar" style="margin:0;">
        <span class="exp-lbl">Source</span><select id="gseaSrc" onchange="renderGSEA()"></select>
        <span class="exp-lbl">FDR ≤</span><select id="gseaFdr" onchange="renderGSEA()">
          <option value="1">all (run)</option><option value="0.1">0.1</option>
          <option value="0.05">0.05</option><option value="0.01">0.01</option></select>
        <span class="exp-lbl">Direction</span><select id="gseaDir" onchange="renderGSEA()">
          <option value="A">all</option><option value="U">NES &gt; 0</option>
          <option value="D">NES &lt; 0</option></select>
        <span class="exp-lbl">Top</span><select id="gseaTop" onchange="renderGSEA()">
          <option>10</option><option selected>15</option><option>20</option><option>30</option></select>
        <button class="exp-btn" onclick="exportCanvas('gseaNesCanvas','proteogen_GSEA_NES_'+gseaFileName())" style="padding:3px 9px;font-size:10px;">⬇ PNG</button>
      </div>
    </div>
    <div id="gseaProv" style="font-size:10.5px;color:var(--tx3);margin:-4px 0 8px;"></div>
    <canvas id="gseaNesCanvas" style="display:block;width:100%;"></canvas>
    <div id="gseaNesMsg" style="display:none;color:var(--tx2);font-size:12px;padding:18px 4px;"></div>
  </div>
  <div class="panel">
    <div class="ph">
      <h2>Pathways <span id="gseaCount" style="color:var(--tx3);font-weight:400;"></span></h2>
      <div class="exp-bar" style="margin:0;">
        <input id="gseaSearch" placeholder="search term / gene…" oninput="renderGSEA()"
          style="background:var(--bg3);border:1px solid var(--bd2);color:var(--tx);border-radius:6px;padding:4px 8px;font-size:11px;width:180px;">
        <button class="exp-btn grn" onclick="exportGseaFiltered()">⬇ Shown (xlsx)</button>
        <button class="exp-btn" onclick="exportGseaAll()">⬇ All contrasts (xlsx)</button>
      </div>
    </div>
    <div style="max-height:430px;overflow:auto;"><table class="itbl" id="gseaTable"></table></div>
    <div style="font-size:10.5px;color:var(--tx3);margin-top:6px;">Click a pathway to list its leading-edge proteins below.</div>
  </div>
  <div class="panel" id="gseaLeadPanel">
    <div class="ph"><h2 id="gseaLeadTitle">Leading edge</h2>
      <button class="exp-btn" onclick="exportGseaLead()" style="padding:3px 9px;font-size:10px;">⬇ xlsx</button></div>
    <div id="gseaLead" style="max-height:360px;overflow:auto;"></div>
  </div>
  <div class="panel">
    <div class="ph"><h2>Across contrasts — NES of the most significant pathways</h2></div>
    <div id="gseaMatrix" style="overflow:auto;"></div>
  </div>
  </div>
</div>
"""

GSEA_JS = r"""<script>
/* ── Page GSEA (07/11/2026) : voies de la GSEA pré-classée de Deimos (onglets GSEA_*),
   NES, table filtrable, leading edge en protéines (log2FC, p.adj, statut DEP selon la
   règle du run), vue inter-contrastes. « Inverser » change le signe du NES partout,
   exports compris. Un contraste sans voie n'affiche rien d'autre qu'un message. */
(function(){
  var G = (typeof GSEA_DATA !== 'undefined' && GSEA_DATA) || {};
  var st = {c: null, inv: false, sel: null, built: false};
  function esc(s){ return String(s == null ? '' : s).replace(/[&<>"']/g, function(ch){
    return {'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[ch]; }); }
  function cv(n, d){ try{ var v = getComputedStyle(document.documentElement).getPropertyValue(n).trim(); return v || d; }catch(e){ return d; } }
  function lab(c){ var p = c.split('_vs_'); return (st.inv && p.length === 2 ? p[1] + ' vs ' + p[0] : c.replace(/_vs_/g, ' vs ')).replace(/_/g, ' '); }
  function nes(t){ return st.inv ? -t.nes : t.nes; }
  // p / FDR de gseapy : 0 = aucune permutation plus extrême -> « < 1/n permutations »
  function fe(v){
    if(v == null) return '—';
    if(v === 0){ var n = (G[st.c] || {}).n_perm; return n ? '< ' + (1 / n).toPrecision(2) : '0'; }
    return v < 1e-3 ? v.toExponential(2) : (+v).toPrecision(3); }
  window.gseaFileName = function(){ var c = st.c || '', p = c.split('_vs_');
    return (st.inv && p.length === 2 ? p[1] + '_vs_' + p[0] : c).slice(0, 40); };
  function filt(c){
    var d = G[c]; if(!d) return [];
    var src = (document.getElementById('gseaSrc') || {}).value || '*';
    var fdr = parseFloat((document.getElementById('gseaFdr') || {}).value || '1');
    var dir = (document.getElementById('gseaDir') || {}).value || 'A';
    var q = ((document.getElementById('gseaSearch') || {}).value || '').toLowerCase().trim();
    return d.terms.filter(function(t){
      if(src !== '*' && t.s !== src) return false;
      if(t.q != null && t.q > fdr) return false;
      var v = nes(t); if(dir === 'U' && !(v > 0)) return false; if(dir === 'D' && !(v < 0)) return false;
      if(q && (t.n + ' ' + t.id + ' ' + t.lead).toLowerCase().indexOf(q) < 0) return false;
      return true;
    }).sort(function(a, b){ return nes(b) - nes(a); });
  }
  function buildButtons(){
    var wrap = document.getElementById('gseaBtns'); wrap.innerHTML = '';
    CONTRASTS.forEach(function(c){
      var b = document.createElement('button');
      b.className = 'cbtn' + (c === st.c ? ' active' : '');
      var n = G[c] ? G[c].terms.length : 0;
      b.textContent = lab(c) + ' (' + n + ')';
      if(!n) b.style.opacity = '.55';
      b.onclick = function(){ st.c = c; st.sel = null; buildButtons(); renderGSEA(); };
      wrap.appendChild(b);
    });
  }
  function fillSources(){
    var sel = document.getElementById('gseaSrc'), cur = sel.value || '*', srcs = {};
    Object.keys(G).forEach(function(c){ G[c].terms.forEach(function(t){ srcs[t.s] = 1; }); });
    sel.innerHTML = '<option value="*">all</option>' + Object.keys(srcs).sort().map(function(s){
      return '<option value="' + esc(s) + '">' + esc(s) + '</option>'; }).join('');
    sel.value = srcs[cur] || cur === '*' ? cur : '*';
  }
  window.initGSEA = function(){
    var empty = document.getElementById('gseaEmpty'), body = document.getElementById('gseaBody');
    if(!Object.keys(G).length){
      empty.style.display = 'block'; body.style.display = 'none';
      document.getElementById('btnGseaInvert').style.display = 'none';
      empty.innerHTML = 'No GSEA in this run.<br><span style="font-size:11px;">Enable it with '
        + '<code>run_gsea: true</code> (go_params) — gene sets for human, mouse, A. thaliana or any '
        + 'g:Profiler organism (<code>gsea_organism</code>). Pathways are kept at FDR ≤ gsea_fdr.</span>';
      return;
    }
    if(!st.built){
      st.c = CONTRASTS.filter(function(c){ return G[c]; })[0] || CONTRASTS[0];
      fillSources(); st.built = true;
    }
    buildButtons(); renderGSEA();
  };
  window.toggleGseaInvert = function(){
    st.inv = !st.inv;
    var b = document.getElementById('btnGseaInvert');
    b.style.background = st.inv ? 'var(--ac)' : ''; b.style.color = st.inv ? '#fff' : '';
    buildButtons(); renderGSEA();
  };
  function drawNes(rows){
    var cvs = document.getElementById('gseaNesCanvas'), msg = document.getElementById('gseaNesMsg');
    var top = parseInt(document.getElementById('gseaTop').value) || 15;
    var up = rows.filter(function(t){ return nes(t) > 0; }).slice(0, top);
    var dn = rows.filter(function(t){ return nes(t) < 0; }).slice(-top);
    var show = up.concat(dn);
    if(!show.length){ cvs.style.display = 'none'; msg.style.display = 'block';
      msg.textContent = G[st.c] ? 'No pathway passes the current filters.'
        : 'No GSEA pathway for ' + lab(st.c) + ' (FDR ≤ ' + (anyFdr() || 'gsea_fdr') + ').';
      return; }
    cvs.style.display = 'block'; msg.style.display = 'none';
    var dpr = window.devicePixelRatio || 1, ROW = 21, PT = 26, PB = 34;
    var W = cvs.parentElement.clientWidth - 30 || 900, H = PT + show.length * ROW + PB;
    cvs.width = W * dpr; cvs.height = H * dpr; cvs.style.height = H + 'px';
    var ctx = cvs.getContext('2d'); ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    var bg = cv('--bg2', '#161b22'), bg3 = cv('--bg3', '#21262d'), tx = cv('--tx', '#e6edf3'),
        tx3 = cv('--tx3', '#6e7681'), bd = cv('--bd2', '#30363d');
    ctx.fillStyle = bg; ctx.fillRect(0, 0, W, H);
    var LW = Math.min(420, W * 0.42), x0 = LW + 10, x1 = W - 70;
    var m = Math.max.apply(null, show.map(function(t){ return Math.abs(nes(t)); }).concat([1]));
    var xc = x0 + (x1 - x0) / 2, sc = (x1 - x0) / 2 / m;
    ctx.strokeStyle = bd; ctx.lineWidth = 1;
    [-m, -m / 2, 0, m / 2, m].forEach(function(v){
      var x = xc + v * sc; ctx.beginPath(); ctx.moveTo(x, PT - 6); ctx.lineTo(x, H - PB + 4); ctx.stroke();
      ctx.fillStyle = tx3; ctx.font = '10px sans-serif'; ctx.textAlign = 'center';
      ctx.fillText(v.toFixed(1), x, H - PB + 16); });
    ctx.fillStyle = tx3; ctx.font = '10px sans-serif'; ctx.textAlign = 'center';
    ctx.fillText('NES (normalised enrichment score)  ·  ← enriched among proteins down   ·   up →', xc, H - 6);
    ctx.textAlign = 'left'; ctx.fillText('FDR', x1 + 8, PT - 10);
    show.forEach(function(t, i){
      var y = PT + i * ROW, v = nes(t);
      if(i % 2){ ctx.fillStyle = bg3; ctx.globalAlpha = .45; ctx.fillRect(0, y, W, ROW); ctx.globalAlpha = 1; }
      ctx.fillStyle = v > 0 ? 'rgba(248,81,73,.85)' : 'rgba(56,139,253,.85)';
      var xa = Math.min(xc, xc + v * sc); ctx.fillRect(xa, y + 4, Math.abs(v * sc), ROW - 8);
      var name = t.n.length > 62 ? t.n.slice(0, 61) + '…' : t.n;
      ctx.fillStyle = tx; ctx.font = '11px sans-serif'; ctx.textAlign = 'right';
      ctx.fillText(name, LW, y + ROW / 2 + 4);
      ctx.fillStyle = tx3; ctx.font = '10px sans-serif'; ctx.textAlign = 'left';
      ctx.fillText(fe(t.q), x1 + 8, y + ROW / 2 + 4);
    });
    if(up.length && dn.length){ var ys = PT + up.length * ROW; ctx.strokeStyle = tx3; ctx.setLineDash([3, 3]);
      ctx.beginPath(); ctx.moveTo(0, ys); ctx.lineTo(W, ys); ctx.stroke(); ctx.setLineDash([]); }
  }
  function anyFdr(){ for(var c in G){ if(G[c].fdr_max != null) return G[c].fdr_max; } return null; }
  function table(rows){
    var tb = document.getElementById('gseaTable');
    document.getElementById('gseaCount').textContent = '· ' + rows.length + ' shown';
    if(!rows.length){ tb.innerHTML = '<tr><td style="color:var(--tx2);padding:14px;">'
      + (G[st.c] ? 'No pathway passes the current filters.' : 'No GSEA pathway for ' + esc(lab(st.c)) + '.')
      + '</td></tr>'; return; }
    var h = '<thead><tr><th>Pathway</th><th>Source</th><th>NES</th><th>FDR q</th><th>NOM p</th>'
      + '<th>Tag %</th><th>Leading edge</th></tr></thead><tbody>';
    rows.forEach(function(t){
      var v = nes(t), sel = st.sel === t.id + '|' + t.n;
      var lead = t.lead.split(';').filter(Boolean);
      h += '<tr data-k="' + esc(t.id + '|' + t.n) + '" style="cursor:pointer;' + (sel ? 'outline:1px solid var(--ac);' : '') + '">'
        + '<td title="' + esc(t.id) + '">' + esc(t.n) + (t.id ? ' <span style="color:var(--tx3)">' + esc(t.id) + '</span>' : '') + '</td>'
        + '<td>' + esc(t.s) + '</td>'
        + '<td style="color:' + (v > 0 ? '#f85149' : '#388bfd') + ';font-weight:600;">' + v.toFixed(2) + '</td>'
        + '<td>' + fe(t.q) + '</td><td>' + fe(t.p) + '</td><td>' + esc(t.tag) + '</td>'
        + '<td title="' + esc(lead.join(', ')) + '">' + lead.length + ' · ' + esc(lead.slice(0, 6).join(', ')) + (lead.length > 6 ? '…' : '') + '</td></tr>';
    });
    tb.innerHTML = h + '</tbody>';
    tb.querySelectorAll('tbody tr[data-k]').forEach(function(tr){
      tr.onclick = function(){ st.sel = tr.getAttribute('data-k'); table(rows); lead(); }; });
  }
  function selTerm(){
    var d = G[st.c]; if(!d || !st.sel) return null;
    return d.terms.filter(function(t){ return t.id + '|' + t.n === st.sel; })[0] || null;
  }
  function leadRows(t){
    var R = window.DEIMOS_RULE || {lfc: 0, ptype: 'p', p: 0.05}, idx = {};
    (typeof fullRows === 'function' ? fullRows(st.c) : []).forEach(function(p){ idx[p.name] = p; });
    return t.lp.map(function(id){
      var p = idx[id]; if(!p) return {'Protein': id, 'Gene': '', 'log2FC': '', 'p.val': '', 'p.adj': '', 'Status': 'not quantified'};
      var d = st.inv ? -p.d : p.d, s = isSig(p, R.lfc, R.ptype, R.p);
      return {'Protein': p.name, 'Gene': (typeof geneOf === 'function' ? geneOf(p) : p.g) || '',
              'Description': p.desc || '', 'log2FC': +(+d).toFixed(3), 'p.val': p.p, 'p.adj': p.padj,
              'Status': s ? (d > 0 ? 'Up' : 'Down') : 'NS'};
    }).sort(function(a, b){ return Math.abs(b['log2FC'] || 0) - Math.abs(a['log2FC'] || 0); });
  }
  function lead(){
    var box = document.getElementById('gseaLead'), t = selTerm(), ttl = document.getElementById('gseaLeadTitle');
    if(!t){ ttl.textContent = 'Leading edge'; box.innerHTML = '<div style="color:var(--tx2);font-size:12px;padding:8px;">'
      + (G[st.c] ? 'Select a pathway in the table.' : '') + '</div>'; return; }
    var rows = leadRows(t), nsig = rows.filter(function(r){ return r.Status === 'Up' || r.Status === 'Down'; }).length;
    ttl.textContent = 'Leading edge — ' + t.n + ' · ' + rows.length + ' proteins, ' + nsig + ' DEP (' + ((window.DEIMOS_RULE || {}).text || 'run rule') + ')';
    if(!rows.length){ box.innerHTML = '<div style="color:var(--tx2);font-size:12px;padding:8px;">Leading-edge genes ('
      + esc(t.lead.split(';').slice(0, 20).join(', ')) + ') could not be matched to proteins of the workbook.</div>'; return; }
    var h = '<table class="itbl"><thead><tr><th>Protein</th><th>Gene</th><th>Description</th><th>log2FC</th><th>p.adj</th><th>Status</th></tr></thead><tbody>';
    rows.forEach(function(r){
      var col = r.Status === 'Up' ? '#f85149' : r.Status === 'Down' ? '#388bfd' : 'var(--tx3)';
      h += '<tr><td>' + esc(r.Protein) + '</td><td>' + esc(r.Gene) + '</td><td>' + esc(String(r.Description || '').slice(0, 70))
        + '</td><td>' + (r['log2FC'] === '' ? '—' : r['log2FC']) + '</td><td>' + fe(r['p.adj'] === '' ? null : r['p.adj'])
        + '</td><td style="color:' + col + ';font-weight:600;">' + esc(r.Status) + '</td></tr>';
    });
    box.innerHTML = h + '</tbody></table>';
  }
  function matrix(){
    var box = document.getElementById('gseaMatrix'), src = document.getElementById('gseaSrc').value || '*';
    var cs = CONTRASTS.filter(function(c){ return G[c]; }), best = {}, info = {};
    cs.forEach(function(c){ G[c].terms.forEach(function(t){
      if(src !== '*' && t.s !== src) return;
      var k = t.id + '|' + t.n; info[k] = t;
      if(best[k] == null || (t.q != null && t.q < best[k])) best[k] = (t.q == null ? 1 : t.q); }); });
    var keys = Object.keys(best).sort(function(a, b){ return best[a] - best[b]; }).slice(0, 30);
    if(cs.length < 2 || !keys.length){ box.innerHTML = '<div style="color:var(--tx2);font-size:12px;padding:8px;">'
      + (cs.length < 2 ? 'Needs GSEA results in at least two contrasts.' : 'No pathway for this source.') + '</div>'; return; }
    var m = 0; cs.forEach(function(c){ G[c].terms.forEach(function(t){ m = Math.max(m, Math.abs(t.nes)); }); });
    function col(v){ if(v == null) return 'transparent'; var a = Math.min(1, Math.abs(v) / (m || 1));
      return v > 0 ? 'rgba(248,81,73,' + (0.15 + 0.85 * a).toFixed(2) + ')' : 'rgba(56,139,253,' + (0.15 + 0.85 * a).toFixed(2) + ')'; }
    var h = '<table class="itbl" style="width:auto;"><thead><tr><th>Pathway</th>' + cs.map(function(c){
      return '<th style="writing-mode:vertical-rl;transform:rotate(180deg);font-size:10px;max-height:150px;">' + esc(lab(c)) + '</th>'; }).join('') + '</tr></thead><tbody>';
    keys.forEach(function(k){
      h += '<tr><td title="' + esc(info[k].id) + '">' + esc(info[k].n.length > 60 ? info[k].n.slice(0, 59) + '…' : info[k].n) + '</td>';
      cs.forEach(function(c){
        var t = G[c].terms.filter(function(x){ return x.id + '|' + x.n === k; })[0];
        var v = t ? nes(t) : null;
        h += '<td title="' + esc(lab(c)) + (t ? ': NES ' + v.toFixed(2) + ', FDR ' + fe(t.q) : ': not significant') + '" style="background:' + col(v)
          + ';text-align:center;min-width:34px;font-size:10px;color:#fff;">' + (t ? v.toFixed(1) : '') + '</td>';
      });
      h += '</tr>';
    });
    box.innerHTML = h + '</tbody></table><div style="font-size:10.5px;color:var(--tx3);margin-top:6px;">'
      + 'Empty cell = not significant in that contrast (or absent from its GSEA sheet). Red = enriched among up-regulated proteins, blue = among down-regulated.</div>';
  }
  window.renderGSEA = function(){
    if(!st.c) return;
    var d = G[st.c];
    document.getElementById('gseaTitle').textContent = 'GSEA — ' + lab(st.c);
    document.getElementById('gseaProv').textContent = d ? d.prov : '';
    var rows = filt(st.c);
    drawNes(rows); table(rows); lead(); matrix();
    if(typeof window.drawGseaRidges === 'function') window.drawGseaRidges();
  };
  // accès en lecture pour les figures ajoutées (ridge plot des leading edges, 09/11/2026)
  window.gseaState = function(){ return {c: st.c, inv: st.inv, data: G[st.c] || null,
    rows: st.c ? filt(st.c) : [], nes: nes, key: function(t){ return t.id + '|' + t.n; }, sel: st.sel}; };
  window.gseaSelect = function(k){ st.sel = k; renderGSEA();
    var p = document.getElementById('gseaLeadPanel'); if(p && p.scrollIntoView) p.scrollIntoView({behavior: 'smooth', block: 'nearest'}); };
  function rowsOut(rows){
    return rows.map(function(t){ return {'Pathway': t.n, 'Term ID': t.id, 'Source': t.s, 'NES': nes(t),
      'ES': t.es == null ? '' : (st.inv ? -t.es : t.es), 'NOM p-val': t.p, 'FDR q-val': t.q, 'FWER p-val': t.fwer,
      'Tag %': t.tag, 'Gene %': t.gene, 'Leading-edge genes': t.lead, 'Leading-edge proteins': t.lp.join(';'),
      'n leading edge': t.lp.length}; });
  }
  function infoSheet(c){
    var p = c.split('_vs_'), name = st.inv && p.length === 2 ? p[1] + '_vs_' + p[0] : c;
    return {name: 'Contrast', data: [{'Contrast': name.replace('_vs_', ' vs '),
      'NES sign': 'positive = enriched among proteins up in ' + name.split('_vs_')[0],
      'Inverted': name !== c ? 'yes (Deimos contrast: ' + c + ')' : 'no',
      'GSEA': G[c] ? G[c].prov : '', 'Deimos sheet': G[c] ? G[c].sheet : ''}]};
  }
  window.exportGseaFiltered = function(){
    if(!G[st.c]) return;
    xls(makeWb([{name: 'GSEA', data: rowsOut(filt(st.c))}, infoSheet(st.c)]), 'proteogen_GSEA_' + gseaFileName() + '.xlsx');
  };
  window.exportGseaAll = function(){
    var sum = [], sheets = [];
    CONTRASTS.forEach(function(c){
      var d = G[c], up = 0, dn = 0;
      if(d) d.terms.forEach(function(t){ if(nes(t) > 0) up++; else dn++; });
      var p = c.split('_vs_'), name = st.inv && p.length === 2 ? p[1] + '_vs_' + p[0] : c;
      sum.push({'Contrast': name.replace('_vs_', ' vs '), 'Pathways': d ? d.terms.length : 0,
                'NES > 0': up, 'NES < 0': dn, 'Inverted': name !== c ? 'yes' : 'no', 'GSEA': d ? d.prov : 'no pathway'});
      if(d) sheets.push({name: name, data: rowsOut(d.terms.slice().sort(function(a, b){ return nes(b) - nes(a); }))});
    });
    xls(makeWb([{name: 'Summary', data: sum}].concat(sheets)), 'proteogen_GSEA_all_contrasts.xlsx');
  };
  window.exportGseaLead = function(){
    var t = selTerm(); if(!t) return;
    xls(makeWb([{name: 'Leading edge', data: leadRows(t)}, {name: 'Pathway', data: rowsOut([t])}, infoSheet(st.c)]),
        'proteogen_GSEA_lead_' + gseaFileName().slice(0, 25) + '.xlsx');
  };
  // navigation : la page GSEA s'ajoute aux pages du modèle (surlignage par onclick)
  var _show = window.showPage;
  window.showPage = function(id){
    if(id === 'gseapage'){
      document.querySelectorAll('.page').forEach(function(p){ p.classList.remove('active'); });
      document.getElementById('gseapage').classList.add('active');
    } else if(typeof _show === 'function'){ _show(id); }
    document.querySelectorAll('nav a').forEach(function(a){
      a.classList.toggle('active', (a.getAttribute('onclick') || '').indexOf("'" + id + "'") >= 0); });
    if(id === 'gseapage') initGSEA();
  };
})();
</script>"""


def patch_gsea_page(html):
    """Page GSEA : lien de navigation après GO, page, script (après AUDIT_FIX_JS)."""
    link = """<a onclick="showPage('gseapage')">GSEA</a>"""
    go = """<a onclick="showPage('gopage')">GO</a>"""
    if go in html:
        html = html.replace(go, go + "\n  " + link, 1)
    else:
        html = html.replace('<button class="theme-toggle"', link + '\n  <button class="theme-toggle"', 1)
    anchor = '<div id="heatmap" class="page">'
    if anchor in html:
        html = html.replace(anchor, GSEA_PAGE_HTML + anchor, 1)
    marker = '<!--PROTEOGEN_BODY_END-->'
    html = html.replace(marker, GSEA_PAGE_HTML * (anchor not in html) + GSEA_JS + marker, 1) \
        if marker in html else html.replace('</body>', GSEA_JS + '</body>', 1)
    print("  patch_gsea_page : page GSEA (NES, table, leading edge, inter-contrastes, exports).")
    return html


# ──────────────────────────────────────────────────────────────────────────────
# FIGURES EXPLORATOIRES (09/11/2026) — lot « dashboard » de l'audit des figures
# (projet : audit_figures_exploratoires_2026-11-09). Tout s'ajoute, rien n'est retiré :
#   • QC / PCA : raincloud observé / imputé, motifs de valeurs manquantes (UpSet),
#                flèches de biplot sur le score plot de Deimos ;
#   • GSEA     : ridge plot des log2FC des leading edges ;
#   • FC vs FC : nouvelle page, log2FC d'un contraste contre un autre ;
#   • Volcano  : export iPath3 des DEP du contraste (carte métabolique globale).
# ──────────────────────────────────────────────────────────────────────────────
RAIN_GRID = 120          # points de la grille de densité (commune à tous les échantillons)
RAIN_PTS_TOTAL = 2600    # points de pluie répartis entre échantillons (60 à 220 chacun)
MVP_TOP = 24             # motifs de valeurs manquantes affichés
MVP_NAMES = 200          # protéines listées au plus par motif
MVP_MAX_SAMPLES = 30     # au-delà, motifs au niveau des conditions (condition absente =
                         # tous ses échantillons manquent) : par échantillon, presque chaque
                         # protéine aurait son propre motif


def _silverman(v):
    """Largeur de noyau de Silverman (0.25 log2 par défaut si indéfinie)."""
    v = np.asarray(v, float)
    if len(v) < 2:
        return 0.25
    sd = float(np.std(v, ddof=1))
    iqr = float(np.subtract(*np.percentile(v, [75, 25])))
    s = min(sd, iqr / 1.349) if iqr > 0 else sd
    return 0.9 * s * len(v) ** -0.2 if s > 0 else 0.25


def _kde_counts(v, grid, bw):
    """Densité gaussienne exprimée en nombre de valeurs par unité de log2 (aire = len(v))."""
    v = np.asarray(v, float)
    out = np.zeros(len(grid))
    if not len(v):
        return out
    for k in range(0, len(v), 4000):                     # par blocs : mémoire bornée
        z = (grid[:, None] - v[None, k:k + 4000]) / bw
        out += np.exp(-0.5 * z * z).sum(axis=1)
    return out / (bw * np.sqrt(2 * np.pi))


def build_raincloud(df_comp, imp, sample_cols, cond_map_inv):
    """Raincloud par échantillon sur la matrice des tests (Log2_Impute).

    Une valeur est dite imputée quand l'intensité brute (raw_data, injectée dans
    Differential_Expression par dashboard_integration) manque pour cette protéine et
    cet échantillon. Densités en nombre de protéines par unité de log2, même noyau pour
    les observées et les imputées : la surface des imputées dit combien il y en a.
    None si la matrice des tests manque."""
    if imp is None or not len(imp):
        return None
    cols = [c for c in sample_cols if c in imp.columns]
    if not cols:
        return None
    M = imp[cols].apply(pd.to_numeric, errors='coerce')
    has_raw = 'Protein.Group' in df_comp.columns and all(c in df_comp.columns for c in cols)
    if has_raw:
        raw = (df_comp.drop_duplicates('Protein.Group').set_index('Protein.Group')[cols]
               .apply(pd.to_numeric, errors='coerce'))
        M = M[M.index.isin(raw.index)]
        observed = raw.reindex(M.index).notna().to_numpy()
    else:
        observed = np.ones(M.shape, bool)
    X = M.to_numpy(float)
    fin = np.isfinite(X)
    if not fin.any():
        return None
    lo, hi = np.percentile(X[fin], [0.1, 99.9])
    pad = (hi - lo) * 0.04 or 1.0
    grid = np.linspace(lo - pad, hi + pad, RAIN_GRID)
    rng = np.random.default_rng(SEED)
    per = int(min(220, max(60, RAIN_PTS_TOTAL // max(1, len(cols)))))

    samples = {}
    for j, c in enumerate(cols):
        v = X[:, j]
        vo, vi = v[fin[:, j] & observed[:, j]], v[fin[:, j] & ~observed[:, j]]
        bw = _silverman(vo if len(vo) > 1 else v[fin[:, j]])
        # pluie : tirage conjoint, la part d'imputées parmi les points = leur part réelle
        k = np.flatnonzero(fin[:, j])
        pick = np.sort(rng.choice(k, min(per, len(k)), replace=False)) if len(k) else k
        samples[c] = {
            'cond': cond_map_inv.get(c, c.rsplit('_', 1)[0]),
            'n_obs': int(len(vo)), 'n_imp': int(len(vi)), 'n_na': int((~fin[:, j]).sum()),
            'do': np.round(_kde_counts(vo, grid, bw), 2).tolist(),
            'di': np.round(_kde_counts(vi, grid, bw), 2).tolist() if len(vi) else [],
            'q': np.percentile(vo, [5, 25, 50, 75, 95]).round(3).tolist() if len(vo) else None,
            'po': np.round(v[pick[observed[pick, j]]], 2).tolist(),
            'pi': np.round(v[pick[~observed[pick, j]]], 2).tolist(),
            'mi': round(float(np.median(vi)), 3) if len(vi) else None,
            'mo': round(float(np.median(vo)), 3) if len(vo) else None,
        }
    return {'grid': [round(float(g), 3) for g in grid], 'samples': samples, 'order': cols,
            'mask': bool(has_raw), 'n_prot': int(len(M))}


def build_missing_patterns(stats_path, sample_cols, cond_map_inv):
    """Motifs de valeurs manquantes (UpSet) sur les intensités brutes de raw_data (avant
    filtrage et imputation) : quels échantillons manquent ENSEMBLE.

    Classe de chaque motif : 'cond' = une ou plusieurs conditions entières absentes
    (candidat à une absence biologique), 'single' = un seul échantillon (perte
    technique), 'within' = plusieurs échantillons d'une même condition, 'mixed' =
    dispersé entre conditions, 'all' = absent partout. Au-delà de MVP_MAX_SAMPLES
    échantillons, les motifs portent sur les conditions entièrement absentes (les
    classes restent comptées par échantillon). None sans raw_data."""
    try:
        raw = pd.read_excel(stats_path, sheet_name='raw_data')
    except Exception:
        return None
    lfq = [c for c in raw.columns if 'LFQ' in str(c)]
    if not lfq or not len(raw):
        return None

    def _lab(c):
        return re.sub(r'^LFQ\.intensity\.', '', str(c))
    inv = {v: k for k, v in SAMPLE_LABELS.items()}               # libellé -> Cond_Rep
    names = [inv.get(_lab(c)) or (_lab(c) if _lab(c) in cond_map_inv else None) for c in lfq]
    if any(n is None for n in names):
        # même repli que build_missing_values : colonnes dans l'ordre du plan
        names = list(sample_cols) if len(lfq) == len(sample_cols) else [_lab(c) for c in lfq]
    conds = [cond_map_inv.get(n, n.rsplit('_', 1)[0]) for n in names]
    cond_order = list(dict.fromkeys([cond_map_inv.get(s, s.rsplit('_', 1)[0]) for s in sample_cols]
                                    + conds))
    order = sorted(range(len(lfq)), key=lambda i: (cond_order.index(conds[i]), i))
    vals = raw[lfq].apply(pd.to_numeric, errors='coerce')
    na = (vals.isna() | (vals <= 0)).to_numpy()[:, order]
    names = [names[i] for i in order]
    conds = [conds[i] for i in order]
    labels = [SAMPLE_LABELS.get(n) or _lab(lfq[order[k]]) for k, n in enumerate(names)]
    has = na.any(axis=1)
    gcol = next((c for c in ('Genes', 'name', 'Protein.Group') if c in raw.columns), None)
    genes = (raw[gcol].fillna('').astype(str) if gcol else pd.Series([''] * len(raw))).to_numpy()
    cond_idx = {}
    for i, c in enumerate(conds):
        cond_idx.setdefault(c, set()).add(i)

    def _cls(k):
        miss = {i for i, ch in enumerate(k) if ch == '1'}
        if len(miss) == len(k):
            return 'all'
        full = [ix for ix in cond_idx.values() if ix <= miss]
        if full and set().union(*full) == miss:
            return 'cond'
        if len(miss) == 1:
            return 'single'
        return 'within' if len({conds[i] for i in miss}) == 1 else 'mixed'

    def _patterns(mat, keep, classify):
        key = [''.join('1' if b else '0' for b in row) for row in mat[keep]]
        df = pd.DataFrame({'k': key, 'g': genes[keep]})
        counts = df.groupby('k').size().sort_values(ascending=False, kind='mergesort')
        return df, counts, {k: classify(k) for k in counts.index}

    df, counts, cls = _patterns(na, has, _cls)
    class_tot = {c: 0 for c in ('cond', 'single', 'within', 'mixed', 'all')}
    for k, n in counts.items():
        class_tot[cls[k]] += int(n)
    level, rows_n, rows_l, rows_c, set_size = 'sample', names, labels, conds, na.sum(axis=0)
    if len(names) > MVP_MAX_SAMPLES:
        cl = [c for c in cond_order if c in cond_idx]
        absent = np.column_stack([na[:, sorted(cond_idx[c])].all(axis=1) for c in cl])
        df, counts, cls = _patterns(absent, absent.any(axis=1),
                                    lambda k: 'all' if set(k) == {'1'} else 'cond')
        level, rows_n, rows_l, rows_c, set_size = 'condition', cl, cl, cl, absent.sum(axis=0)
    groups = df.groupby('k')['g']
    patterns = [{'m': [i for i, ch in enumerate(k) if ch == '1'], 'n': int(counts[k]), 'k': cls[k],
                 'g': [safe_str(x) for x in groups.get_group(k).head(MVP_NAMES)]}
                for k in counts.index[:MVP_TOP]]
    return {'samples': rows_n, 'labels': rows_l, 'cond': rows_c, 'level': level,
            'n_samples': len(names), 'n_prot': int(len(raw)), 'n_with_na': int(has.sum()),
            'set_size': np.asarray(set_size).astype(int).tolist(), 'patterns': patterns,
            'class_tot': class_tot, 'n_patterns': int(len(counts))}


def build_ipath_ids(stats_path, df_comp):
    """Identifiant envoyé à iPath3 pour chaque protéine : l'orthologue de référence
    (onglet Orthologues_Perseverance) quand il existe, sinon la première accession du
    Protein.Group. {'ids': {name: id} (seulement si id != name), 'n_orth', 'n'}."""
    first = {}
    if 'name' in df_comp.columns:
        pg = df_comp['Protein.Group'] if 'Protein.Group' in df_comp.columns else df_comp['name']
        for n, g in zip(df_comp['name'].astype(str), pg.fillna('').astype(str)):
            first[n] = g.split(';')[0].strip() or n
    orth = {}
    try:
        o = pd.read_excel(stats_path, sheet_name='Orthologues_Perseverance')
        if {'protein_id', 'ortholog_id'} <= set(o.columns):
            o = o.dropna(subset=['ortholog_id'])
            orth = dict(zip(o['protein_id'].astype(str).str.strip(),
                            o['ortholog_id'].astype(str).str.strip()))
    except Exception:
        pass
    ids, n_orth = {}, 0
    for n, acc in first.items():
        tgt = orth.get(acc) or orth.get(n)
        n_orth += bool(tgt)
        tgt = tgt or acc
        if tgt and tgt != n:
            ids[n] = tgt
    return {'ids': ids, 'n_orth': int(n_orth), 'n': len(first)}


FIG2611_QC_HTML = """
<!-- Figures exploratoires (09/11/2026) : raincloud + motifs de valeurs manquantes -->
<div class="panel" id="rainPanel">
  <div class="ph"><h2>Raincloud — observed and imputed values</h2>
    <div style="display:flex;gap:6px;align-items:center;">
      <select id="rainMode" onchange="drawRaincloud()" style="background:var(--bg2);border:1px solid var(--bd);color:var(--tx);border-radius:4px;padding:3px 8px;font-size:11px;">
        <option value="s">per sample</option><option value="c">per condition</option></select>
      <button class="exp-btn" onclick="exportCanvas('rainCanvas','proteogen_raincloud')" style="padding:3px 9px;font-size:10px;">&#11015; PNG</button>
    </div></div>
  <div id="rainInfo" style="font-size:11px;color:var(--tx2);margin:2px 0 8px;"></div>
  <canvas id="rainCanvas" style="display:block;"></canvas>
</div>
<div class="panel" id="mvpPanel">
  <div class="ph"><h2>Missing-value patterns — which samples are missing together</h2>
    <div style="display:flex;gap:6px;align-items:center;">
      <button class="exp-btn" onclick="exportMvp()" style="padding:3px 9px;font-size:10px;">&#11015; xlsx</button>
      <button class="exp-btn" onclick="exportCanvas('mvpCanvas','proteogen_missing_patterns')" style="padding:3px 9px;font-size:10px;">&#11015; PNG</button>
    </div></div>
  <div id="mvpInfo" style="font-size:11px;color:var(--tx2);margin:2px 0 8px;"></div>
  <canvas id="mvpCanvas" style="display:block;"></canvas>
  <div id="mvpList" style="font-size:11px;color:var(--tx2);margin-top:8px;line-height:1.55;"></div>
</div>
"""

FIG2611_RIDGE_HTML = """
  <div class="panel" id="gseaRidgePanel">
    <div class="ph"><h2>Leading edges — log2FC of their proteins</h2>
      <button class="exp-btn" onclick="exportCanvas('gseaRidgeCanvas','proteogen_GSEA_ridges_'+gseaFileName())" style="padding:3px 9px;font-size:10px;">⬇ PNG</button></div>
    <div style="font-size:10.5px;color:var(--tx3);margin:-4px 0 8px;">Each ridge = density of the log2FC of the
      pathway's leading-edge proteins in this contrast; ticks = proteins (dark = DEP under the run rule).
      Same pathways and filters as the NES chart. A pathway carried by a few strong proteins has a
      flat ridge with distant ticks; one carried by many small changes, a narrow ridge off zero.
      Click a ridge to list its proteins.</div>
    <canvas id="gseaRidgeCanvas" style="display:block;width:100%;"></canvas>
    <div id="gseaRidgeMsg" style="display:none;color:var(--tx2);font-size:12px;padding:18px 4px;"></div>
  </div>
"""

FIG2611_FC_HTML = """
<!-- FC vs FC (09/11/2026) -->
<div id="fcpage" class="page">
  <div class="panel">
    <div class="ph"><h2>log2FC vs log2FC — do two contrasts respond the same way?</h2>
      <div class="exp-bar" style="margin:0;">
        <span class="exp-lbl">X</span><select id="fcX" onchange="drawFC()"></select>
        <label class="exp-lbl" style="cursor:pointer;"><input type="checkbox" id="fcInvX" onchange="drawFC()"> ⇄</label>
        <span class="exp-lbl">Y</span><select id="fcY" onchange="drawFC()"></select>
        <label class="exp-lbl" style="cursor:pointer;"><input type="checkbox" id="fcInvY" onchange="drawFC()"> ⇄</label>
        <span class="exp-lbl">Show</span><select id="fcShow" onchange="drawFC()">
          <option value="all">all proteins</option><option value="dep">DEP in X or Y</option></select>
        <button class="exp-btn" onclick="exportCanvas('fcCanvas','proteogen_FCvsFC')" style="padding:3px 9px;font-size:10px;">⬇ PNG</button>
        <button class="exp-btn grn" onclick="exportFC()" style="padding:3px 9px;font-size:10px;">⬇ xlsx</button>
      </div></div>
    <div id="fcInfo" style="font-size:11px;color:var(--tx2);margin:2px 0 8px;"></div>
    <div style="display:flex;gap:18px;flex-wrap:wrap;align-items:flex-start;">
      <canvas id="fcCanvas" style="display:block;"></canvas>
      <div id="fcSide" style="flex:1;min-width:240px;font-size:11.5px;line-height:1.6;"></div>
    </div>
    <div style="font-size:10.5px;color:var(--tx3);margin-top:6px;">Status of each protein under the run rule in
      each contrast. Dashed diagonal = identical response; solid line = major-axis fit on the shared DEP (slope &lt; 1:
      weaker response in Y), drawn from 5 shared DEP. Hover for details, click a protein to find it in the volcano.</div>
  </div>
</div>
"""

FIG2611_JS = r"""<script>
/* ── Figures exploratoires (09/11/2026) : raincloud, motifs de manquants, ridge plot
   GSEA, flèches de biplot, page FC vs FC, export iPath3. Chaque figure se dessine à
   l'ouverture de sa page ; une figure sans données se masque ou le dit. */
(function(){
  function cv(n, d){ try{ var v = getComputedStyle(document.documentElement).getPropertyValue(n).trim(); return v || d; }catch(e){ return d; } }
  function esc(s){ return String(s == null ? '' : s).replace(/[&<>"']/g, function(ch){
    return {'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[ch]; }); }
  function pal(){ return {bg: cv('--bg2', '#161b22'), bg3: cv('--bg3', '#21262d'), tx: cv('--tx', '#e6edf3'),
    tx2: cv('--tx2', '#8b949e'), tx3: cv('--tx3', '#6e7681'), bd: cv('--bd2', '#30363d')}; }
  function setup(cvs, W, H){
    var dpr = window.devicePixelRatio || 1;
    cvs.width = Math.round(W * dpr); cvs.height = Math.round(H * dpr);
    cvs.style.width = W + 'px'; cvs.style.height = H + 'px';
    var ctx = cvs.getContext('2d'); ctx.setTransform(dpr, 0, 0, dpr, 0, 0); return ctx;
  }
  function condCol(c){ return (window.COND_COLORS && COND_COLORS[c]) || '#8b949e'; }
  function dark(c){ var m = /^#?([0-9a-f]{6})$/i.exec(String(c || '')); if(!m) return c;
    var n = parseInt(m[1], 16), k = 0.62;
    return 'rgb(' + Math.round(((n >> 16) & 255) * k) + ',' + Math.round(((n >> 8) & 255) * k) + ',' + Math.round((n & 255) * k) + ')'; }
  // encre lisible sur le fond courant : couleur assombrie en thème clair, éclaircie en thème sombre
  function isDarkBg(){ var m = /#?([0-9a-f]{2})([0-9a-f]{2})([0-9a-f]{2})/i.exec(cv('--bg2', '#161b22'));
    if(!m) return false; return (0.299 * parseInt(m[1], 16) + 0.587 * parseInt(m[2], 16) + 0.114 * parseInt(m[3], 16)) < 110; }
  function light(c){ var m = /^#?([0-9a-f]{6})$/i.exec(String(c || '')); if(!m) return c;
    var n = parseInt(m[1], 16), k = 0.35, f = function(v){ return Math.round(v + (255 - v) * k); };
    return 'rgb(' + f((n >> 16) & 255) + ',' + f((n >> 8) & 255) + ',' + f(n & 255) + ')'; }
  function ink(c){ return isDarkBg() ? light(c) : dark(c); }
  function rgba(c, a){ var m = /^#?([0-9a-f]{6})$/i.exec(String(c || '')); if(!m) return c;
    var n = parseInt(m[1], 16); return 'rgba(' + ((n >> 16) & 255) + ',' + ((n >> 8) & 255) + ',' + (n & 255) + ',' + a + ')'; }
  function sampleLabel(s){ return (typeof SAMPLE_LABELS !== 'undefined' && SAMPLE_LABELS && SAMPLE_LABELS[s]) || s; }
  function clab(c, inv){ var p = String(c).split('_vs_'); return (inv && p.length === 2 ? p[1] + ' vs ' + p[0] : String(c).replace(/_vs_/g, ' vs ')).replace(/_/g, ' '); }
  function rule(){ return window.DEIMOS_RULE || {lfc: 0, ptype: 'p', p: 0.05, text: ''}; }
  function sig(p){ var R = rule(); return typeof isSig === 'function' ? isSig(p, R.lfc, R.ptype, R.p) : false; }
  function fmt(v, d){ return v == null || isNaN(v) ? '—' : (+v).toFixed(d == null ? 2 : d); }
  function fp(v){ if(v == null || v === '') return '—'; var x = +v; return x === 0 ? '0' : x < 1e-3 ? x.toExponential(2) : x.toPrecision(3); }
  function tip(){ var t = document.getElementById('fig2611Tip');
    if(!t){ t = document.createElement('div'); t.className = 'tip'; t.id = 'fig2611Tip'; document.body.appendChild(t); } return t; }
  function showTip(e, html){ var t = tip(); t.innerHTML = html; t.style.display = 'block';
    t.style.left = Math.min(e.clientX + 14, window.innerWidth - 320) + 'px'; t.style.top = (e.clientY - 10) + 'px'; }
  function hideTip(){ var t = document.getElementById('fig2611Tip'); if(t) t.style.display = 'none'; }
  function pearson(xs, ys){ var n = xs.length; if(n < 3) return null; var mx = 0, my = 0, i;
    for(i = 0; i < n; i++){ mx += xs[i]; my += ys[i]; } mx /= n; my /= n;
    var sxx = 0, syy = 0, sxy = 0; for(i = 0; i < n; i++){ var a = xs[i] - mx, b = ys[i] - my; sxx += a * a; syy += b * b; sxy += a * b; }
    return sxx > 0 && syy > 0 ? sxy / Math.sqrt(sxx * syy) : null; }
  function silverman(v){ var n = v.length; if(n < 2) return 0.25;
    var m = v.reduce(function(a, b){ return a + b; }, 0) / n, s = Math.sqrt(v.reduce(function(a, b){ return a + (b - m) * (b - m); }, 0) / (n - 1));
    var w = v.slice().sort(function(a, b){ return a - b; }), iqr = w[Math.floor(0.75 * (n - 1))] - w[Math.floor(0.25 * (n - 1))];
    var sd = iqr > 0 ? Math.min(s, iqr / 1.349) : s; return sd > 0 ? 0.9 * sd * Math.pow(n, -0.2) : 0.25; }
  function kde(v, grid, bw){ return grid.map(function(g){ var s = 0; for(var i = 0; i < v.length; i++){ var z = (g - v[i]) / bw; s += Math.exp(-0.5 * z * z); } return s; }); }
  function thin(a, n){ if(a.length <= n) return a; var out = [], step = a.length / n; for(var i = 0; i < n; i++) out.push(a[Math.floor(i * step)]); return out; }
  function jit(i){ var x = Math.sin((i + 1) * 12.9898) * 43758.5453; return x - Math.floor(x); }
  function fit(ctx, s, w){ s = String(s); if(ctx.measureText(s).width <= w) return s;
    while(s.length > 4 && ctx.measureText(s + '…').width > w) s = s.slice(0, -1); return s + '…'; }
  var IMP = '#d29922';

  /* ── 1. Raincloud (QC / PCA) ── */
  function quantFromDensity(grid, dens, qs){
    var cum = [0], i; for(i = 1; i < grid.length; i++) cum.push(cum[i - 1] + (dens[i] + dens[i - 1]) / 2 * (grid[i] - grid[i - 1]));
    var tot = cum[cum.length - 1]; if(!(tot > 0)) return null;
    return qs.map(function(q){ var t = q * tot; for(i = 1; i < cum.length; i++){ if(cum[i] >= t){
      var f = (t - cum[i - 1]) / ((cum[i] - cum[i - 1]) || 1); return grid[i - 1] + f * (grid[i] - grid[i - 1]); } } return grid[grid.length - 1]; });
  }
  window.drawRaincloud = function(){
    var D = (typeof RAIN_DATA !== 'undefined') ? RAIN_DATA : null, cvs = document.getElementById('rainCanvas'),
        panel = document.getElementById('rainPanel'), info = document.getElementById('rainInfo');
    if(!cvs || !panel) return;
    if(!D || !D.order || !D.order.length){ panel.style.display = 'none'; return; }
    var sel = document.getElementById('rainMode');
    if(!sel.getAttribute('data-init')){ sel.value = D.order.length > 36 ? 'c' : 's'; sel.setAttribute('data-init', '1'); }
    var mode = sel.value, rows = [], G = D.grid, nG = G.length;
    if(mode === 's'){
      D.order.forEach(function(s){ var d = D.samples[s];
        rows.push({lab: sampleLabel(s), cond: d.cond, dO: d.do, dI: d.di || [], q: d.q, pO: d.po, pI: d.pi, nO: d.n_obs, nI: d.n_imp, mo: d.mo, mi: d.mi}); });
    } else {
      var by = {}, ord = [];
      D.order.forEach(function(s){ var d = D.samples[s], r = by[d.cond];
        if(!r){ r = by[d.cond] = {cond: d.cond, dO: new Array(nG).fill(0), dI: new Array(nG).fill(0), pO: [], pI: [], nO: 0, nI: 0, ns: 0}; ord.push(d.cond); }
        d.do.forEach(function(v, i){ r.dO[i] += v; }); (d.di || []).forEach(function(v, i){ r.dI[i] += v; });
        r.pO = r.pO.concat(d.po); r.pI = r.pI.concat(d.pi); r.nO += d.n_obs; r.nI += d.n_imp; r.ns++; });
      ord.forEach(function(c){ var r = by[c]; r.lab = c + ' (n=' + r.ns + ')'; r.q = quantFromDensity(G, r.dO, [0.05, 0.25, 0.5, 0.75, 0.95]);
        r.pO = thin(r.pO, 260); r.pI = thin(r.pI, 260); if(!r.nI) r.dI = []; rows.push(r); });
    }
    var P = pal(), W = Math.max(680, (cvs.parentElement.clientWidth || 900) - 30);
    var LW = mode === 's' ? 120 : 210, RW = 96, TH = 30, BH = 40, ROW = rows.length > 40 ? 26 : 46;
    var H = TH + rows.length * ROW + BH, ctx = setup(cvs, W, H);
    ctx.fillStyle = P.bg; ctx.fillRect(0, 0, W, H);
    var x0 = LW, x1 = W - RW, gx0 = G[0], gx1 = G[nG - 1];
    function X(v){ return x0 + (v - gx0) / (gx1 - gx0) * (x1 - x0); }
    var mx = 0; rows.forEach(function(r){ r.dO.forEach(function(v){ if(v > mx) mx = v; }); });
    mx = mx || 1;
    // graduations
    ctx.strokeStyle = P.bg3; ctx.lineWidth = 1; ctx.font = '10px sans-serif'; ctx.textAlign = 'center';
    for(var t = Math.ceil(gx0); t <= gx1; t++){ if(t % 2) continue; var xt = X(t);
      ctx.beginPath(); ctx.moveTo(xt, TH - 4); ctx.lineTo(xt, H - BH + 4); ctx.stroke();
      ctx.fillStyle = P.tx3; ctx.fillText(t, xt, H - BH + 16); }
    ctx.fillStyle = P.tx2; ctx.fillText('log₂ intensity — matrix of the tests (Log2_Impute)', (x0 + x1) / 2, H - 8);
    // légende
    ctx.textAlign = 'left'; ctx.font = '10.5px sans-serif';
    ctx.fillStyle = rgba('#8b949e', 0.55); ctx.fillRect(x0, 9, 14, 9); ctx.fillStyle = P.tx2; ctx.fillText('observed (condition colour)', x0 + 19, 17);
    if(D.mask){ ctx.fillStyle = rgba(IMP, 0.5); ctx.fillRect(x0 + 190, 9, 14, 9); ctx.fillStyle = P.tx2; ctx.fillText('imputed (missing in raw_data) — shape only, share at right', x0 + 209, 17); }
    ctx.fillText('box: observed, 5–25–50–75–95 %', x0 + (D.mask ? 560 : 190), 17);
    ctx.textAlign = 'right'; ctx.fillStyle = P.tx3; ctx.fillText('imputed', W - 8, 17);
    var hC = ROW * 0.6, lastCond = null;
    rows.forEach(function(r, i){
      var y0 = TH + i * ROW, yb = y0 + hC + 2, col = condCol(r.cond);
      if(r.cond !== lastCond && i > 0){ ctx.strokeStyle = P.bd; ctx.beginPath(); ctx.moveTo(8, y0 + 1); ctx.lineTo(W - 8, y0 + 1); ctx.stroke(); }
      lastCond = r.cond;
      function cloud(d, sc, fill, stroke){ if(!d || !d.length || !(sc > 0)) return; ctx.beginPath(); ctx.moveTo(X(G[0]), yb);
        for(var k = 0; k < nG; k++) ctx.lineTo(X(G[k]), yb - d[k] / sc * hC);
        ctx.lineTo(X(G[nG - 1]), yb); ctx.closePath(); ctx.fillStyle = fill; ctx.fill(); ctx.strokeStyle = stroke; ctx.lineWidth = 1; ctx.stroke(); }
      cloud(r.dO, mx, rgba(col, 0.55), ink(col));
      // imputées : peu nombreuses, leur densité en nombres serait plate — forme seule, pic à 55 % de celui des observées
      var pO = Math.max.apply(null, r.dO), pI = r.dI.length ? Math.max.apply(null, r.dI) : 0;
      if(pI > 0) cloud(r.dI, pI * mx / (0.55 * (pO || mx)), rgba(IMP, 0.45), IMP);
      if(r.q){ var bh = 5, by0 = yb + 2;
        ctx.strokeStyle = P.tx2; ctx.lineWidth = 1;
        ctx.beginPath(); ctx.moveTo(X(r.q[0]), by0 + bh / 2); ctx.lineTo(X(r.q[1]), by0 + bh / 2);
        ctx.moveTo(X(r.q[3]), by0 + bh / 2); ctx.lineTo(X(r.q[4]), by0 + bh / 2); ctx.stroke();
        ctx.fillStyle = P.bg; ctx.fillRect(X(r.q[1]), by0, X(r.q[3]) - X(r.q[1]), bh); ctx.strokeRect(X(r.q[1]), by0, X(r.q[3]) - X(r.q[1]), bh);
        ctx.strokeStyle = P.tx; ctx.lineWidth = 2; ctx.beginPath(); ctx.moveTo(X(r.q[2]), by0 - 1); ctx.lineTo(X(r.q[2]), by0 + bh + 1); ctx.stroke(); }
      var ry0 = yb + 9, rh = Math.max(4, ROW - hC - 13);
      ctx.fillStyle = ink(col); ctx.globalAlpha = 0.55; r.pO.forEach(function(v, k){ ctx.fillRect(X(v) - 0.9, ry0 + jit(k + i * 977) * rh, 1.8, 1.8); });
      ctx.globalAlpha = 1; ctx.fillStyle = IMP; r.pI.forEach(function(v, k){ ctx.beginPath(); ctx.arc(X(v), ry0 + jit(k * 3 + 1 + i * 131) * rh, 2, 0, 6.283); ctx.fill(); });
      ctx.fillStyle = ink(col); ctx.font = (ROW > 30 ? '11px' : '10px') + ' sans-serif'; ctx.textAlign = 'right';
      ctx.fillText(r.lab.length > 30 ? r.lab.slice(0, 29) + '…' : r.lab, LW - 8, yb + 3);
      var tot = r.nO + r.nI; ctx.textAlign = 'right'; ctx.fillStyle = r.nI ? IMP : P.tx3;
      ctx.fillText(D.mask ? (tot ? (100 * r.nI / tot).toFixed(1) + ' %' : '—') : 'n/a', W - 8, yb + 3);
      r._y0 = y0;
    });
    cvs._rows = rows; cvs._ROW = ROW; cvs._TH = TH;
    cvs.onmousemove = function(e){ var b = cvs.getBoundingClientRect(), y = e.clientY - b.top, k = Math.floor((y - TH) / ROW), r = rows[k];
      if(!r){ hideTip(); return; }
      var mo = r.mo != null ? r.mo : (r.q ? r.q[2] : null), mi = r.mi != null ? r.mi : null;
      showTip(e, '<div class="tg">' + esc(r.lab) + '</div><div class="tl">' + esc(r.cond) + '</div>'
        + '<div class="tl">observed: ' + r.nO + (mo != null ? ' · median ' + fmt(mo) : '') + '</div>'
        + (D.mask ? '<div class="tl">imputed: ' + r.nI + (mi != null ? ' · median ≈ ' + fmt(mi) : '') + '</div>' : '')); };
    cvs.onmouseleave = hideTip;
    if(info){
      var nO = 0, nI = 0; D.order.forEach(function(s){ nO += D.samples[s].n_obs; nI += D.samples[s].n_imp; });
      info.innerHTML = D.n_prot + ' proteins of the tests matrix. ' + (D.mask
        ? (nI ? 'Imputed = missing in raw_data for that sample: <b>' + (100 * nI / (nO + nI)).toFixed(1) + ' %</b> of values. '
              + 'A left-shifted amber cloud is expected (values imputed below detection); an imputed cloud inside the observed one means the imputation is not left-censored.'
              : 'No imputed value in this matrix.')
        : 'Imputation status unavailable (no raw intensities in the workbook): observed values only.');
    }
  };

  /* ── 2. Motifs de valeurs manquantes (UpSet) ── */
  var MVP_CLS = {cond: {c: '#8957e5', t: 'whole condition(s) missing', h: 'candidates for biological absence'},
                 single: {c: '#8b949e', t: 'one sample', h: 'technical loss'},
                 within: {c: '#2da44e', t: 'several samples of one condition', h: ''},
                 mixed: {c: '#d29922', t: 'spread across conditions', h: 'low abundance, near detection limit'},
                 all: {c: '#57606a', t: 'missing everywhere', h: ''}};
  var mvpSel = null;
  window.drawMissingPatterns = function(){
    var D = (typeof MVP_DATA !== 'undefined') ? MVP_DATA : null, cvs = document.getElementById('mvpCanvas'),
        panel = document.getElementById('mvpPanel'), info = document.getElementById('mvpInfo');
    if(!cvs || !panel) return;
    if(!D || !D.patterns || !D.patterns.length){
      if(D && D.n_prot){ info.textContent = 'No missing value in raw_data (' + D.n_prot + ' proteins).'; cvs.style.display = 'none'; }
      else panel.style.display = 'none';
      return; }
    var P = pal(), nS = D.samples.length, nP = D.patterns.length, avail = Math.max(700, (cvs.parentElement.clientWidth || 900) - 30);
    var SW = 110, LW = 130, x0 = SW + LW, CW = Math.max(14, Math.min(30, (avail - x0 - 20) / nP));
    var W = Math.min(avail, x0 + nP * CW + 20), BT = 26, BH = 150, RH = nS > 30 ? 10 : 15, MT = BT + BH + 10;
    var H = MT + nS * RH + 34, ctx = setup(cvs, W, H);
    ctx.fillStyle = P.bg; ctx.fillRect(0, 0, W, H);
    var mx = Math.max.apply(null, D.patterns.map(function(p){ return p.n; })), smx = Math.max.apply(null, D.set_size.concat([1]));
    // barres des motifs
    ctx.font = '9.5px sans-serif'; ctx.textAlign = 'center';
    D.patterns.forEach(function(p, j){
      var x = x0 + j * CW + CW / 2, h = p.n / mx * BH, c = MVP_CLS[p.k].c;
      ctx.fillStyle = mvpSel === j ? ink(c) : c; ctx.fillRect(x - CW * 0.36, BT + BH - h, CW * 0.72, h);
      ctx.fillStyle = P.tx2; ctx.fillText(p.n, x, BT + BH - h - 3);
    });
    ctx.fillStyle = P.tx2; ctx.textAlign = 'right'; ctx.fillText('proteins', x0 - 6, BT + 10);
    ctx.fillText('per pattern', x0 - 6, BT + 22);
    // matrice
    var lastC = null;
    D.samples.forEach(function(s, i){
      var y = MT + i * RH + RH / 2, col = condCol(D.cond[i]);
      if(i % 2 === 0){ ctx.fillStyle = rgba('#8b949e', 0.07); ctx.fillRect(x0, y - RH / 2, nP * CW, RH); }
      if(D.cond[i] !== lastC && i > 0){ ctx.strokeStyle = P.bd; ctx.beginPath(); ctx.moveTo(8, y - RH / 2); ctx.lineTo(x0 + nP * CW, y - RH / 2); ctx.stroke(); }
      lastC = D.cond[i];
      ctx.fillStyle = ink(col); ctx.font = (RH > 12 ? '10.5px' : '9px') + ' sans-serif'; ctx.textAlign = 'right';
      var lb = D.labels[i] || s; ctx.fillText(lb.length > 20 ? lb.slice(0, 19) + '…' : lb, x0 - 6, y + 3.5);
      var w = D.set_size[i] / smx * (SW - 46); ctx.fillStyle = rgba(col, 0.8); ctx.fillRect(SW - 6 - w, y - RH * 0.32, w, RH * 0.64);
      ctx.fillStyle = P.tx3; ctx.textAlign = 'right'; ctx.font = '9px sans-serif'; ctx.fillText(D.set_size[i], SW - 10 - w, y + 3);
    });
    D.patterns.forEach(function(p, j){
      var x = x0 + j * CW + CW / 2, set = {}; p.m.forEach(function(i){ set[i] = 1; });
      if(p.m.length > 1){ ctx.strokeStyle = P.tx; ctx.lineWidth = 2; ctx.beginPath();
        ctx.moveTo(x, MT + Math.min.apply(null, p.m) * RH + RH / 2); ctx.lineTo(x, MT + Math.max.apply(null, p.m) * RH + RH / 2); ctx.stroke(); }
      for(var i = 0; i < nS; i++){ ctx.beginPath(); ctx.arc(x, MT + i * RH + RH / 2, Math.min(4, RH * 0.32), 0, 6.283);
        ctx.fillStyle = set[i] ? P.tx : rgba('#8b949e', 0.28); ctx.fill(); }
    });
    ctx.fillStyle = P.tx3; ctx.font = '9.5px sans-serif'; ctx.textAlign = 'center';
    ctx.fillText(D.level === 'condition' ? 'proteins absent' : 'missing values per sample', SW / 2, MT - 4);
    ctx.textAlign = 'left'; ctx.fillText('top ' + nP + ' of ' + D.n_patterns + ' patterns · click a bar to list its proteins', x0, H - 10);
    cvs._g = {x0: x0, CW: CW, nP: nP, BT: BT, H: H};
    function pick(e){ var b = cvs.getBoundingClientRect(), x = e.clientX - b.left, j = Math.floor((x - x0) / CW); return j >= 0 && j < nP ? j : -1; }
    function names(p){ return p.m.map(function(i){ return D.labels[i] || D.samples[i]; }); }
    cvs.onmousemove = function(e){ var j = pick(e); if(j < 0){ hideTip(); cvs.style.cursor = 'default'; return; }
      var p = D.patterns[j], cl = MVP_CLS[p.k]; cvs.style.cursor = 'pointer';
      showTip(e, '<div class="tg">' + p.n + ' proteins</div><div class="tl">' + esc(cl.t) + (cl.h ? ' — ' + esc(cl.h) : '') + '</div>'
        + '<div class="tl">missing in: ' + esc(names(p).slice(0, 12).join(', ')) + (p.m.length > 12 ? '…' : '') + '</div>'); };
    cvs.onmouseleave = hideTip;
    cvs.onclick = function(e){ var j = pick(e); if(j < 0) return; mvpSel = j; drawMissingPatterns();
      var p = D.patterns[j], box = document.getElementById('mvpList');
      if(box) box.innerHTML = '<b style="color:var(--tx);">' + p.n + ' proteins missing in ' + esc(names(p).join(', ')) + '</b> ('
        + esc(MVP_CLS[p.k].t) + ')' + (p.g.length < p.n ? ' — first ' + p.g.length + ':' : ':') + '<br>' + esc(p.g.filter(Boolean).join(', ')); };
    if(info){
      var tot = D.n_with_na || 1, h = D.n_with_na + ' of ' + D.n_prot + ' proteins have at least one missing value in raw_data (before filtering and imputation). '
        + (D.level === 'condition' ? '<b>' + D.n_samples + ' samples: patterns are drawn per condition</b> (a condition is missing when all its samples are); classes below are counted per sample. ' : '');
      h += '<span style="display:inline-flex;flex-wrap:wrap;gap:12px;margin-top:4px;">';
      ['cond', 'single', 'within', 'mixed', 'all'].forEach(function(k){ var n = D.class_tot[k] || 0; if(!n) return;
        h += '<span><span style="display:inline-block;width:10px;height:10px;background:' + MVP_CLS[k].c + ';margin-right:4px;vertical-align:-1px;"></span>'
          + esc(MVP_CLS[k].t) + ' <b>' + n + '</b> (' + (100 * n / tot).toFixed(0) + ' %)' + (MVP_CLS[k].h ? ' <span style="color:var(--tx3);">' + esc(MVP_CLS[k].h) + '</span>' : '') + '</span>'; });
      info.innerHTML = h + '</span>';
    }
  };
  window.exportMvp = function(){
    var D = (typeof MVP_DATA !== 'undefined') ? MVP_DATA : null; if(!D || !D.patterns) return;
    var rows = D.patterns.map(function(p, j){ return {'Rank': j + 1, 'Proteins': p.n, 'Class': MVP_CLS[p.k].t,
      'Missing in': p.m.map(function(i){ return D.labels[i] || D.samples[i]; }).join('; '),
      'Conditions': p.m.map(function(i){ return D.cond[i]; }).filter(function(c, k, a){ return a.indexOf(c) === k; }).join('; '),
      'Proteins listed': p.g.length, 'Proteins (first 200 at most)': p.g.join('; ')}; });
    var per = D.samples.map(function(s, i){ var o = {}; o[D.level === 'condition' ? 'Condition' : 'Sample'] = D.labels[i] || s;
      if(D.level !== 'condition') o['Condition'] = D.cond[i];
      o[D.level === 'condition' ? 'Proteins absent (all samples missing)' : 'Missing values'] = D.set_size[i];
      o['Missing (%)'] = +(100 * D.set_size[i] / D.n_prot).toFixed(2); return o; });
    var cls = Object.keys(MVP_CLS).map(function(k){ return {'Class': MVP_CLS[k].t, 'Proteins': D.class_tot[k] || 0, 'Reading': MVP_CLS[k].h}; });
    xls(makeWb([{name: 'Patterns', data: rows}, {name: D.level === 'condition' ? 'Per condition' : 'Per sample', data: per},
                {name: 'Classes (per sample)', data: cls}]), 'proteogen_missing_patterns.xlsx');
  };

  /* ── 3. Ridge plot des leading edges (GSEA) ── */
  window.drawGseaRidges = function(){
    var cvs = document.getElementById('gseaRidgeCanvas'), msg = document.getElementById('gseaRidgeMsg'),
        S = typeof window.gseaState === 'function' ? window.gseaState() : null;
    if(!cvs) return;
    function none(t){ cvs.style.display = 'none'; msg.style.display = 'block'; msg.textContent = t; }
    if(!S || !S.data) return none('No GSEA pathway for this contrast.');
    var top = parseInt((document.getElementById('gseaTop') || {}).value) || 15;
    var up = S.rows.filter(function(t){ return S.nes(t) > 0; }).slice(0, top), dn = S.rows.filter(function(t){ return S.nes(t) < 0; }).slice(-top);
    var show = up.concat(dn); if(!show.length) return none('No pathway passes the current filters.');
    var all = (typeof fullRows === 'function' ? fullRows(S.c) : []), idx = {}, sg = S.inv ? -1 : 1;
    all.forEach(function(p){ idx[p.name] = p; });
    var R = rule(), le = [];
    var items = show.map(function(t){
      var v = [], s = []; (t.lp || []).forEach(function(id){ var p = idx[id]; if(p && p.d != null){ v.push(sg * p.d); s.push(sig(p)); le.push(Math.abs(p.d)); } });
      return {t: t, v: v, s: s}; });
    if(!le.length) return none('Leading-edge proteins could not be matched to the proteins of the workbook.');
    cvs.style.display = 'block'; msg.style.display = 'none';
    le.sort(function(a, b){ return a - b; });
    var m = Math.min(5, Math.max(le[le.length - 1] + 0.6, 1.6 * (R.lfc || 0.5), 1)), allD = all.map(function(p){ return sg * p.d; }).filter(function(x){ return x != null && !isNaN(x); });
    var P = pal(), W = Math.max(680, (cvs.parentElement.clientWidth || 900) - 30), LW = Math.min(400, W * 0.36), RW = 150, ROW = 24, TH = 18, AMP = ROW * 1.75, BH = 38;
    var nR = items.length + 1, H = TH + AMP + (nR - 1) * ROW + 12 + BH, ctx = setup(cvs, W, H);
    ctx.fillStyle = P.bg; ctx.fillRect(0, 0, W, H);
    var x0 = LW + 12, x1 = W - RW; function X(v){ return x0 + (Math.max(-m, Math.min(m, v)) + m) / (2 * m) * (x1 - x0); }
    var grid = []; for(var g = 0; g <= 140; g++) grid.push(-m + 2 * m * g / 140);
    ctx.strokeStyle = P.bg3; ctx.lineWidth = 1; ctx.font = '10px sans-serif'; ctx.textAlign = 'center';
    var step = m > 4 ? 2 : m > 2 ? 1 : 0.5;
    for(var tk = -Math.floor(m / step) * step; tk <= m + 1e-9; tk += step){ var xt = X(tk);
      ctx.beginPath(); ctx.moveTo(xt, TH); ctx.lineTo(xt, H - BH + 4); ctx.stroke(); ctx.fillStyle = P.tx3; ctx.fillText(+tk.toFixed(1), xt, H - BH + 16); }
    ctx.strokeStyle = P.tx3; ctx.beginPath(); ctx.moveTo(X(0), TH); ctx.lineTo(X(0), H - BH + 4); ctx.stroke();
    if(R.lfc > 0){ ctx.setLineDash([3, 3]); ctx.strokeStyle = P.bd; [-R.lfc, R.lfc].forEach(function(v){ ctx.beginPath(); ctx.moveTo(X(v), TH); ctx.lineTo(X(v), H - BH + 4); ctx.stroke(); }); ctx.setLineDash([]); }
    ctx.fillStyle = P.tx2; ctx.fillText('log₂FC in ' + clab(S.c, S.inv) + (R.lfc > 0 ? '  ·  dashed = ±' + (+R.lfc).toFixed(2) + ' (run rule)' : ''), (x0 + x1) / 2, H - 8);
    function ridge(k, v, col, lab, right, sgs){
      var yb = TH + AMP + k * ROW;
      if(v.length >= 5){ var bw = Math.min(v.length < 8 ? 0.25 : 0.5, Math.max(0.1, silverman(v))), d = kde(v, grid, bw), dm = Math.max.apply(null, d) || 1;
        ctx.beginPath(); ctx.moveTo(X(grid[0]), yb); grid.forEach(function(gv, i){ ctx.lineTo(X(gv), yb - d[i] / dm * AMP); }); ctx.lineTo(X(grid[grid.length - 1]), yb); ctx.closePath();
        ctx.fillStyle = P.bg; ctx.fill(); ctx.fillStyle = rgba(col, isDarkBg() ? 0.7 : 0.55); ctx.fill(); ctx.strokeStyle = ink(col); ctx.lineWidth = 1.2; ctx.stroke(); }
      ctx.strokeStyle = P.bd; ctx.beginPath(); ctx.moveTo(x0, yb); ctx.lineTo(x1, yb); ctx.stroke();
      if(sgs){ v.forEach(function(x, i){ ctx.strokeStyle = sgs[i] ? ink(col) : rgba(col, 0.6); ctx.lineWidth = sgs[i] ? 1.4 : 1;
        ctx.beginPath(); ctx.moveTo(X(x), yb - (v.length < 5 ? 6 : 0)); ctx.lineTo(X(x), yb + 5); ctx.stroke(); }); }
      ctx.fillStyle = P.tx; ctx.font = '11px sans-serif'; ctx.textAlign = 'right'; ctx.fillText(fit(ctx, lab, LW - 12), LW, yb - 3);
      ctx.fillStyle = P.tx3; ctx.font = '10px sans-serif'; ctx.textAlign = 'left'; ctx.fillText(right, x1 + 8, yb - 3);
    }
    var med = function(v){ if(!v.length) return null; var w = v.slice().sort(function(a, b){ return a - b; }); return w[Math.floor(w.length / 2)]; };
    ridge(0, thin(allD, 2500), '#8b949e', 'All quantified proteins', allD.length + ' proteins', null);
    items.forEach(function(it, k){
      var n = it.v.length, ns = it.s.filter(Boolean).length, md = med(it.v);
      ridge(k + 1, it.v, S.nes(it.t) > 0 ? '#f85149' : '#388bfd', it.t.n, n + ' LE · ' + ns + ' DEP · med ' + fmt(md), it.s);
      it.n = n; it.ns = ns; it.md = md; });
    cvs._items = items;
    function at(e){ var b = cvs.getBoundingClientRect(), y = e.clientY - b.top, k = Math.round((y - TH - AMP + ROW * 0.5) / ROW) - 1;
      return k >= 0 && k < items.length ? items[k] : null; }
    cvs.onmousemove = function(e){ var it = at(e); if(!it){ hideTip(); cvs.style.cursor = 'default'; return; } cvs.style.cursor = 'pointer';
      var big = it.v.filter(function(x){ return Math.abs(x) >= (R.lfc || 0); }).length;
      showTip(e, '<div class="tg">' + esc(it.t.n) + '</div><div class="tl">NES ' + fmt(S.nes(it.t)) + ' · FDR ' + (it.t.q === 0 && S.data.n_perm ? '< ' + (1 / S.data.n_perm).toPrecision(2) : fp(it.t.q)) + '</div>'
        + '<div class="tl">' + it.n + ' leading-edge proteins matched (of ' + (it.t.lp || []).length + '), ' + it.ns + ' DEP</div>'
        + '<div class="tl">median log2FC ' + fmt(it.md) + (R.lfc > 0 ? ' · ' + big + ' with |log2FC| ≥ ' + (+R.lfc).toFixed(2) : '') + '</div>'); };
    cvs.onmouseleave = hideTip;
    cvs.onclick = function(e){ var it = at(e); if(it && typeof window.gseaSelect === 'function') window.gseaSelect(S.key(it.t)); };
  };

  /* ── 4. Flèches de biplot sur le score plot (PCA de Deimos) ── */
  (function(){
    var orig = window.drawPCALoad;
    if(typeof orig !== 'function') return;
    window.drawPCALoad = function(){
      orig.apply(this, arguments);
      var cb = document.getElementById('pcaBiplot'), c = document.getElementById('pcaLoadScores');
      if(!cb || !cb.checked || !c || !c._sx || typeof PCA_LOAD === 'undefined' || !PCA_LOAD) return;
      var D = PCA_LOAD, drv = D.proteins.filter(function(p){ return p.drv; });
      if(!drv.length) drv = D.proteins.slice().sort(function(a, b){ return (b.x * b.x + b.y * b.y) - (a.x * a.x + a.y * a.y); }).slice(0, 12);
      if(!drv.length) return;
      var sxm = Math.max.apply(null, D.scores.map(function(p){ return Math.abs(p.x); })), sym = Math.max.apply(null, D.scores.map(function(p){ return Math.abs(p.y); }));
      var lxm = Math.max.apply(null, drv.map(function(p){ return Math.abs(p.x); })) || 1, lym = Math.max.apply(null, drv.map(function(p){ return Math.abs(p.y); })) || 1;
      var f = 0.8 * Math.min(sxm / lxm, sym / lym), ctx = c.getContext('2d'), ox = c._sx(0), oy = c._sy(0), P = pal(), placed = [];
      ctx.font = 'bold 9px sans-serif';
      drv.forEach(function(p){
        var col = (typeof _plColor === 'function' && p.grp) ? (typeof _plDark === 'function' ? _plDark(_plColor(p.grp)) : _plColor(p.grp)) : P.tx2;
        var x = c._sx(p.x * f), y = c._sy(p.y * f), a = Math.atan2(y - oy, x - ox);
        ctx.strokeStyle = col; ctx.fillStyle = col; ctx.lineWidth = 1.2; ctx.globalAlpha = 0.85;
        ctx.beginPath(); ctx.moveTo(ox, oy); ctx.lineTo(x, y); ctx.stroke();
        ctx.beginPath(); ctx.moveTo(x, y); ctx.lineTo(x - 7 * Math.cos(a - 0.4), y - 7 * Math.sin(a - 0.4)); ctx.lineTo(x - 7 * Math.cos(a + 0.4), y - 7 * Math.sin(a + 0.4)); ctx.closePath(); ctx.fill();
        ctx.globalAlpha = 1;
        var w = ctx.measureText(p.g).width, lx = x + (Math.cos(a) >= 0 ? 4 : -4 - w), ly = y + (Math.sin(a) >= 0 ? 10 : -4), tries = 0;
        function hit(){ return placed.some(function(b){ return lx < b.x + b.w && lx + w > b.x && ly - 9 < b.y && ly > b.y - 9; }); }
        while(hit() && tries < 8){ ly += Math.sin(a) >= 0 ? 10 : -10; tries++; }
        placed.push({x: lx, y: ly, w: w}); ctx.fillText(p.g, lx, ly);
      });
      ctx.fillStyle = P.tx3; ctx.font = '10px sans-serif'; ctx.textAlign = 'right';
      ctx.fillText('arrows = driving proteins, loadings rescaled to the scores (direction matters, length is relative)', c.width / (window.devicePixelRatio || 1) - 16, 13);
      ctx.textAlign = 'left';
    };
  })();

  /* ── 5. Page FC vs FC ── */
  var FC_CLS = {same: {c: '#8250df', t: 'DEP in both, same direction'}, opp: {c: '#cf222e', t: 'DEP in both, opposite directions'},
                x: {c: '#0969da', t: 'DEP in X only'}, y: {c: '#bf8700', t: 'DEP in Y only'}, ns: {c: '#8b949e', t: 'DEP in neither'}};
  var fcBuilt = false, fcLast = null;
  function initFC(){
    if(!fcBuilt){
      var sx = document.getElementById('fcX'), sy = document.getElementById('fcY');
      var opts = CONTRASTS.map(function(c){ return '<option value="' + esc(c) + '">' + esc(clab(c)) + '</option>'; }).join('');
      sx.innerHTML = opts; sy.innerHTML = opts; sx.value = CONTRASTS[0]; sy.value = CONTRASTS[1] || CONTRASTS[0]; fcBuilt = true;
    }
    requestAnimationFrame(drawFC);
  }
  function fcData(){
    var cx = document.getElementById('fcX').value, cy = document.getElementById('fcY').value,
        ix = document.getElementById('fcInvX').checked ? -1 : 1, iy = document.getElementById('fcInvY').checked ? -1 : 1;
    var A = fullRows(cx), B = fullRows(cy), idx = {}, pts = [];
    B.forEach(function(p){ idx[p.name] = p; });
    A.forEach(function(p){ var q = idx[p.name]; if(!q || p.d == null || q.d == null) return;
      var dx = ix * p.d, dy = iy * q.d, sx = sig(p), sy = sig(q);
      pts.push({n: p.name, g: (typeof geneOf === 'function' ? geneOf(p) : p.g) || '', desc: p.desc || '', dx: dx, dy: dy,
                px: p.p, qx: p.padj, py: q.p, qy: q.padj, cls: sx && sy ? (dx * dy > 0 ? 'same' : 'opp') : sx ? 'x' : sy ? 'y' : 'ns'}); });
    return {cx: cx, cy: cy, ix: ix, iy: iy, pts: pts};
  }
  window.drawFC = function(){
    var cvs = document.getElementById('fcCanvas'), side = document.getElementById('fcSide'), info = document.getElementById('fcInfo');
    if(!cvs) return;
    if(CONTRASTS.length < 2){ cvs.style.display = 'none'; side.innerHTML = ''; info.textContent = 'Needs at least two contrasts.'; return; }
    var F = fcData(), R = rule(), showAll = document.getElementById('fcShow').value === 'all';
    var pts = showAll ? F.pts : F.pts.filter(function(p){ return p.cls !== 'ns'; }); fcLast = F;
    var cnt = {same: 0, opp: 0, x: 0, y: 0, ns: 0}, q = {pp: 0, mm: 0, mp: 0, pm: 0};
    F.pts.forEach(function(p){ cnt[p.cls]++; if(p.cls === 'same' || p.cls === 'opp') q[(p.dx > 0 ? 'p' : 'm') + (p.dy > 0 ? 'p' : 'm')]++; });
    // pente et r sur les DEP COMMUNES : sur l'union, les DEP d'un seul contraste (sélectionnées sur
    // un seul axe) forment une croix qui fausse la pente ; la concordance de signe lit le reste
    var shared = F.pts.filter(function(p){ return p.cls === 'same' || p.cls === 'opp'; });
    var rAll = pearson(F.pts.map(function(p){ return p.dx; }), F.pts.map(function(p){ return p.dy; })),
        rSh = shared.length >= 5 ? pearson(shared.map(function(p){ return p.dx; }), shared.map(function(p){ return p.dy; })) : null;
    var slope = null, mxm = 0, mym = 0;
    if(shared.length >= 5){ shared.forEach(function(p){ mxm += p.dx; mym += p.dy; }); mxm /= shared.length; mym /= shared.length;
      var sxx = 0, syy = 0, sxy = 0; shared.forEach(function(p){ var a = p.dx - mxm, b = p.dy - mym; sxx += a * a; syy += b * b; sxy += a * b; });
      if(Math.abs(sxy) > 1e-12) slope = (syy - sxx + Math.sqrt((syy - sxx) * (syy - sxx) + 4 * sxy * sxy)) / (2 * sxy); }
    function conc(k){ var a = F.pts.filter(function(p){ return p.cls === k || p.cls === 'same' || p.cls === 'opp'; });
      var c = a.filter(function(p){ return p.dx * p.dy > 0; }).length; return a.length ? {n: a.length, f: c / a.length} : null; }
    var cX = conc('x'), cY = conc('y');
    var av = []; pts.forEach(function(p){ av.push(Math.abs(p.dx), Math.abs(p.dy)); }); av.sort(function(a, b){ return a - b; });
    var dmx = 0; F.pts.forEach(function(p){ if(p.cls !== 'ns') dmx = Math.max(dmx, Math.abs(p.dx), Math.abs(p.dy)); });
    var m = Math.min(10, Math.max(av.length ? av[Math.floor(0.998 * (av.length - 1))] : 1, dmx, 1.8 * (R.lfc || 0.5), 1)) * 1.05;
    var P = pal(), S = Math.max(420, Math.min(620, (cvs.parentElement.clientWidth || 900) - 300)), pad = {l: 52, r: 16, t: 16, b: 44};
    cvs.style.display = 'block'; var ctx = setup(cvs, S + pad.l + pad.r, S + pad.t + pad.b), W = S + pad.l + pad.r, H = S + pad.t + pad.b;
    ctx.fillStyle = P.bg; ctx.fillRect(0, 0, W, H);
    function X(v){ return pad.l + (Math.max(-m, Math.min(m, v)) + m) / (2 * m) * S; } function Y(v){ return pad.t + (m - Math.max(-m, Math.min(m, v))) / (2 * m) * S; }
    var step = m > 6 ? 2 : m > 3 ? 1 : 0.5; ctx.font = '10px sans-serif'; ctx.lineWidth = 1;
    for(var t = -Math.floor(m / step) * step; t <= m + 1e-9; t += step){ ctx.strokeStyle = P.bg3;
      ctx.beginPath(); ctx.moveTo(X(t), pad.t); ctx.lineTo(X(t), pad.t + S); ctx.moveTo(pad.l, Y(t)); ctx.lineTo(pad.l + S, Y(t)); ctx.stroke();
      ctx.fillStyle = P.tx3; ctx.textAlign = 'center'; ctx.fillText(+t.toFixed(1), X(t), pad.t + S + 14); ctx.textAlign = 'right'; ctx.fillText(+t.toFixed(1), pad.l - 5, Y(t) + 3); }
    ctx.strokeStyle = P.tx3; ctx.beginPath(); ctx.moveTo(X(0), pad.t); ctx.lineTo(X(0), pad.t + S); ctx.moveTo(pad.l, Y(0)); ctx.lineTo(pad.l + S, Y(0)); ctx.stroke();
    if(R.lfc > 0){ ctx.strokeStyle = P.bd; ctx.setLineDash([2, 3]); [-R.lfc, R.lfc].forEach(function(v){ ctx.beginPath(); ctx.moveTo(X(v), pad.t); ctx.lineTo(X(v), pad.t + S); ctx.moveTo(pad.l, Y(v)); ctx.lineTo(pad.l + S, Y(v)); ctx.stroke(); }); }
    ctx.strokeStyle = P.tx2; ctx.setLineDash([6, 4]); ctx.beginPath(); ctx.moveTo(X(-m), Y(-m)); ctx.lineTo(X(m), Y(m)); ctx.stroke(); ctx.setLineDash([]);
    ['ns', 'x', 'y', 'opp', 'same'].forEach(function(k){
      pts.forEach(function(p){ if(p.cls !== k) return; ctx.fillStyle = k === 'ns' ? rgba('#8b949e', 0.35) : rgba(FC_CLS[k].c, 0.85);
        if(k === 'ns') ctx.fillRect(X(p.dx) - 1, Y(p.dy) - 1, 2, 2); else { ctx.beginPath(); ctx.arc(X(p.dx), Y(p.dy), k === 'same' || k === 'opp' ? 3.2 : 2.6, 0, 6.283); ctx.fill(); } }); });
    if(slope != null){ var xa = -m, xb = m, ya = mym + slope * (xa - mxm), yb = mym + slope * (xb - mxm);
      if(Math.abs(ya) > m){ ya = ya > 0 ? m : -m; xa = mxm + (ya - mym) / slope; } if(Math.abs(yb) > m){ yb = yb > 0 ? m : -m; xb = mxm + (yb - mym) / slope; }
      ctx.strokeStyle = P.tx; ctx.lineWidth = 1.6; ctx.beginPath(); ctx.moveTo(X(xa), Y(ya)); ctx.lineTo(X(xb), Y(yb)); ctx.stroke(); ctx.lineWidth = 1; }
    // étiquettes des protéines les plus fortes (DEP dans les deux)
    var both = F.pts.filter(function(p){ return p.cls === 'same' || p.cls === 'opp'; }).sort(function(a, b){ return (Math.abs(b.dx) + Math.abs(b.dy)) - (Math.abs(a.dx) + Math.abs(a.dy)); }).slice(0, 10);
    ctx.font = 'bold 9.5px sans-serif'; var placed = [];
    both.forEach(function(p){ var lb = p.g || p.n, w = ctx.measureText(lb).width, x = X(p.dx), y = Y(p.dy), lx = p.dx > 0 ? x - w - 5 : x + 5, ly = y - 4, k = 0;
      function hit(){ return placed.some(function(b){ return lx < b.x + b.w && lx + w > b.x && ly - 9 < b.y && ly > b.y - 9; }); }
      while(hit() && k < 6){ ly += p.dy > 0 ? 10 : -10; k++; } placed.push({x: lx, y: ly, w: w});
      ctx.fillStyle = ink(FC_CLS[p.cls].c); ctx.textAlign = 'left'; ctx.fillText(lb, lx, ly); });
    // comptes des quadrants (DEP dans les deux)
    ctx.font = 'bold 11px sans-serif'; ctx.fillStyle = FC_CLS.same.c; ctx.textAlign = 'right'; ctx.fillText('↑↑ ' + q.pp, pad.l + S - 6, pad.t + 14);
    ctx.textAlign = 'left'; ctx.fillText('↓↓ ' + q.mm, pad.l + 6, pad.t + S - 8);
    ctx.fillStyle = FC_CLS.opp.c; ctx.fillText('↓↑ ' + q.mp, pad.l + 6, pad.t + 14); ctx.textAlign = 'right'; ctx.fillText('↑↓ ' + q.pm, pad.l + S - 6, pad.t + S - 8);
    ctx.fillStyle = P.tx2; ctx.font = '11px sans-serif'; ctx.textAlign = 'center';
    ctx.fillText('log₂FC  X: ' + clab(F.cx, F.ix < 0), pad.l + S / 2, H - 10);
    ctx.save(); ctx.translate(13, pad.t + S / 2); ctx.rotate(-Math.PI / 2); ctx.fillText('log₂FC  Y: ' + clab(F.cy, F.iy < 0), 0, 0); ctx.restore();
    cvs._pts = pts; cvs._X = X; cvs._Y = Y;
    cvs.onmousemove = function(e){ var b = cvs.getBoundingClientRect(), mx = e.clientX - b.left, my = e.clientY - b.top, best = null, bd = 49;
      pts.forEach(function(p){ var dx = X(p.dx) - mx, dy = Y(p.dy) - my, d = dx * dx + dy * dy; if(d < bd){ bd = d; best = p; } });
      if(!best){ hideTip(); cvs.style.cursor = 'default'; return; } cvs.style.cursor = 'pointer';
      showTip(e, '<div class="tg">' + esc(best.g || best.n) + '</div><div class="tl">' + esc(best.n) + '</div>' + (best.desc ? '<div class="tl">' + esc(best.desc) + '</div>' : '')
        + '<div class="tl">X: log2FC ' + fmt(best.dx) + ' · p ' + fp(best.px) + ' · p.adj ' + fp(best.qx) + '</div>'
        + '<div class="tl">Y: log2FC ' + fmt(best.dy) + ' · p ' + fp(best.py) + ' · p.adj ' + fp(best.qy) + '</div>'
        + '<div class="tl" style="color:' + FC_CLS[best.cls].c + ';">' + FC_CLS[best.cls].t + '</div>'); };
    cvs.onmouseleave = hideTip;
    cvs.onclick = function(e){ var b = cvs.getBoundingClientRect(), mx = e.clientX - b.left, my = e.clientY - b.top, best = null, bd = 49;
      pts.forEach(function(p){ var dx = X(p.dx) - mx, dy = Y(p.dy) - my, d = dx * dx + dy * dy; if(d < bd){ bd = d; best = p; } });
      if(best && typeof _plFind === 'function') _plFind(best.g || best.n); };
    var h = '<div style="font-weight:600;color:var(--tx);margin-bottom:4px;">' + F.pts.length + ' proteins quantified in both</div>';
    ['same', 'opp', 'x', 'y', 'ns'].forEach(function(k){ h += '<div><span style="display:inline-block;width:10px;height:10px;border-radius:50%;background:' + FC_CLS[k].c
      + ';margin-right:6px;vertical-align:-1px;"></span>' + FC_CLS[k].t + ' <b>' + cnt[k] + '</b></div>'; });
    var sh = cnt.same + cnt.opp, uni = sh + cnt.x + cnt.y;
    h += '<div style="margin-top:10px;">Shared DEP: <b>' + sh + '</b> of ' + uni + ' (' + (uni ? (100 * sh / uni).toFixed(0) : 0) + ' %), of which '
      + cnt.opp + ' in opposite directions.</div>';
    function pc(c){ return c ? '<b>' + (100 * c.f).toFixed(0) + ' %</b> (n = ' + c.n + ')' : '—'; }
    h += '<div style="margin-top:6px;">Same sign in Y among DEP in X: ' + pc(cX) + '</div><div>Same sign in X among DEP in Y: ' + pc(cY) + '</div>'
      + '<div style="color:var(--tx3);font-size:10.5px;">50 % = unrelated responses, 100 % = same direction even when not significant.</div>';
    h += '<div style="margin-top:6px;">Pearson r, all proteins: <b>' + fmt(rAll) + '</b></div>';
    h += shared.length >= 5
      ? '<div>Pearson r, shared DEP: <b>' + fmt(rSh) + '</b></div><div>Major-axis slope, shared DEP: <b>' + fmt(slope) + '</b>'
        + (slope != null ? (Math.abs(slope) < 0.8 ? ' — weaker response in Y' : Math.abs(slope) > 1.25 ? ' — stronger response in Y' : ' — similar amplitude') : '') + '</div>'
      : '<div style="color:var(--tx3);">Slope: needs at least 5 shared DEP (' + shared.length + ').</div>';
    side.innerHTML = h;
    info.textContent = 'Rule: ' + (R.text || '') + '. X = ' + clab(F.cx, F.ix < 0) + ', Y = ' + clab(F.cy, F.iy < 0) + (showAll ? '' : ' — proteins that are DEP in neither are hidden.');
  };
  window.exportFC = function(){
    var F = fcLast || fcData(), R = rule();
    var rows = F.pts.map(function(p){ return {'Protein': p.n, 'Gene': p.g, 'Description': p.desc, 'log2FC X': p.dx, 'p X': p.px, 'p.adj X': p.qx,
      'log2FC Y': p.dy, 'p Y': p.py, 'p.adj Y': p.qy, 'Class': FC_CLS[p.cls].t}; }).sort(function(a, b){ return Math.abs(b['log2FC X']) + Math.abs(b['log2FC Y']) - Math.abs(a['log2FC X']) - Math.abs(a['log2FC Y']); });
    var infoS = [{'X': clab(F.cx, F.ix < 0), 'Y': clab(F.cy, F.iy < 0), 'Rule': R.text || '', 'Inverted X': F.ix < 0 ? 'yes' : 'no', 'Inverted Y': F.iy < 0 ? 'yes' : 'no'}];
    xls(makeWb([{name: 'FC vs FC', data: rows}, {name: 'Info', data: infoS}]), 'proteogen_FCvsFC_' + (F.cx + '__' + F.cy).slice(0, 60) + '.xlsx');
  };

  /* ── 6. Export iPath3 (page Volcano) ── */
  window.exportIPath = function(){
    var c = (typeof activeContrast !== 'undefined' && activeContrast) || CONTRASTS[0], inv = (typeof invertActive !== 'undefined' && invertActive);
    var I = (typeof IPATH_IDS !== 'undefined' && IPATH_IDS) ? IPATH_IDS.ids || {} : {}, R = rule(), lines = [], seen = {};
    var rows = fullRows(c).filter(sig), mx = 0;
    rows.forEach(function(p){ mx = Math.max(mx, Math.abs(p.d)); }); mx = Math.max(mx, (R.lfc || 0) + 0.5);
    function hex(v){ return ('0' + Math.round(v).toString(16)).slice(-2); }
    rows.forEach(function(p){ var d = inv ? -p.d : p.d, id = I[p.name] || p.name; if(!id || seen[id]) return; seen[id] = 1;
      var f = Math.min(1, Math.max(0, (Math.abs(d) - (R.lfc || 0)) / ((mx - (R.lfc || 0)) || 1))), k = 0.35 + 0.65 * f;
      var col = d > 0 ? '#' + hex(255 - 40 * k) + hex(200 - 170 * k) + hex(200 - 170 * k) : '#' + hex(200 - 170 * k) + hex(200 - 110 * k) + hex(255 - 40 * k);
      lines.push(id + ' ' + col + ' W' + Math.round(8 + 12 * f)); });
    if(!lines.length){ var bt = document.getElementById('btnIPath'); if(bt){ var t0 = bt.textContent; bt.textContent = 'no DEP in ' + clab(c, inv);
      setTimeout(function(){ bt.textContent = t0; }, 2500); } return; }
    var blob = new Blob([lines.join('\n') + '\n'], {type: 'text/plain'}), a = document.createElement('a');
    var p = String(c).split('_vs_'), name = inv && p.length === 2 ? p[1] + '_vs_' + p[0] : c;
    a.download = 'proteogen_iPath3_' + String(name).slice(0, 60) + '.txt'; a.href = URL.createObjectURL(blob); a.click();
    setTimeout(function(){ URL.revokeObjectURL(a.href); }, 2000);
  };

  /* ── navigation : page FC vs FC ; figures QC à l'ouverture de l'onglet ── */
  var _prev = window.showPage;
  window.showPage = function(id){
    if(id === 'fcpage'){
      document.querySelectorAll('.page').forEach(function(p){ p.classList.remove('active'); });
      document.getElementById('fcpage').classList.add('active');
      document.querySelectorAll('nav a').forEach(function(a){ a.classList.toggle('active', (a.getAttribute('onclick') || '').indexOf("'fcpage'") >= 0); });
      initFC();
    } else if(typeof _prev === 'function'){ _prev(id); }
    if(id === 'qcpage') requestAnimationFrame(function(){
      try{ drawRaincloud(); }catch(e){ console.error('[QC] drawRaincloud :', e); }
      try{ drawMissingPatterns(); }catch(e){ console.error('[QC] drawMissingPatterns :', e); } });
  };
})();
</script>"""


def patch_figures_2026_11(html, data):
    """Figures exploratoires du 09/11/2026 (FIG2611_JS) : panneaux, données, script.
    À appeler en dernier (après patch_gsea_page) : le script enveloppe showPage et
    drawPCALoad. Chaque ancre manquante est signalée, le reste s'applique."""
    done, miss = [], []

    def _ins(anchor, new, label, before=False):
        nonlocal html
        if anchor in html:
            html = html.replace(anchor, (new + anchor) if before else (anchor + new), 1)
            done.append(label)
        else:
            miss.append(label)
    # QC : raincloud + motifs de manquants, sous la rangée distribution / valeurs manquantes
    _ins('<canvas id="missingCanvas" style="display:block;width:100%;"></canvas>\n  </div>\n</div>',
         FIG2611_QC_HTML, 'raincloud + missing patterns')
    # GSEA : ridge plot sous le graphique des NES
    _ins('<div id="gseaNesMsg" style="display:none;color:var(--tx2);font-size:12px;padding:18px 4px;"></div>\n  </div>',
         FIG2611_RIDGE_HTML, 'GSEA ridges')
    # PCA : case « biplot arrows » dans l'en-tête du score / loading plot
    _ins('<span style="font-size:10px;color:var(--tx2);" id="pcaLoadInfo"></span>',
         '<label style="font-size:10.5px;color:var(--tx2);cursor:pointer;display:inline-flex;align-items:center;gap:4px;">'
         '<input type="checkbox" id="pcaBiplot" onchange="drawPCALoad()"> biplot arrows</label>',
         'biplot', before=True)
    # Volcano : export iPath3 du contraste affiché
    _ins('<button class="exp-btn" onclick="exportVolcAll()">📋 All proteins</button>',
         '\n    <button class="exp-btn" id="btnIPath" onclick="exportIPath()" title="DEP of the contrast shown, '
         'one line per protein: identifier #colour W width (red = up, blue = down, darker and wider = larger '
         '|log2FC|). Identifier = reference ortholog when Deimos mapped one, else the first accession. Paste '
         'into iPath3 (pathways.embl.de) to colour the global metabolic map.">🗺 iPath3 map</button>',
         'iPath3')
    # Page FC vs FC : lien après Volcano, page avant la heatmap
    _ins('<a onclick="showPage(\'volcano\')">Volcano</a>',
         '\n  <a onclick="showPage(\'fcpage\')">FC vs FC</a>', 'FC vs FC link')
    _ins('<div id="heatmap" class="page">', FIG2611_FC_HTML, 'FC vs FC page', before=True)
    # Données + script, après ceux de la page GSEA
    payload = {'RAIN_DATA': data.get('raincloud'), 'MVP_DATA': data.get('mv_patterns'),
               'IPATH_IDS': data.get('ipath_ids')}
    inner = ''.join('const %s=%s;\n' % (k, json.dumps(v, ensure_ascii=False, separators=(',', ':')))
                    for k, v in payload.items()).replace('</', '<\\/')
    block = '<script>\n' + inner + '</script>\n' + FIG2611_JS
    marker = '<!--PROTEOGEN_BODY_END-->'
    html = html.replace(marker, block + marker, 1) if marker in html else html.replace('</body>', block + '</body>', 1)
    print("  patch_figures_2026_11 : " + ', '.join(done)
          + (" ; [warn] ancre introuvable : " + ', '.join(miss) if miss else '') + '.')
    return html


def main():
    ap = argparse.ArgumentParser(description="Génère le dashboard protéomique HTML depuis les XLSX des scripts R.")
    ap.add_argument('--uploads', default='/Data/Dashboard/upload', help="Dossier d'auto-détection des XLSX")
    ap.add_argument('--stats', help="Chemin rapportstatistique.xlsx (obligatoire si pas d'auto-détection)")
    ap.add_argument('--go', help="Chemin rapportenrichissementGO.xlsx (optionnel)")
    ap.add_argument('--wgcna', help="Chemin WGCNA_Emotional.xlsx (optionnel)")
    ap.add_argument('--umap',  help="Chemin umap.xlsx avec sheet UMAP_Output (optionnel)")
    ap.add_argument('--template', default=os.path.join(os.path.dirname(os.path.abspath(__file__)), 'dashboard_template.html'))
    ap.add_argument('--out', default='/Data/Dashboard/outputs/proteogen_dashboard.html')
    ap.add_argument('--params-json', dest='params_json', default=None,
                    help="JSON des seuils choisis dans le pipeline (optionnel)")
    args = ap.parse_args()

    # Lecture des seuils choisis (si fournis par le pipeline)
    chosen_params = None
    if getattr(args, 'params_json', None) and os.path.isfile(args.params_json):
        try:
            with open(args.params_json, encoding='utf-8') as _pf:
                chosen_params = json.load(_pf)
        except Exception:
            chosen_params = None
    # Les seuils du pipeline définissent le statut DEP embarqué (volcano comparatif,
    # résumés) : mêmes protéines significatives que l'Excel et les volcanos PNG.
    global P_THRESH, LFC_THRESH, SIG_SUFFIX, N_ITER_ROB, SAMPLE_LABELS, _GO_MANIFEST, _GSEA_MANIFEST
    if chosen_params:
        try:
            P_THRESH = float(chosen_params.get("volcano_p_thresh", P_THRESH))
            LFC_THRESH = float(chosen_params.get("volcano_lfc_min", LFC_THRESH))
            SIG_SUFFIX = '_p.adj' if chosen_params.get("volcano_use_padj") else '_p.val'
            N_ITER_ROB = int(chosen_params.get("n_iter_robustness", 0) or 0)
            SAMPLE_LABELS = dict(chosen_params.get("sample_labels") or {})
        except (TypeError, ValueError):
            pass

    # Résolution des entrées
    stats = args.stats
    go    = args.go
    wgcna = args.wgcna
    umap  = args.umap
    if not stats:
        det   = detect_files(args.uploads)
        stats = stats or det['stats']
        go    = go    or det['go']
        wgcna = wgcna or det['wgcna']
        umap  = umap  or det['umap']

    if not stats or not os.path.isfile(stats):
        sys.exit("ERREUR : fichier statistique (rapportstatistique.xlsx) introuvable. "
                 "Utilisez --stats ou placez-le dans --uploads.")

    print("Fichiers :")
    print("  stats :", stats)
    print("  GO    :", go    or "(absent — module GO désactivé)")
    print("  WGCNA :", wgcna or "(absent — module WGCNA désactivé)")
    print("  UMAP  :", umap  or "(absent — module UMAP désactivé)")

    # Validation des fichiers d'entrée
    _warns, _errs = validate_inputs(stats, go, wgcna, umap)
    for w in _warns:
        print(f"  [WARN]   {w}")
    for e in _errs:
        print(f"  [ERREUR] {e}")
    if _errs:
        sys.exit(f"ERREUR : {len(_errs)} problème(s) bloquant(s) — corrigez les fichiers avant de relancer.")

    # 1. Lecture des stats
    df_comp, df_z, df_anova, df_inter, contrasts, sample_cols = read_stats(stats)
    # GO : appariement onglet -> contraste par le _manifest de Deimos (classeur GO ou stats)
    _GO_MANIFEST = read_manifest_go(go) if go else {}
    if not _GO_MANIFEST:
        _GO_MANIFEST = read_manifest_go(stats)
    # Matrice des tests (moyennes des scatter / MA, repli de la PCA)
    imp = read_analysis_matrix(stats)
    conditions, cond_map = build_conditions(sample_cols)
    cond_map_inv = {col: cond for cond, cols in cond_map.items() for col in cols}
    print("  -> %d contrastes, %d échantillons, %d conditions, %d protéines"
          % (len(contrasts), len(sample_cols), len(conditions), len(df_comp)))

    # 2. Construction des données (lecture pure pour les stats)
    data = {
        'contrasts': contrasts,
        'sample_cols': sample_cols,
        'conditions': conditions,
        'cond_map': cond_map,
        'volcano': build_volcano(df_comp, contrasts),
        'stats': build_stats(df_comp, df_anova, contrasts),
        'heatmap': build_heatmap(df_z, df_anova, sample_cols),
        'top20_pi': build_top20_pi(df_comp, contrasts),
    }
    inter_rows, upset = build_intersections(df_inter, contrasts)
    data['intersections'] = inter_rows
    data['upset'] = upset
    # Projections de visualisation (dérivées des intensités, pas de recalcul de stats)
    data['pca'] = build_pca(df_comp, sample_cols, cond_map_inv, stats_path=stats, imp=imp)
    data['proteome_data'] = build_proteome_data(df_comp, contrasts, cond_map, imp=imp)
    # Toutes les protéines (comptes, tableau DEP, recherche, exports) et règle de Deimos
    data['full_de'] = build_full_de(df_comp, contrasts)
    data['scatter_r'] = build_scatter_r(df_comp, contrasts, cond_map, imp=imp)
    _ptxt = 'p.adj' if SIG_SUFFIX == '_p.adj' else 'p.value'
    data['dep_rule'] = {'ptype': 'padj' if SIG_SUFFIX == '_p.adj' else 'p', 'p': P_THRESH,
                        'lfc': LFC_THRESH, 'n_iter': N_ITER_ROB,
                        'text': f"{_ptxt} < {P_THRESH:g} & |log2FC| \u2265 {LFC_THRESH:.3g}",
                        'from_pipeline': bool(chosen_params)}
    data['volcano_bh'] = build_volcano_bh(df_comp, contrasts)
    data['pca_load'] = build_pca_loadings(stats)
    # Modules optionnels
    data['go_data'], data['chord'] = build_go(go, contrasts, df_comp)
    data['go_images'] = build_go_images(go, contrasts)
    data['go_bubble']  = build_go_bubble(go, contrasts)
    data['go_heatmap']  = build_go_heatmap(go, contrasts)
    data['go_network']  = build_go_network(go, contrasts)
    # GSEA (onglets GSEA_* du classeur de résultats, appariés par le _manifest)
    _GSEA_MANIFEST = read_manifest_go(stats, 'gsea_sheet')
    data['gsea'] = build_gsea(stats, contrasts, df_comp)
    data['wgcna_rows'], data['wgcna_top5'], data['wgcna_mods'] = build_wgcna(wgcna)
    data['wgcna_hub_map'] = build_wgcna_hub_map(wgcna)
    data['module_trait'] = build_module_trait(wgcna, df_comp, sample_cols, cond_map_inv)
    data['wgcna_net'] = build_wgcna_network(wgcna)
    # QC figures
    data['umap']        = build_umap(umap)
    data['violin']      = build_violin(df_comp, sample_cols, cond_map_inv)
    data['missing']     = build_missing_values(stats, sample_cols, cond_map_inv)
    # Nouvelles figures analytiques
    # Nouvelles figures analytiques (NS_REP_MAX=150 → allégé vs 400)
    data['rep_scatter'] = build_replicate_scatter(df_comp, cond_map_inv)
    # Index de recherche : toutes les protéines, pour que la recherche du
    # volcano trouve aussi les non significatifs sous-échantillonnés.
    data['volc_index'] = build_volcano_index(df_comp, contrasts)
    data['ranked']  = build_ranked_abundance(df_comp, sample_cols)
    data['cv_plot'] = build_cv_plot(df_comp, sample_cols, cond_map_inv)
    data['qc_report'] = build_qc_report(stats, df_comp, sample_cols, cond_map_inv)
    # Figures exploratoires (09/11/2026) : raincloud, motifs de manquants, ids iPath3
    data['raincloud'] = build_raincloud(df_comp, imp, sample_cols, cond_map_inv)
    data['mv_patterns'] = build_missing_patterns(stats, sample_cols, cond_map_inv)
    data['ipath_ids'] = build_ipath_ids(stats, df_comp)
    data['about']   = build_about(stats, go, wgcna, umap,
                          contrasts, sample_cols, conditions,
                          len(df_comp), P_THRESH, LFC_THRESH, df_comp,
                          chosen_params=chosen_params)

    print("  -> proteome:%d contrastes | heatmap:%d prot | GO:%d | chord:%d | images:%d | wgcna:%d prot"
          % (len(data['proteome_data']), len(data['heatmap']), len(data['go_data']),
             len(data['chord']), len(data['go_images']), len(data['wgcna_rows'])))

    # 3. Injection dans le template
    template_html = open(args.template, encoding='utf-8').read()
    # Marquer le vrai </body> avec un token unique AVANT d'embarquer les libs
    # (xlsx.js contient var Wm="</body></html>" qui pollue les rfind ultérieurs)
    BODY_MARKER = '<!--PROTEOGEN_BODY_END-->'
    template_html = template_html.replace('</body>', BODY_MARKER + '</body>', 1)
    # Embarquer Chart.js et xlsx en mode offline
    script_dir = os.path.dirname(os.path.abspath(__file__))
    template_html = embed_libs(template_html, script_dir)
    html = inject(template_html, data)

    # 3b. Patch JS heatmap (palette Blue-White-Red, couleurs conditions, légende Z-score)
    html = patch_heatmap_js(html)
    # 3c. Injection des figures QC (violin plot + missing values + MA plot + scatter réplicats)
    html = patch_qc_figures(html)
    # 3d. UpSet interactif (clic barre → tableau protéines filtré)
    html = patch_upset_js(html)
    # 3e. UMAP interactif (scatter + ellipses de confiance + tooltip)
    html = patch_umap_js(html)
    # 3f. WGCNA network (graphe étoile hub-centric)
    html = patch_wgcna_network_js(html)
    # 3f. GO bubble plot + table (JS + HTML)
    html = patch_go_bubble_js(html)
    html = patch_gopage_html(html)
    # 3g. Ranked abundance + CV plot + À propos (JS)
    html = patch_ranked_cv_about_js(html)
    # 3h. Injection HTML de l'onglet QC (canvas + sélecteurs + script d'init)
    html = patch_qc_tab_html(html)
    # 3i. Patches post-monkey-patch (nécessitent que showPage soit déjà patché)
    html = patch_module_trait_js(html)
    html = patch_volcano_comp_js(html)
    html = patch_pca_loadings(html)
    html = patch_go_network_js(html)
    html = patch_go_heatmap_js(html)
    # 3j. Corrections de l'audit du 06/11/2026 (règle de Deimos, toutes protéines,
    #     gènes, intersections, crans des curseurs...) — en dernier : elles priment
    html = patch_audit_2026_11(html)
    # 3k. Page GSEA (07/11/2026) : NES, table, leading edge, vue inter-contrastes, exports
    html = patch_gsea_page(html)
    # 3l. Figures exploratoires (09/11/2026) : raincloud, motifs de manquants, ridge plot
    #     GSEA, flèches de biplot, page FC vs FC, export iPath3 — en dernier
    html = patch_figures_2026_11(html, data)

    # 4. Vérifications avant livraison (checklist du skill)
    assert 'const PROTEOME_DATA=' in html
    assert 'const VOLCANO=PROTEOME_DATA' in html
    assert '"padj":' in html or len(contrasts) <= 1
    assert '"pi":' in html or len(contrasts) == 0
    assert 'TOP20_PI=' in html
    assert 'drawHeatmap' in html
    assert 'renderUpsetDetail' in html
    assert 'UMAP_DATA=' in html
    assert 'QC_REPORT=' in html
    size_kb = len(html.encode('utf-8')) / 1024
    print("Taille HTML : %.0f KB" % size_kb)

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    open(args.out, 'w', encoding='utf-8').write(html)
    print("OK ->", args.out)
    return args.out


if __name__ == '__main__':
    main()
