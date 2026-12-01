# ==============================================================================
# config.py — Gestion de la configuration YAML réutilisable
# Deimos — DIA Expression Integrated Multi-Omics Suite
# ==============================================================================
# Usage CLI :
#   python deimos.py                        → questions interactives
#   python deimos.py --config mon_projet.yaml  → chargement direct
#   python deimos.py --save-config          → questions + sauvegarde
#
# Après chaque run, last_config.yaml est toujours écrit dans out_dir.
# ==============================================================================

import os
import re
import sys
import json
import argparse
from datetime import datetime
from typing import Optional

# PyYAML optionnel → fallback JSON transparent
try:
    import yaml
    _YAML_OK = True
except ImportError:
    _YAML_OK = False


# ── Clés obligatoires et leurs valeurs par défaut ──────────────────────────────
_DEFAULTS = {
    # Volcanos / Robustness
    "volcano_use_padj":    False,
    "volcano_p_thresh":    0.05,
    "volcano_ratio_min":   1.5,
    # Axe Y des volcanos : "pvalue" = -log10(p brute) (défaut, comme limma ; si le seuil
    # porte sur la p.adj, la ligne est placée à la p brute équivalente) | "padj" =
    # -log10 de la statistique du seuil (comportement antérieur)
    "volcano_y_axis":      "pvalue",
    # Étiquettes des volcanos : "name" = identifiant (1re accession du Protein.Group,
    # défaut) | "gene" = 1er symbole de Genes (identifiant si Genes est vide)
    "volcano_label":       "name",
    # Loading plot de la PCA : nombre de protéines motrices annotées, réparties entre
    # PC1+, PC1-, PC2+, PC2- (0 = aucune annotation)
    "pca_n_drivers":       20,
    # ANOVA / Heatmap
    "anova_use_padj":      False,
    "anova_p_thresh":      0.05,
    # Heatmap clusters
    "n_heatmap_clusters":  3,
    # Robustness
    "n_iter_robustness":   0,
    # Correction FDR
    "fdr_global":          False,
    # Contrastes : "__auto__" = tous (question au-delà de 30) | "all" |
    # liste de motifs "A_vs_B", {x} = même valeur des deux côtés, * = libre
    # ex: ["Live_{s}_vs_Heat_killed_{s}"]
    "contrasts":           "__auto__",
    # Imputation
    "impute_method":       "auto",   # auto (diagnostic) | qrilc | mixed | mixed_legacy
    "seed":                42,      # graine du tirage d'imputation (reproductibilité)
    # Modules optionnels
    "go_organism":         None,    # None = désactivé
    "go_backend":          "gprofiler",  # "gprofiler" | "string" (bactéries, non-modèles)
    "go_species_taxid":    None,    # si go_backend == "string" : "auto" (détection depuis les accessions) ou taxid de SOUCHE (ex: 511145)
    "string_caller_identity": "Proteogen",  # identifiant appelant STRING (pas de donnée perso)
    "go_string_mode":       None,          # résolution des identifiants STRING ; None = automatique
    # Univers de l'ORA (gProfiler, STRING, clusters) : "quantified" = protéines
    # testées (défaut) | "genome" = génome annoté entier (comportement antérieur)
    "enrichment_background": "quantified",
    "string_background":   None,         # None = suit enrichment_background ; "genome" | "quantified" force STRING
    "string_reference_taxid": None,  # mode orthologie : organisme STRING cible (défaut : espèce parente via UniProt)
    "string_reference_fasta": None,  # protéome STRING local (sinon dossier des données, puis téléchargement)
    "string_categories":   None,    # None = GO:BP/MF/CC + KEGG + Reactome ; ex: [Process, KEGG, Keyword, Pfam]
    "perseverance_annotation_path": None,  # TSV Perseverance (protein_id, GO, KEGG, Pfam) -> ORA local, independant de go_organism
    "perseverance_threads": None,          # threads DIAMOND (RBH) ; None = tous les cœurs - 1
    # Dossier où chercher les FASTA de Perseverance ; None = dossier des données.
    "perseverance_fasta_dir": None,
    "perseverance_go_terms_path": None,    # TSV GO, name, namespace (annotation_import.py --terms-out) -> termes nommés, BP/CC/MF
    "control_condition":   "__auto__",  # "__auto__"=detection par synonymes, str=explicite, False=desactive
    "control_synonyms":    None,     # None = liste par defaut (ctl, ctrl, control, wt, mock...)
    "run_perseverance":    "__auto__",  # "__auto__"=demande, True/False=explicite
    "perseverance_reference_organism": None,  # code gProfiler de l'espece de reference (ex: "athaliana")
    "perseverance_fasta_a": None,    # chemin FASTA explicite (sinon auto-scan du dossier de tsv_path)
    "perseverance_fasta_b": None,
    "perseverance_min_identity": 25.0,
    "perseverance_min_coverage": 50.0,
    "export_matrices":     True,     # matrices/ : log2 NA, imputée, DPC (Mfuzz, MOFA+...)
    "run_gsea":            False,    # GSEA rank-based (optionnel, complément ORA)
    "gsea_organism":       "human",  # jeux de gènes : human (Enrichr) | mouse (MSigDB souris)
                                     # | athaliana ou gprofiler:<code> (GMT g:Profiler)
    "gsea_gene_sets":      None,     # None = défaut de l'organisme ; liste de .gmt locaux,
                                     # "msigdb:<collection>" ou noms Enrichr
    "gsea_msigdb_version": None,     # None = 2025.1.Hs / 2025.1.Mm
    "gsea_rank_p":         "pvalue", # classement sur la p brute | volcano (ancien : p du volcano)
    "gsea_fdr":            0.25,
    "gsea_permutations":   1000,
    "gsea_go_obo":         None,     # go-basic.obo : sépare le GO g:Profiler en BP / MF / CC
    "gsea_cache_dir":      None,     # None = ~/.deimos_cache/gsea (GMT g:Profiler, 30 jours)
    "qc_only":             False,   # True = données brutes + M&M + figures QC seulement (auto si aucun réplicat)
    "make_wgcna":          False,
    "make_dashboard":      True,
    # Statistique principale : "dpc" = sans imputation (méthode limpa, précurseurs,
    # repli automatique sur l'imputation sans pr_matrix exploitable) | "imputation"
    "primary_statistic":   "dpc",
    # Sensibilité aux valeurs manquantes (comparaison DPC / imputation, détection)
    "dpc_sensitivity":     True,    # analyse différentielle sans imputation (DPC)
    "differential_detection": True, # protéines on/off : test de détection (DPC)
    "dpc_level":           "auto",  # auto (précurseurs si pr_matrix, sinon protéines) | precursor | protein
    # Pathfinder (synthèse multi-contrastes en fin de run, processus séparé)
    "make_pathfinder":     False,   # True = lancer Pathfinder après l'Excel et le dashboard
    "pathfinder_path":     None,    # clone Pathfinder ; None = $PATHFINDER_HOME puis ../Pathfinder
    "pathfinder_publications": False,  # True = axe Publications (STRING PMID, réseau)
    "pathfinder_options":  {},      # ex: {pthr: 0.05, jaccard: 0.5, no_umap: true, k: 6, groups_from: auto}
    "pathfinder_timeout":  1800,    # secondes
    "pathfinder_report_at_root": True,  # rapport à la racine de out_dir ;
                                   # les autres sorties restent dans pathfinder/
    # InSight (lecture biologique : figures + page récit, après Pathfinder, processus séparé)
    "make_insight":        False,   # True = lancer InSight en toute fin de run
    "insight_path":        None,    # clone InSight ; None = $INSIGHT_HOME puis ../InSight
    "insight_options":     {},      # ex: {k: 6, max_volcanos: 4, categorical: false, title: "..."}
    "insight_timeout":     900,     # secondes
    "use_deqms":           False,
    "deqms_min_r2":        0.10,   # R2 min variance~comptage (sous-ensemble count>1)
    "deqms_max_pseudocount_pct": 50.0,  # % max de proteines a count<=1 tolere
    "deqms_force":         False,  # bypass le diagnostic, force DEqMS meme si defavorable
    "batch_column":        None,   # colonne ExperimentalDesign.csv a controler comme covariable
    # Qualité des échantillons de plasma / sérum (panels de Geyer et al. 2019) :
    # indices hémolyse / plaquettes / coagulation par échantillon + drapeaux sur
    # les DEP (feuilles Plasma_QC, Plasma_QC_DEP). À réserver au plasma et au
    # sérum : sur un lysat, GAPDH ou ACTB ne signalent aucune contamination.
    "plasma_qc":           "__auto__",  # "__auto__" = question si les données ont la signature d'un plasma
    "plasma_qc_panels":    None,   # TSV/CSV gene + panel (erythrocyte|platelet|coagulation) ; None = Geyer 2019
    # Chemins (peuvent être surchargés)
    # Dossier du projet : racine des chemins RELATIFS ci-dessous. Permet de
    # garder les entrees d'un projet chez lui et d'y ecrire ses sorties, au
    # lieu de tout empiler dans le dossier de Deimos. None = comportement
    # historique, les chemins relatifs partent du repertoire courant.
    "project_dir":         None,
    "tsv_path":            "report.pg_matrix.tsv",
    "design_path":         "ExperimentalDesign.csv",
    "pr_path":             "report.pr_matrix.tsv",
    # Genes vide (en-têtes FASTA non-UniProt) -> noms de gènes lus dans le FASTA de
    # recherche. "__auto__" = seulement si plus de la moitié des protéines n'ont pas
    # de nom ; un chemin force ce FASTA ; false désactive. Seules les cellules vides
    # sont remplies, et aucun fichier n'est écrit.
    "annotation_fasta":    "__auto__",
    # Plusieurs organismes dans Protein.Names : analyse complète et séparée par
    # organisme. None = question au run (interactif) ; true/false décide sans
    # question — indispensable en --config, où une question lève EOFError.
    "species_split":       None,
    # Nom du dashboard HTML dans out_dir. Un chemin est réduit à son nom de
    # fichier ; .html est ajouté s'il manque. Nom d'avant le 12/11/2026 :
    # "proteogen_dashboard.html", à remettre ici pour le retrouver.
    "dashboard_filename":  "Proteomic_dashboard.html",
    # Sous-dossier de out_dir où sont écrits les volcanos (individuels + facet).
    # "" ou false = à la racine de out_dir, comportement d'avant le 12/11/2026.
    "volcano_subdir":      "Volcanos",
    # ANOVA par strate, EN PLUS de l'ANOVA globale. Une regex sur les noms de
    # conditions ("^(T\\d+)_" -> une ANOVA par temps), ou un mapping
    # {étiquette: [conditions]}, ou false. Le BH est propre à chaque strate.
    "anova_strata":        False,
    "out_dir":             "proteomics_output",
}

# Clés dérivées calculées automatiquement (non stockées dans le YAML)
# Clés que le code CALCULE pendant un run et range dans `params` pour les relire
# plus loin. Elles ne viennent pas de l'utilisateur et ne sont pas réécrites dans
# last_config.yaml. Toute clé lue depuis `params` doit figurer ici ou dans
# _DEFAULTS — c'est ce qu'exige test_config_keys_are_declared, et c'est ce qui
# manquait à `species_split`, silencieusement effacée du last_config.yaml alors
# que l'utilisateur l'avait renseignée.
_COMPUTED = {
    "volcano_lfc_min",            # dérivée de volcano_ratio_min
    "_deqms", "_primary", "_sensitivity_methods", "_plasma_qc_methods",
    "_local_annotation", "_dpc_primary_fallback", "_reading_in_pathfinder",
    "go_species_name", "go_string_strain",
    "id_mapping", "id_mapping_summary",
    "impute_method_reason", "qc_only_reason",
}


# ── Helpers de sérialisation ────────────────────────────────────────────────────

def _dumps(obj: dict) -> str:
    """Sérialise en YAML si disponible, sinon JSON indenté."""
    if _YAML_OK:
        return yaml.dump(obj, allow_unicode=True, sort_keys=False,
                         default_flow_style=False)
    return json.dumps(obj, ensure_ascii=False, indent=2)


def _loads(text: str) -> dict:
    """Désérialise YAML ou JSON (auto-détection)."""
    stripped = text.lstrip()
    if stripped.startswith("{") or stripped.startswith("["):
        return json.loads(text)
    if _YAML_OK:
        return yaml.safe_load(text)
    # Pas de yaml installé et pas du JSON → erreur claire
    raise RuntimeError(
        "PyYAML non installé et le fichier ne semble pas être du JSON.\n"
        "  → pip install pyyaml"
    )


# ── Résolution des clés dérivées ────────────────────────────────────────────────

# Clés dont un chemin RELATIF est résolu dans project_dir. Ce sont les entrées
# et les sorties propres à UN projet. En sont délibérément exclus :
#   pathfinder_path, insight_path   des clones d'outils, partagés entre projets
#   gsea_cache_dir                  un cache partagé (~/.deimos_cache par défaut)
# Les y rattacher obligerait à dupliquer un clone de Pathfinder par projet.
PROJECT_PATH_KEYS = (
    "tsv_path", "design_path", "pr_path",
    "annotation_fasta", "string_reference_fasta",
    "perseverance_annotation_path", "perseverance_go_terms_path",
    "perseverance_fasta_a", "perseverance_fasta_b",
    "gsea_go_obo", "plasma_qc_panels", "perseverance_fasta_dir",
    "out_dir",
)

# Clés de chemin volontairement HORS du dossier de projet, et pourquoi. Un test
# exige que toute clé de chemin de _DEFAULTS figure dans l'une des deux listes :
# une clé ajoutée plus tard et oubliée ici resterait relative au répertoire
# courant alors que tout le reste du projet aurait déménagé — une erreur muette.
SHARED_PATH_KEYS = (
    "project_dir",       # la racine elle-même
    "pathfinder_path",   # clone d'outil, partagé entre projets
    "insight_path",      # clone d'outil, partagé entre projets
    "gsea_cache_dir",    # cache partagé (~/.deimos_cache par défaut)
)


def apply_project_dir(params: dict) -> dict:
    """Résout les chemins relatifs du projet dans `project_dir`.

    Sans cette clé, un chemin relatif part du répertoire courant : les matrices,
    le plan et le FASTA finissent à côté de deimos.py, et `proteomics_output/`
    est écrasé au projet suivant. Avec elle :

        project_dir: D:/projets/ostrea_2026
        tsv_path:    report.pg_matrix.tsv    -> D:/projets/ostrea_2026/report.pg_matrix.tsv
        design_path: ExperimentalDesign.csv  -> D:/projets/ostrea_2026/ExperimentalDesign.csv
        out_dir:     output                  -> D:/projets/ostrea_2026/output

    Un chemin ABSOLU n'est jamais touché : une référence partagée entre projets
    (un FASTA de protéome, un go.obo) reste à sa place, hors du dossier.

    `~` et les variables d'environnement sont développés, dans project_dir comme
    dans les chemins relatifs.

    La détection automatique du FASTA et du pr_matrix suit sans rien changer :
    elle balaie le dossier de `tsv_path`, qui est désormais celui du projet.

    Le `last_config.yaml` écrit en fin de run enregistre les chemins RÉSOLUS, en
    absolu : c'est la trace de ce qui a tourné, pas un modèle à recopier. Votre
    YAML de projet, lui, reste relatif et se déplace avec le dossier.
    """
    raw = params.get("project_dir")
    # Une chaîne de blancs est une coquille de YAML, pas une demande : sans ce
    # strip() elle passait la garde et abspath("") résolvait tout sur le
    # répertoire courant, exactement ce que la clé sert à éviter.
    raw = str(raw).strip() if raw else ""      # None, False et "" se valent ici
    if not raw:
        return params

    base = os.path.abspath(os.path.expanduser(os.path.expandvars(raw)))
    params["project_dir"] = base
    if not os.path.isdir(base):
        print(f"\n  [ERROR] project_dir introuvable : {base}")
        print("  [ERROR] Toutes les entrées relatives du projet en dépendent. "
              "Créez le dossier, ou corrigez la clé project_dir.")
        sys.exit(1)

    resolus = []
    for k in PROJECT_PATH_KEYS:
        v = params.get(k)
        if not isinstance(v, str) or not v.strip() or v == "__auto__":
            continue                      # non renseigné, ou détection automatique
        v2 = os.path.expanduser(os.path.expandvars(v))
        if os.path.isabs(v2):
            continue                      # absolu : partagé, on n'y touche pas
        params[k] = os.path.normpath(os.path.join(base, v2))
        resolus.append(k)

    if resolus:
        print(f"\n[PROJECT] project_dir : {base}")
        print(f"          {len(resolus)} chemin(s) relatif(s) résolu(s) ici "
              f"({', '.join(resolus)})")
        print(f"          sorties -> {params.get('out_dir')}")
    return params


def _resolve(params: dict) -> dict:
    """Calcule les clés dérivées à partir des clés brutes."""
    import numpy as np
    params["volcano_lfc_min"] = float(np.log2(params["volcano_ratio_min"]))
    return params


# ── Validation ──────────────────────────────────────────────────────────────────

def _validate(params: dict) -> list[str]:
    """Retourne la liste des erreurs (vide = OK)."""
    errors = []
    for p_key in ("volcano_p_thresh", "anova_p_thresh"):
        v = params.get(p_key)
        if not (isinstance(v, (int, float)) and 0 < v <= 1):
            errors.append(f"  {p_key} doit être dans ]0, 1] (valeur : {v!r})")
    if params.get("volcano_ratio_min", 0) < 1:
        errors.append(f"  volcano_ratio_min doit être ≥ 1 "
                      f"(valeur : {params.get('volcano_ratio_min')!r})")
    if str(params.get("volcano_y_axis", "pvalue")).lower() not in ("pvalue", "padj"):
        errors.append(f"  volcano_y_axis doit être 'pvalue' ou 'padj' "
                      f"(valeur : {params.get('volcano_y_axis')!r})")
    if str(params.get("volcano_label", "name")).lower() not in ("name", "gene"):
        errors.append(f"  volcano_label doit être 'name' ou 'gene' "
                      f"(valeur : {params.get('volcano_label')!r})")
    try:
        if int(params.get("pca_n_drivers", 20)) < 0:
            raise ValueError
    except (TypeError, ValueError):
        errors.append(f"  pca_n_drivers doit être un entier >= 0 "
                      f"(valeur : {params.get('pca_n_drivers')!r})")
    if params.get("n_heatmap_clusters", 0) < 2:
        errors.append(f"  n_heatmap_clusters doit être ≥ 2")
    if params.get("n_iter_robustness", 0) < 0:
        errors.append(f"  n_iter_robustness doit être ≥ 0 (0 = désactivé)")
    try:
        int(params.get("seed", 42))
    except (TypeError, ValueError):
        errors.append(f"  seed doit être un entier")
    if params.get("impute_method") not in ("auto", "qrilc", "mixed", "mixed_legacy"):
        errors.append(f"  impute_method doit être 'auto', 'qrilc', 'mixed' ou 'mixed_legacy'")
    backend = params.get("go_backend", "gprofiler")
    if backend not in ("gprofiler", "string"):
        errors.append(f"  go_backend doit être 'gprofiler' ou 'string' (valeur : {backend!r})")
    _tx = params.get("go_species_taxid")
    if backend == "string" and _tx is not None and str(_tx).lower() != "auto":
        try:
            int(_tx)
        except (TypeError, ValueError):
            errors.append(f"  go_species_taxid doit être un entier (NCBI taxid) "
                          f"ou 'auto', valeur : {_tx!r}")
    _ct = params.get("contrasts", "__auto__")
    if _ct not in (None, "all", "__auto__"):
        _items = [_ct] if isinstance(_ct, str) else _ct
        if not isinstance(_items, list) or not all(
                isinstance(x, str) and x.count("_vs_") == 1 for x in _items):
            errors.append(f"  contrasts : liste de motifs 'A_vs_B' attendue "
                          f"(ou 'all'), valeur : {_ct!r}")
    if params.get("enrichment_background", "quantified") not in ("genome", "quantified"):
        errors.append(f"  enrichment_background doit être 'quantified' ou 'genome'")
    if params.get("string_background") not in (None, "genome", "quantified"):
        errors.append(f"  string_background doit être 'genome', 'quantified' ou absent")
    if str(params.get("primary_statistic", "dpc")).lower() not in ("dpc", "imputation"):
        errors.append(f"  primary_statistic doit être 'dpc' ou 'imputation' "
                      f"(valeur : {params.get('primary_statistic')!r})")
    for k in ("dpc_sensitivity", "differential_detection", "export_matrices"):
        if not isinstance(params.get(k, True), bool):
            errors.append(f"  {k} doit être true ou false (valeur : {params.get(k)!r})")
    _pqv = params.get("plasma_qc", "__auto__")
    if not (isinstance(_pqv, bool) or _pqv == "__auto__"):
        errors.append(f"  plasma_qc doit être true, false ou __auto__ (valeur : {_pqv!r})")
    _pqp = params.get("plasma_qc_panels")
    if _pqp is not None and not (isinstance(_pqp, str) and os.path.isfile(_pqp)):
        errors.append(f"  plasma_qc_panels : fichier TSV/CSV (colonnes gene, panel) introuvable "
                      f"(valeur : {_pqp!r})")
    if str(params.get("dpc_level", "auto")).lower() not in ("auto", "precursor", "protein"):
        errors.append(f"  dpc_level doit être 'auto', 'precursor' ou 'protein'")
    try:
        from gsea_enrichment import valid_gsea_organism as _vgo
    except Exception:                                                  # noqa: BLE001
        def _vgo(o):
            o = str(o).lower()
            return o in ("human", "mouse", "athaliana") or o.startswith("gprofiler:")
    if not _vgo(params.get("gsea_organism", "human")):
        errors.append(f"  gsea_organism doit être 'human', 'mouse', 'athaliana' ou "
                      f"'gprofiler:<code g:Profiler>' (valeur : {params.get('gsea_organism')!r})")
    for _k in ("gsea_go_obo", "gsea_cache_dir"):
        if params.get(_k) is not None and not isinstance(params.get(_k), str):
            errors.append(f"  {_k} : chemin attendu (valeur : {params.get(_k)!r})")
    if str(params.get("gsea_rank_p", "pvalue")).lower() not in ("pvalue", "volcano"):
        errors.append(f"  gsea_rank_p doit être 'pvalue' ou 'volcano'")
    _gs = params.get("gsea_gene_sets")
    if _gs is not None and not (isinstance(_gs, str) or (
            isinstance(_gs, list) and all(isinstance(x, str) for x in _gs))):
        errors.append(f"  gsea_gene_sets : liste de .gmt, 'msigdb:<collection>' ou "
                      f"noms Enrichr attendue (valeur : {_gs!r})")
    try:
        if not 0 < float(params.get("gsea_fdr", 0.25)) <= 1:
            raise ValueError
    except (TypeError, ValueError):
        errors.append(f"  gsea_fdr doit être dans ]0, 1]")
    try:
        if int(params.get("gsea_permutations", 1000)) < 100:
            raise ValueError
    except (TypeError, ValueError):
        errors.append(f"  gsea_permutations doit être un entier >= 100")
    from pathfinder_bridge import validate_pathfinder_params
    errors += validate_pathfinder_params(params)
    from insight_bridge import validate_insight_params
    errors += validate_insight_params(params)
    return errors


# ── Chargement depuis fichier ───────────────────────────────────────────────────

_KEY_READ_RE = re.compile(
    r"""(?:params|cfg|config|go_params|options|opts)\s*(?:\.get\(|\.setdefault\(|\[)\s*["']([A-Za-z_][A-Za-z0-9_]*)["']""")


def known_config_keys() -> set:
    """Clés que Deimos sait lire : _DEFAULTS + toute clé lue par
    params.get("k") / params["k"] dans les modules à côté de config.py. Calculé
    depuis le code, pour qu'une clé ajoutée au pipeline soit reconnue sans liste
    à tenir à jour."""
    keys = set(_DEFAULTS)
    here = os.path.dirname(os.path.abspath(__file__))
    try:
        for fn in os.listdir(here):
            if fn.endswith(".py"):
                with open(os.path.join(here, fn), encoding="utf-8", errors="replace") as fh:
                    keys.update(_KEY_READ_RE.findall(fh.read()))
    except OSError:
        pass
    return keys


def warn_unknown_keys(raw: dict, path: str = "") -> list:
    """Signale les clés du fichier de config que Deimos ne lit pas (faute de
    frappe, clé d'une autre version) : elles étaient ignorées sans un mot. N'arrête
    pas le run. Retourne la liste des clés inconnues."""
    import difflib
    known = known_config_keys()
    unknown = sorted(k for k in raw if isinstance(k, str) and not k.startswith("_")
                     and k not in known)
    if unknown:
        where = f" ({os.path.basename(str(path))})" if path else ""
        print(f"  [WARN] Clé(s) de configuration inconnue(s){where}, ignorée(s) :")
        for k in unknown:
            near = difflib.get_close_matches(k, sorted(known), n=1, cutoff=0.75)
            print(f"         - {k}" + (f"  -> vouliez-vous dire '{near[0]}' ?" if near else ""))
    return unknown


def load_config(path: str) -> dict:
    """
    Charge un fichier YAML ou JSON de configuration.
    Complète les clés manquantes avec _DEFAULTS.
    Valide et lève ValueError si incohérent.
    """
    if not os.path.exists(path):
        raise FileNotFoundError(f"Fichier de config introuvable : {path}")

    with open(path, "r", encoding="utf-8") as f:
        raw = _loads(f.read())

    if not isinstance(raw, dict):
        raise ValueError(f"Le fichier de config doit être un dictionnaire (trouvé : {type(raw).__name__})")

    warn_unknown_keys(raw, path)

    # Fusion avec les defaults (les clés du fichier ont priorité)
    params = {**_DEFAULTS, **raw}

    errors = _validate(params)
    if errors:
        raise ValueError("Config invalide :\n" + "\n".join(errors))

    return _resolve(params)


# ── Sauvegarde ──────────────────────────────────────────────────────────────────

def save_config(params: dict, path: str, comment: str = "") -> None:
    """
    Sauvegarde les paramètres dans un fichier YAML (ou JSON si PyYAML absent).
    Exclut les clés calculées (_COMPUTED) et ajoute un en-tête horodaté.
    """
    # On ne stocke que les clés sérialisables (pas les clés dérivées)
    out = {k: v for k, v in params.items()
           if k not in _COMPUTED and k in _DEFAULTS}

    ext = ".yaml" if _YAML_OK else ".json"
    # Forcer l'extension correcte si l'utilisateur n'a pas mis d'extension
    base, file_ext = os.path.splitext(path)
    if file_ext.lower() not in (".yaml", ".yml", ".json"):
        path = base + ext

    header_lines = [
        f"# Pipeline Protéomique — Config générée le {datetime.now().strftime('%Y-%m-%d %H:%M')}",
    ]
    if comment:
        header_lines.append(f"# {comment}")
    header_lines.append("")
    header = "\n".join(header_lines)

    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        if _YAML_OK:
            f.write(header)
        f.write(_dumps(out))

    print(f"  [SAVE] Config saved: {path}")


# ── Affichage récapitulatif ─────────────────────────────────────────────────────

def print_config_summary(params: dict) -> None:
    """Affiche un récapitulatif lisible des paramètres chargés."""
    import numpy as np
    v_stat  = "p.adj (FDR)" if params["volcano_use_padj"] else "raw p.value"
    a_stat  = "p.adj (FDR)" if params["anova_use_padj"]   else "raw p.value"
    fdr_txt = "global (whole study)" if params["fdr_global"] else "per contrast"
    rob_txt = ("disabled" if params["n_iter_robustness"] == 0
               else f"{params['n_iter_robustness']} iterations")
    imp_txt = {"qrilc": "QRILC (pure MNAR)", "mixed": "Mixed (QRILC + kNN)",
               "mixed_legacy": "Mixed, legacy rule (QRILC + kNN per condition)",
               "auto": "Auto (Mixed if >= 20% MAR, else QRILC)"}.get(
               params.get("impute_method", "auto"), str(params.get("impute_method")))
    if params.get("perseverance_annotation_path"):
        # ORA locale : prioritaire sur g:Profiler / STRING pour les contrastes
        _ref = params.get("perseverance_reference_organism")
        go_txt = (f"local ORA on {os.path.basename(str(params['perseverance_annotation_path']))}"
                  f" (GO, + KEGG if the column has pathways)"
                  + (f"; ANOVA clusters: gProfiler {_ref} via orthologues"
                     if params.get("run_perseverance") is True and _ref else ""))
    elif params.get("go_backend", "gprofiler") == "string":
        go_txt = (f"STRING, taxid {params['go_species_taxid']} "
                  f"(background: {params.get('string_background') or params.get('enrichment_background', 'quantified')})"
                  if params.get("go_species_taxid") else "no (STRING without taxid)")
    else:
        go_txt = (f"gProfiler, {params['go_organism']} (background: "
                  f"{params.get('enrichment_background', 'quantified')})"
                  if params.get("go_organism") else "no")
    wgcna_txt = "yes" if params.get("make_wgcna") else "no"
    dash_txt  = "yes" if params.get("make_dashboard") else "no"
    sens = [n for k, n in (("dpc_sensitivity", "imputation-free DPC"),
                           ("differential_detection", "differential detection"))
            if params.get(k, True)]
    sens_txt  = " + ".join(sens) if sens else "no"
    pf_txt    = ("yes" + (" (+ Publications, online)" if params.get("pathfinder_publications")
                          else " (offline)")) if params.get("make_pathfinder") else "no"
    deqms_txt = "yes" if params.get("use_deqms") else "no"
    ins_txt   = "yes" if params.get("make_insight") else "no"

    print("\n  [OK] Parameters:")
    print(f"     Volcanos/Robustness -> {v_stat} < {params['volcano_p_thresh']}"
          f"  |  ratio >= {params['volcano_ratio_min']}"
          f"  (log2FC >= {params['volcano_lfc_min']:.3f})")
    print(f"     Volcano Y axis      -> -log10("
          f"{'p.value' if str(params.get('volcano_y_axis', 'pvalue')).lower() == 'pvalue' else v_stat})")
    print(f"     ANOVA/Heatmap       -> {a_stat} < {params['anova_p_thresh']}")
    print(f"     Heatmap clusters    -> {params['n_heatmap_clusters']}")
    print(f"     Robustness          -> {rob_txt}")
    print(f"     FDR correction      -> {fdr_txt}")
    _ct = params.get("contrasts", "__auto__")
    ct_txt = ("all pairs (question if > 30)" if _ct == "__auto__"
              else "all pairs" if _ct in (None, "all")
              else ", ".join([_ct] if isinstance(_ct, str) else _ct))
    print(f"     Contrasts           -> {ct_txt}")
    _ps = str(params.get("primary_statistic", "dpc")).lower()
    print(f"     Primary statistic   -> "
          + ("imputation-free DPC, precursor level (limpa method); imputed analysis "
             "kept as secondary" if _ps == "dpc" else "imputation + limma/DEqMS"))
    print(f"     Imputation          -> {imp_txt}")
    print(f"     GO enrichment       -> {go_txt}")
    if params.get("run_gsea"):
        _gorg = str(params.get("gsea_organism") or "human").lower()
        _gsets = params.get("gsea_gene_sets")
        _rk = ("raw p" if str(params.get("gsea_rank_p", "pvalue")).lower() == "pvalue"
               else "volcano p")
        print(f"     GSEA                -> {_gorg} gene sets"
              + (f" ({len(_gsets) if isinstance(_gsets, list) else 1} custom source(s))"
                 if _gsets else " (defaults)") + f", ranked on {_rk}")
    if params.get("qc_only"):
        print(f"     Mode                -> QC ONLY (raw data + M&M + QC figures)")
    print(f"     WGCNA               -> {wgcna_txt}")
    print(f"     Dashboard           -> {dash_txt}")
    print(f"     Missing values      -> {sens_txt} "
          + ("(comparison with the imputed analysis)" if _ps == "dpc"
             else "(added to the imputed analysis)"))
    print(f"     Pathfinder          -> {pf_txt}")
    print(f"     InSight             -> {ins_txt}")
    print(f"     DEqMS               -> {deqms_txt}")


# ── Parsing des arguments CLI ───────────────────────────────────────────────────

def parse_cli_args() -> argparse.Namespace:
    """
    Parse les arguments de ligne de commande.
    Appelé UNE seule fois au début de main().
    """
    parser = argparse.ArgumentParser(
        description="Pipeline protéomique LFQ DIA — Proteogen",
        formatter_class=argparse.RawTextHelpFormatter,
    )
    parser.add_argument(
        "--config", "-c",
        metavar="CONFIG.yaml",
        help="Charger une configuration YAML/JSON existante (court-circuite les questions).",
    )
    parser.add_argument(
        "--save-config",
        metavar="NOM.yaml",
        nargs="?",
        const="__AUTO__",  # présent sans valeur → nom auto
        help=(
            "Sauvegarder la config après les questions interactives.\n"
            "  Sans argument : nom automatique (projet_YYYYMMDD.yaml)\n"
            "  Avec argument : chemin spécifié."
        ),
    )
    parser.add_argument(
        "--tsv",
        metavar="report.pg_matrix.tsv",
        default=None,
        help="Chemin du fichier pg_matrix.tsv (surcharge la config).",
    )
    parser.add_argument(
        "--design",
        metavar="ExperimentalDesign.csv",
        default=None,
        help="Chemin du fichier ExperimentalDesign.csv (surcharge la config).",
    )
    parser.add_argument(
        "--out-dir",
        metavar="proteomics_output",
        default=None,
        help="Dossier de sortie (surcharge la config).",
    )
    parser.add_argument(
        "--qc-only",
        action="store_true",
        help=("Mode QC seul : Excel avec données brutes, M&M et figures QC, sans "
              "statistiques (activé automatiquement si aucune condition n'a de "
              "réplicat)."),
    )
    parser.add_argument(
        "--project-dir", dest="project_dir", metavar="DIR",
        help=("Dossier du projet : racine des chemins relatifs (matrices, plan, "
              "FASTA, out_dir). Les chemins absolus ne sont pas touchés."),
    )
    parser.add_argument(
        "--pathfinder",
        action="store_true",
        help=("Lancer la synthèse Pathfinder en fin de run (make_pathfinder: true), "
              "dans un processus séparé ; sorties dans <out_dir>/pathfinder/."),
    )
    parser.add_argument(
        "--plasma-qc",
        action="store_true",
        help=("Contrôle qualité des échantillons de plasma / sérum (plasma_qc: true) : "
              "panels hémolyse, plaquettes, coagulation de Geyer et al. 2019 ; feuilles "
              "Plasma_QC et Plasma_QC_DEP."),
    )
    parser.add_argument(
        "--insight",
        action="store_true",
        help=("Lancer InSight en toute fin de run (make_insight: true) : figures de "
              "lecture biologique + page récit, processus séparé ; sorties dans "
              "<out_dir>/insight/."),
    )
    parser.add_argument(
        "--batch-column",
        metavar="batch",
        default=None,
        help=("Nom de colonne dans ExperimentalDesign.csv à contrôler comme "
              "covariable nuisance dans le design (batch, plaque, ordre "
              "d'injection catégorisé...). Surcharge la config."),
    )
    return parser.parse_args()


# ── Proposition de rechargement de la config précédente ────────────────────────

def maybe_reload_last_config(out_dir: str) -> Optional[dict]:
    """
    Si un last_config.yaml existe dans out_dir, propose à l'utilisateur
    de le recharger pour éviter de rerépondre aux questions.
    Retourne le dict params si accepté, None sinon.
    """
    # Cherche dans out_dir ET dans le répertoire courant
    candidates = [
        os.path.join(out_dir, "last_config.yaml"),
        os.path.join(out_dir, "last_config.json"),
        "last_config.yaml",
        "last_config.json",
    ]
    found = next((p for p in candidates if os.path.exists(p)), None)
    if not found:
        return None

    mtime = datetime.fromtimestamp(os.path.getmtime(found))
    print(f"\n  [RELOAD] Previous config found: {found}")
    print(f"     (generated on {mtime.strftime('%Y-%m-%d %H:%M')})")

    rep = input("  Reload this config? (Y/n) -> ").strip().lower()
    if rep in ("", "o", "oui", "y", "yes"):
        try:
            params = load_config(found)
            print("  [OK] Config reloaded.")
            print_config_summary(params)
            confirm = input("\n  Continue with these parameters? (Y/n) -> ").strip().lower()
            if confirm in ("", "o", "oui", "y", "yes"):
                return params
            else:
                print("  -> Interactive reconfiguration.")
                return None
        except Exception as e:
            print(f"  [WARN] Could not load config ({e}). "
                  f"Interactive reconfiguration.")
            return None
    return None


# ── Point d'entrée principal (appelé depuis main()) ────────────────────────────

def resolve_config(ask_params_fn, ask_go_params_fn,
                   go_available: bool, dash_available: bool,
                   pr_path: str) -> dict:
    """
    Logique centrale de résolution de la configuration :

    1. Parse les args CLI.
    2. Si --config → charger le fichier, compléter les flags optionnels manquants.
    3. Sinon, proposer de recharger last_config.yaml.
    4. Sinon, lancer les questions interactives (ask_params_fn + ask_go_params_fn).
    5. Si --save-config → sauvegarder.
    6. Toujours sauvegarder last_config.yaml dans out_dir.

    Retourne le dict params complet (avec clés dérivées).
    """
    args = parse_cli_args()

    print("\n" + "="*60)
    print("  PROTEOMICS PIPELINE — Statistical threshold configuration")
    print("="*60)

    # -- A. Load from --config --------------------------------------------------
    if args.config:
        print(f"\n  [LOAD] Loading config: {args.config}")
        try:
            params = load_config(args.config)
        except (FileNotFoundError, ValueError, RuntimeError) as e:
            print(f"  [ERROR] {e}")
            sys.exit(1)

        # Surchargez les chemins CLI si fournis
        if args.tsv:     params["tsv_path"]    = args.tsv
        if args.design:  params["design_path"] = args.design
        if args.out_dir: params["out_dir"]     = args.out_dir
        if getattr(args, "project_dir", None): params["project_dir"] = args.project_dir
        if args.batch_column: params["batch_column"] = args.batch_column
        if getattr(args, "qc_only", False): params["qc_only"] = True
        if getattr(args, "plasma_qc", False): params["plasma_qc"] = True
        if getattr(args, "pathfinder", False): params["make_pathfinder"] = True
        if getattr(args, "insight", False): params["make_insight"] = True

        # Les flags optionnels liés à la présence de fichiers/modules
        # peuvent ne pas être dans la config — on les complète
        if "use_deqms" not in params:
            params["use_deqms"] = False
        if "make_wgcna" not in params:
            params["make_wgcna"] = False
        if "make_dashboard" not in params:
            params["make_dashboard"] = dash_available
        if "go_organism" not in params:
            params["go_organism"] = None
        if "run_gsea" not in params:
            params["run_gsea"] = False
        if "batch_column" not in params:
            params["batch_column"] = None

        params = apply_project_dir(params)
        print_config_summary(params)
        # last_config.yaml aussi avec --config (contrat de l'en-tête : toujours écrit),
        # relu par InSight et par rebuild_dashboard.py
        _save_last_config(params)
        return params

    # ── B. Proposition de rechargement last_config ─────────────────────────────
    out_dir = args.out_dir or _DEFAULTS["out_dir"]
    reloaded = maybe_reload_last_config(out_dir)
    if reloaded is not None:
        # Surchargez les chemins CLI si fournis même en cas de rechargement
        if args.tsv:     reloaded["tsv_path"]    = args.tsv
        if args.design:  reloaded["design_path"] = args.design
        if args.out_dir: reloaded["out_dir"]      = args.out_dir
        if getattr(args, "project_dir", None): reloaded["project_dir"] = args.project_dir
        if args.batch_column: reloaded["batch_column"] = args.batch_column
        if getattr(args, "qc_only", False): reloaded["qc_only"] = True
        if getattr(args, "plasma_qc", False): reloaded["plasma_qc"] = True
        if getattr(args, "pathfinder", False): reloaded["make_pathfinder"] = True
        if getattr(args, "insight", False): reloaded["make_insight"] = True
        return apply_project_dir(reloaded)

    # ── C. Questions interactives ──────────────────────────────────────────────
    # ask_params_fn() retourne uniquement les clés stats. On fusionne _DEFAULTS
    # en premier pour garantir tsv_path, design_path, pr_path, out_dir, etc.
    # Les réponses interactives ont priorité via le second spread.
    # ask_params_fn peut accepter le chemin du plan, pour proposer des strates
    # d'ANOVA tirées des vrais noms de conditions. Les anciennes signatures sans
    # argument restent acceptées.
    import inspect
    try:
        _takes_design = bool(inspect.signature(ask_params_fn).parameters)
    except (TypeError, ValueError):
        _takes_design = False
    _answers = (ask_params_fn(args.design or _DEFAULTS["design_path"])
                if _takes_design else ask_params_fn())
    params = {**_DEFAULTS, **_answers}

    # Surchargez les chemins CLI si fournis (priorité maximale)
    if args.tsv:     params["tsv_path"]    = args.tsv
    if args.design:  params["design_path"] = args.design
    if args.out_dir: params["out_dir"]     = args.out_dir
    if getattr(args, "project_dir", None): params["project_dir"] = args.project_dir
    if args.batch_column: params["batch_column"] = args.batch_column
    if getattr(args, "qc_only", False): params["qc_only"] = True
    if getattr(args, "plasma_qc", False): params["plasma_qc"] = True

    # GO — toutes les clés renvoyées par ask_go_params() sont reportées dans
    # params (sinon le choix STRING serait perdu et last_config.yaml aussi).
    params["go_organism"] = None
    params["run_gsea"] = False
    if go_available:
        go_result = ask_go_params_fn()
        if go_result:
            params["go_organism"] = go_result.get("organism")
            params["run_gsea"] = bool(go_result.get("run_gsea", False))
            if go_result.get("gsea_organism"):
                params["gsea_organism"] = go_result["gsea_organism"]
            params["go_backend"] = go_result.get("backend", "gprofiler")
            params["go_species_taxid"] = go_result.get("species_taxid")
            params["string_caller_identity"] = (go_result.get("caller_identity")
                                                or _DEFAULTS["string_caller_identity"])
            params["enrichment_background"] = go_result.get("enrichment_background",
                                                            "quantified")
            params["string_background"] = go_result.get("string_background")

    # WGCNA
    rep = input("\n  Run the WGCNA co-expression analysis? "
                "(longest step) (y/N) -> ").strip().lower()
    params["make_wgcna"] = rep in ("o", "oui", "y", "yes")

    # Dashboard
    params["make_dashboard"] = False
    if dash_available:
        rep = input("\n  Generate the interactive HTML dashboard at the end? (Y/n) -> "
                    ).strip().lower()
        params["make_dashboard"] = rep in ("", "o", "oui", "y", "yes")

    # Pathfinder — question posée seulement si un clone est trouvé
    if getattr(args, "pathfinder", False):
        params["make_pathfinder"] = True
    else:
        from pathfinder_bridge import locate_pathfinder
        params["make_pathfinder"] = False
        _pf = locate_pathfinder(params)
        if _pf:
            rep = input(f"\n  Run the Pathfinder multi-contrast synthesis at the end?\n"
                        f"  ({_pf}) (y/N) -> ").strip().lower()
            params["make_pathfinder"] = rep in ("o", "oui", "y", "yes")

    # InSight — question posée seulement si un clone est trouvé, et pas si le Pathfinder
    # retenu porte déjà la lecture biologique (InSight fusionné dans Pathfinder >= 1.3.0)
    _pf_reading = False
    if params.get("make_pathfinder"):
        try:
            from pathfinder_bridge import locate_pathfinder as _lp, pathfinder_has_reading
            _pfd = _lp(params)
            _pf_reading = bool(_pfd and pathfinder_has_reading(_pfd))
        except Exception:                                           # noqa: BLE001
            _pf_reading = False
    if getattr(args, "insight", False):
        params["make_insight"] = True
    elif _pf_reading:
        params["make_insight"] = False
        print("  (biological reading included in the Pathfinder report)")
    else:
        from insight_bridge import locate_insight
        params["make_insight"] = False
        _ins = locate_insight(params)
        if _ins:
            rep = input(f"\n  Run InSight (biological-reading figures + report) at the end?\n"
                        f"  ({_ins}) (y/N) -> ").strip().lower()
            params["make_insight"] = rep in ("o", "oui", "y", "yes")

    # DEqMS
    params["use_deqms"] = False
    if os.path.exists(pr_path):
        rep = input(
            f"\n  pr_matrix detected ({pr_path}). ALSO compute DEqMS "
            f"(peptide-count weighting) alongside limma? (Y/n) -> "
        ).strip().lower()
        params["use_deqms"] = rep in ("", "o", "oui", "y", "yes")
    else:
        print(f"\n  [INFO] {pr_path} not found — DEqMS unavailable, limma only.")

    # Résolu AVANT la sauvegarde, pour que --save-config et last_config.yaml
    # partent dans le dossier du projet dès la première écriture.
    params = apply_project_dir(params)

    # ── D. Sauvegarde optionnelle --save-config ────────────────────────────────
    if args.save_config is not None:
        if args.save_config == "__AUTO__":
            ts   = datetime.now().strftime("%Y%m%d_%H%M")
            name = f"config_{ts}.yaml"
            save_path = os.path.join(params["out_dir"], name)
        else:
            save_path = args.save_config
        save_config(params, save_path,
                    comment="Généré par --save-config")

    # ── E. Sauvegarde automatique last_config (toujours) ──────────────────────
    _save_last_config(params)

    return params


def _save_last_config(params: dict) -> None:
    """Sauvegarde silencieuse de last_config.yaml dans out_dir."""
    out_dir = params.get("out_dir", _DEFAULTS["out_dir"])
    os.makedirs(out_dir, exist_ok=True)
    ext  = ".yaml" if _YAML_OK else ".json"
    path = os.path.join(out_dir, f"last_config{ext}")
    try:
        save_config(params, path,
                    comment="Sauvegarde automatique — dernier run")
    except Exception as e:
        # Non bloquant : la sauvegarde last_config ne doit jamais planter le pipeline
        print(f"  [WARN] Could not save last_config ({e})")


# ── Exemple de fichier config (affiché avec --help ou --example) ───────────────

CONFIG_EXAMPLE = """\
# Pipeline Protéomique — Exemple de configuration YAML
# Utilisation : python deimos.py --config config_example.yaml

# ── Seuils statistiques ──────────────────────────────────────────────────────
volcano_use_padj:    false        # true = FDR (p.adj), false = p-value brute
volcano_p_thresh:    0.05
volcano_ratio_min:   1.5          # ratio linéaire (ex: 1.5 = 50% de changement)
volcano_y_axis:      pvalue       # axe Y : pvalue (p brute, défaut) | padj (statistique du seuil)
volcano_label:       name         # étiquettes : name (identifiant, défaut) | gene (colonne Genes)
pca_n_drivers:       20           # protéines motrices annotées sur le loading plot (PC1±, PC2±)

anova_use_padj:      false
anova_p_thresh:      0.05

n_heatmap_clusters:  3

# ── Options d'analyse ────────────────────────────────────────────────────────
n_iter_robustness:   100          # 0 = désactivé
fdr_global:          false        # true = correction BH sur toutes les p-values
contrasts:           __auto__     # 'all', ou liste de motifs, ex :
                                  #   - "Live_{s}_vs_Heat_killed_{s}"   ({s} = même souche des deux côtés)
                                  #   - "Live_*_vs_Live_*"              (* = libre)
impute_method:       auto         # 'auto' (choix par le diagnostic), 'qrilc', 'mixed' ou 'mixed_legacy'
primary_statistic:   dpc          # 'dpc' (sans imputation, précurseurs) ou 'imputation'
seed:                42           # graine de l'imputation (résultats reproductibles)

# ── Modules optionnels ───────────────────────────────────────────────────────
go_organism:         null          # ex: 'bnapus', 'hsapiens', null = désactivé
go_backend:          gprofiler     # 'gprofiler' ou 'string' (bactéries / non-modèles)
go_species_taxid:    auto          # si go_backend = string : auto, ou taxid de SOUCHE (ex: 511145 = E. coli K-12 MG1655)
enrichment_background: quantified  # univers de l'ORA : 'quantified' (protéines testées) ou 'genome'
string_background:   null          # null = suit enrichment_background ; 'genome' ou 'quantified' pour forcer STRING
export_matrices:     true          # dossier matrices/ : log2 avec NA, imputée, DPC (Mfuzz, MOFA+/MEFISTO, multi-omique)
run_gsea:            false         # GSEA pré-classée (gseapy), complément de l'ORA
gsea_organism:       human         # human (Enrichr) | mouse (MSigDB souris : MH, M2 Reactome/WikiPathways, M5 GO)
                                   # | athaliana (GO de g:Profiler, protéines reliées par g:Convert
                                   #   ou par les orthologues Perseverance vers athaliana)
                                   # | gprofiler:<code> pour une autre espèce g:Profiler (ex. gprofiler:hvulgare)
gsea_gene_sets:      null          # null = défaut de l'organisme ; ou liste : fichiers .gmt locaux, "msigdb:m5.go.bp", noms Enrichr
gsea_msigdb_version: null          # null = 2025.1.Hs / 2025.1.Mm
gsea_rank_p:         pvalue        # classement -log10(p brute) x signe(LFC) ; 'volcano' = ancienne règle
gsea_fdr:            0.25
gsea_permutations:   1000
gsea_go_obo:         null          # go-basic.obo : GO g:Profiler séparé en GO:BP / GO:MF / GO:CC
gsea_cache_dir:      null          # null = ~/.deimos_cache/gsea (GMT g:Profiler gardé 30 jours)
make_wgcna:          false
make_dashboard:      true
dpc_sensitivity:     true          # analyse différentielle sans imputation (ajoutée)
differential_detection: true       # protéines on/off : test de détection (ajouté)
dpc_level:           auto          # auto (précurseurs si pr_matrix), precursor ou protein
make_pathfinder:     false         # true = synthèse Pathfinder en fin de run (--pathfinder)
pathfinder_path:     null          # clone Pathfinder ; null = $PATHFINDER_HOME puis ../Pathfinder
make_insight:        false         # true = figures de lecture biologique InSight en fin de run (--insight)
insight_path:        null          # clone InSight ; null = $INSIGHT_HOME puis ../InSight
plasma_qc:           __auto__      # plasma / sérum (Geyer 2019) ; __auto__ = question si les données ressemblent à du plasma
plasma_qc_panels:    null          # TSV/CSV gene + panel ; null = panels de Geyer 2019
use_deqms:           false

# ── Chemins (optionnel — surchargeables aussi via CLI) ───────────────────────
tsv_path:            report.pg_matrix.tsv
design_path:         ExperimentalDesign.csv
pr_path:             report.pr_matrix.tsv
out_dir:             proteomics_output
"""
