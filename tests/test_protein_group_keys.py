"""Clés de protéine : Protein.Group (unique), pas 'name' (1re accession, répétée
quand DIA-NN rend des groupes emboîtés de même tête, ex. P1 et P1;P9).

Audit du 01/12/2026 (Tolc, humain + TrEMBL ; MPK3 FAPS) :
  - dashboard : table différentielle gonflée par une jointure sur 'name'
    (9 301 lignes au lieu de 7 439) ;
  - Zscore_Heatmap écrivait 'name' sous l'en-tête « Protein.Group » : la heatmap du
    dashboard, jointe sur le vrai Protein.Group, perdait 13 % des protéines (MPK3) ;
  - UpSet : même confusion de colonne ;
  - DEqMS : comptage des peptides par 1re accession (union des groupes emboîtés) ;
  - PCA_Loadings : cluster / couleur recopiés sur le frère non significatif ;
  - volcano_label lue nulle part ; clés de config inconnues ignorées sans un mot.
"""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

import config
import deimos
import dashboard_integration as di

ROOT = Path(__file__).resolve().parents[1]
PARAMS = {"volcano_use_padj": True, "volcano_p_thresh": 0.05, "volcano_lfc_min": 1.0,
          "volcano_ratio_min": 2.0, "pca_n_drivers": 4}


def _results():
    """4 protéines dont deux groupes emboîtés de même tête (P1 et P1;P9), tous DEP."""
    pg = ["P1", "P1;P9", "P2", "P3"]
    return pd.DataFrame({"Protein.Group": pg, "name": [p.split(";")[0] for p in pg],
                         "Genes": ["G1", "G1B", "", "G3"],
                         "A_vs_B_diff": [2.0, -2.0, 1.5, 0.1],
                         "A_vs_B_p.val": [1e-5, 1e-5, 1e-4, 0.9],
                         "A_vs_B_p.adj": [1e-4, 1e-4, 1e-3, 0.9],
                         "C_vs_B_diff": [2.0, 2.0, 0.0, 0.0],
                         "C_vs_B_p.val": [1e-5, 1e-5, 0.9, 0.9],
                         "C_vs_B_p.adj": [1e-4, 1e-4, 0.9, 0.9]})


def test_upset_is_keyed_by_protein_group(tmp_path):
    f, tab = deimos.plot_upset(_results(), ["A_vs_B", "C_vs_B"], PARAMS, str(tmp_path))
    assert set(tab["Protein.Group"]) == {"P1", "P1;P9", "P2"}     # plus de fusion des frères
    row = tab.set_index("Protein.Group")
    assert row.loc["P1;P9", "Nb_Conditions"] == 2


def test_zscore_rows_carry_the_real_protein_group():
    anova = pd.DataFrame({"Protein.Group": ["P2", "P1;P9", "P1", "P3"],
                          "name": ["P2", "P1", "P1", "P3"],
                          "significant": [True, True, False, False]})
    ids = deimos.zscore_row_ids(anova, np.array(["P2", "P1"]), 2)
    assert list(ids) == ["P2", "P1;P9"]
    # repli sur sig_names si df_anova ne colle pas
    assert list(deimos.zscore_row_ids(None, np.array(["P2", "P1"]), 2)) == ["P2", "P1"]


def test_dashboard_heatmap_keeps_multi_accession_groups():
    spec = importlib.util.spec_from_file_location("bd_keys", ROOT / "build_dashboardv7.py")
    bd = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(bd)
    df_z = pd.DataFrame({"Protein.Group": ["P2", "P1;P9"], "s1": [1.0, -1.0], "s2": [-1.0, 1.0]})
    df_anova = pd.DataFrame({"Protein.Group": ["P2", "P1;P9", "P1"], "Genes": ["G2", "G1B", "G1"],
                             "Cluster_ID": ["Cluster_1", "Cluster_2", ""],
                             "p.adj": [0.01, 0.02, 0.5], "significant": [True, True, False]})
    rows = bd.build_heatmap(df_z, df_anova, ["s1", "s2"])
    assert [(r["pg"], r["cl"], r["g"]) for r in rows] == [("P2", "Cluster_1", "G2"),
                                                         ("P1;P9", "Cluster_2", "G1B")]


def test_dashboard_intensities_join_on_protein_group(tmp_path):
    pg = ["P1", "P1;P9", "P2"]
    raw = pd.DataFrame({"Protein.Group": pg, "name": ["P1", "P1", "P2"],
                        "LFQ.intensity.S1": [2.0 ** 10, 2.0 ** 20, 2.0 ** 15],
                        "LFQ.intensity.S2": [2.0 ** 11, 2.0 ** 21, 2.0 ** 16]})
    de = pd.DataFrame({"name": ["P1", "P1", "P2"], "Protein.Group": pg,
                       "A_vs_B_diff": [1.0, 2.0, 3.0], "A_vs_B_p.val": [0.01, 0.02, 0.03]})
    xl = tmp_path / "main.xlsx"
    with pd.ExcelWriter(xl) as w:
        raw.to_excel(w, sheet_name="raw_data", index=False)
        de.to_excel(w, sheet_name="Differential_Expression", index=False)
    design = pd.DataFrame({"label": ["S1", "S2"], "condition": ["A", "B"], "replicate": [1, 1]})
    out = di.prepare_dashboard_files(str(xl), design, str(tmp_path))
    got = pd.read_excel(out["stats"], sheet_name="Differential_Expression")
    assert len(got) == 3                                    # pas de jointure n x n
    sample_cols = [c for c in got.columns if c not in de.columns]
    assert len(sample_cols) == 2
    v = got.set_index("Protein.Group")[sample_cols[0]]
    assert v["P1"] == 10 and v["P1;P9"] == 20 and v["P2"] == 15   # log2, bon groupe


def test_deqms_counts_per_protein_group(tmp_path):
    pr = pd.DataFrame({
        "Protein.Group": ["P1", "P1", "P1;P9", "P1;P9", "P1;P9", "P2"],
        "Stripped.Sequence": ["AAK", "CCK", "DDK", "EEK", "FFK", "GGK"],
        "Precursor.Id": ["AAK2", "CCK2", "DDK2", "EEK2", "FFK2", "GGK2"],
        "Sple-1_run": [1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        "Sple-2_run": [1.0, 1.0, 1.0, 1.0, 1.0, 1.0]})
    p = tmp_path / "pr.tsv"
    pr.to_csv(p, sep="\t", index=False)
    by_pg = deimos.build_peptide_count_table(str(p), ["P1", "P1", "P2"],
                                             protein_groups=["P1", "P1;P9", "P2"])
    assert by_pg.to_dict() == {"P1": 2, "P1;P9": 3, "P2": 1}
    meta = pd.DataFrame({"name": ["P1", "P1", "P2"], "Protein.Group": ["P1", "P1;P9", "P2"]})
    assert list(by_pg.reindex(deimos._pep_count_keys(meta, by_pg))) == [2, 3, 1]
    # ancien appel (sans protein_groups) : comportement inchangé, par 1re accession
    old = deimos.build_peptide_count_table(str(p), ["P1", "P2"])
    assert old.to_dict() == {"P1": 5, "P2": 1}


def test_pca_loadings_use_positional_cluster_ids(tmp_path):
    rng = np.random.default_rng(0)
    design = pd.DataFrame({"label": [f"S{i}" for i in range(9)],
                           "condition": ["A"] * 3 + ["B"] * 3 + ["C"] * 3})
    n = 30
    meta = pd.DataFrame({"Protein.Group": [f"P{i}" for i in range(n)]})
    meta.loc[1, "Protein.Group"] = "P0;P99"                     # frère de P0
    meta["name"] = meta["Protein.Group"].str.split(";").str[0]
    meta["Genes"] = [f"G{i}" for i in range(n)]
    mat = pd.DataFrame(rng.normal(10, 1, (n, 9)), columns=design.label)
    ids = np.array(["Cluster_1"] + [""] * (n - 1), dtype=object)    # P0 seul significatif
    f, L, S = deimos.plot_pca_loadings(mat, meta, design, pd.DataFrame({"name": meta["name"]}),
                                       ["A_vs_B", "C_vs_B"], [("P0", "Cluster_1")], PARAMS,
                                       str(tmp_path), cluster_ids=ids)
    L = L.set_index(L.index)                                     # trié par norme
    sib = L[L["name"] == "P0"]
    assert sorted(sib["ANOVA_cluster"]) == ["", "Cluster_1"]     # le frère n'hérite pas
    assert (sib["group"] == "Not significant (ANOVA)").sum() == 1


def test_volcano_label_gene():
    res = _results()
    assert list(deimos.volcano_labels(res, {"volcano_label": "name"})) == ["P1", "P1", "P2", "P3"]
    assert list(deimos.volcano_labels(res, {"volcano_label": "gene"})) == ["G1", "G1B", "P2", "G3"]
    assert list(deimos.volcano_labels(res, {})) == ["P1", "P1", "P2", "P3"]   # défaut inchangé
    assert config._validate({**config._DEFAULTS, "volcano_label": "symbol"})


def test_unknown_config_keys_are_reported(capsys):
    assert config.warn_unknown_keys({"volcano_p_thresh": 0.05, "volcano_label": "gene",
                                     "id_mapping": None, "_private": 1}) == []
    bad = config.warn_unknown_keys({"anova_pthresh": 0.05}, "x.yaml")
    assert bad == ["anova_pthresh"]
    out = capsys.readouterr().out
    assert "anova_p_thresh" in out and "x.yaml" in out
    # toute clé du modèle de configuration est connue
    assert config.warn_unknown_keys(config._DEFAULTS) == []
