"""Groupes DIA-NN emboîtés : plusieurs Protein.Group de même 1re accession.

'name' (1re accession) n'est alors pas unique. Deux étapes l'utilisaient comme clé :
  - run_anova_heatmaps choisissait les lignes significatives par
    meta["name"].isin(sig_names) : plus de lignes que de noms (crash
    "Shape of passed values is (265, 12), indices imply (241, 12)", projet Tolc),
    et des lignes dans l'ordre du fichier face à des noms triés par p-value
    (étiquettes, Cluster_ID, Zscore_Heatmap et GO des clusters désalignés) ;
  - run_wgcna indexait datExpr par 'name' : colonnes en double.
"""
import numpy as np
import pandas as pd

from deimos import run_anova_heatmaps, run_wgcna, unique_protein_ids


def _design(n_rep=3):
    conds = ["Ctrl", "IL1", "Tolc", "IL1_Tolc"]
    return pd.DataFrame([dict(label=f"S{i}", condition=c, replicate=r + 1)
                         for i, (c, r) in enumerate((c, r) for c in conds
                                                    for r in range(n_rep))])


def _data(design, n_prot=80, seed=1):
    """Protéines 0-29 répondent à IL1 avec des amplitudes croissantes, si bien que
    l'ordre des p-values n'est PAS l'ordre du fichier. Les lignes 0 et 1 partagent
    leur 1re accession (groupes emboîtés), 0 seule est très significative ; idem
    pour 40 (non significative) et 2."""
    rng = np.random.default_rng(seed)
    x = rng.normal(12, 0.25, (n_prot, len(design)))
    il1 = design.condition.str.startswith("IL1").to_numpy()
    effect = np.r_[np.linspace(3.0, 0.8, 30), np.zeros(n_prot - 30)][::1]
    x[:, il1] += effect[:, None]
    x[1, :] = rng.normal(12, 0.25, len(design))           # frère de 0 : pas d'effet
    pg = [f"P{i:03d}" for i in range(n_prot)]
    pg[1] = "P000;P999"                                     # même tête que la ligne 0
    pg[40] = "P002;P998"                                    # même tête que la ligne 2
    meta = pd.DataFrame({"Protein.Group": pg,
                         "Genes": [f"G{i}" for i in range(n_prot)],
                         "First.Protein.Description": [f"desc {i}" for i in range(n_prot)]})
    meta["name"] = meta["Protein.Group"].str.split(";").str[0]
    return pd.DataFrame(x, columns=design.label), meta


PARAMS = {"anova_use_padj": True, "anova_p_thresh": 0.05, "n_heatmap_clusters": 3}


def test_anova_heatmap_rows_match_their_labels(tmp_path):
    d = _design()
    mat, meta = _data(d)
    assert meta["name"].duplicated().sum() == 2
    df_a, _, _, _, mat_z, cmap, sig = run_anova_heatmaps(mat, meta, d, PARAMS, str(tmp_path))
    sig_tab = df_a[df_a["significant"]]
    assert mat_z.shape[0] == len(sig) == len(sig_tab)      # plus de lignes en trop
    # ligne i de mat_z = z-score de la i-ème protéine significative (ordre p-value)
    rows = [meta.index[meta["Protein.Group"] == pg][0] for pg in sig_tab["Protein.Group"]]
    v = mat.to_numpy(float)[rows]
    z = (v - v.mean(1, keepdims=True)) / np.maximum(v.std(1, keepdims=True), 1e-8)
    np.testing.assert_allclose(mat_z, z, atol=1e-10)
    # le frère non significatif n'hérite ni d'une ligne ni d'un cluster
    assert "_row" not in df_a.columns
    assert (df_a.loc[~df_a["significant"], "Cluster_ID"] == "").all()
    assert (df_a.loc[df_a["significant"], "Cluster_ID"] != "").all()
    assert not df_a.loc[df_a["Protein.Group"] == "P000;P999", "significant"].any()


def test_unique_protein_ids():
    meta = pd.DataFrame({"Protein.Group": ["A", "A;B", "C", "D;E", "D;E"]})
    meta["name"] = meta["Protein.Group"].str.split(";").str[0]
    ids = unique_protein_ids(meta)
    assert ids[:3] == ["A", "A;B", "C"]          # accession partagée -> Protein.Group
    assert ids[3:] == ["D;E_1", "D;E_2"]         # dernier recours : suffixe
    assert len(set(ids)) == len(ids)


def test_wgcna_runs_with_duplicate_first_accessions(tmp_path):
    d = _design(n_rep=4)
    mat, meta = _data(d, n_prot=60)
    out = run_wgcna(mat, meta, d, str(tmp_path))
    res = out["df_final"]
    assert res["Gene_Name"].is_unique and len(res) == 60
    assert {"P000", "P000;P999", "P002", "P002;P998"} <= set(res["Gene_Name"])
    # Genes / description joints sur la bonne ligne, y compris pour les frères
    got = res.set_index("Gene_Name").loc[["P000;P999", "P002;P998"], "Genes"].tolist()
    assert got == ["G1", "G40"]
    assert meta["name"].tolist()[1] == "P000"     # le meta de l'appelant est intact
