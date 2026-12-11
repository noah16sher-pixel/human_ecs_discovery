"""Engine 3: De Novo Cell-Type-Stratified Partial-Correlation Partner Discovery & Pharmacogenomic Annotation."""

from __future__ import annotations

import json
import pathlib
import re
import sys
import time
from typing import Dict, List

import cellxgene_census
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.decomposition import PCA

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from ecs_manifest import MANIFEST_SYMBOLS
from ecs_utils import bh_fdr, partial_spearman_against_panel, safe_get_json, safe_post_json
from ecs_census_stream import CENSUS_VERSION, get_contiguous_runs, load_primary_obs

ROOT = pathlib.Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
E3_DIR = RESULTS / "engine3"
E3_DIR.mkdir(parents=True, exist_ok=True)

BAIT_GENES = [
    "DAGLA", "DAGLB", "NAPEPLD", "ABHD4", "GDE1",
    "MGLL", "FAAH", "FAAH2", "NAAA", "ABHD6", "ABHD12",
    "CNR1", "CNR2", "GPR55",
]

# Six target cell lineages across 5 organs with rich ECS activity and multi-study donor depth
LINEAGES = [
    {"name": "liver_hepatocyte", "tissue": "liver", "ct_regex": r"^hepatocyte$", "max_ds": 8, "max_cells": 90_000},
    {"name": "gut_enterocyte", "tissue": "small intestine", "ct_regex": r"enterocyte", "max_ds": 8, "max_cells": 90_000},
    {"name": "brain_microglia", "tissue": "brain", "ct_regex": r"microglial cell", "max_ds": 8, "max_cells": 80_000},
    {"name": "brain_neuron", "tissue": "brain", "ct_regex": r"glutamatergic neuron|excitatory neuron|neuron$", "max_ds": 8, "max_cells": 90_000},
    {"name": "lung_macrophage", "tissue": "lung", "ct_regex": r"alveolar macrophage|macrophage$", "max_ds": 8, "max_cells": 90_000},
    {"name": "kidney_proximal_tubule", "tissue": "kidney", "ct_regex": r"proximal tubule", "max_ds": 8, "max_cells": 80_000},
]

PARTNER_PREFIXES = (
    "SLC", "ABC", "GPR", "MRGPR", "TMEM", "ABHD", "GDPD", "PLAAT",
    "STARD", "OSBPL", "SNX", "SYT", "SERINC", "MBOAT", "ACOT",
    "PNPLA", "ANO", "TPCN", "FAM", "GRAMD", "VPS", "RAB",
)


def is_candidate_partner_class(sym: str) -> bool:
    if sym in MANIFEST_SYMBOLS:
        return False
    if sym.startswith(("RPL", "RPS", "MT-", "HIST", "H2A", "H2B", "H3", "H4")):
        return False
    if re.match(r"^C\d+orf\d+$", sym) or "orf" in sym:
        return True
    return sym.startswith(PARTNER_PREFIXES)


def stream_lineage_full_transcriptome_pseudobulk(
    census,
    obs_df: pd.DataFrame,
    lineage_cfg: dict,
    pc_vids: List[int],
    pc_symbols: List[str],
) -> pd.DataFrame:
    """Stream full protein-coding transcriptome for one lineage and aggregate to (dataset_id, donor_id) pseudobulk."""
    name = lineage_cfg["name"]
    out_path = E3_DIR / f"pb_{name}.parquet"
    if out_path.exists():
        print(f"[{name}] using cached {out_path}", flush=True)
        return pd.read_parquet(out_path)

    t0 = time.time()
    sub = obs_df[
        (obs_df["tissue_general"] == lineage_cfg["tissue"])
        & (obs_df["disease"] == "normal")
        & (obs_df["cell_type"].astype(str).str.contains(lineage_cfg["ct_regex"], case=False, regex=True, na=False))
    ].copy()

    ds_stats = (
        sub.groupby("dataset_id", observed=True)
        .agg(n_cells=("soma_joinid", "size"), n_donors=("donor_id", "nunique"), min_id=("soma_joinid", "min"), max_id=("soma_joinid", "max"))
        .reset_index()
    )
    ds_stats["density"] = ds_stats["n_cells"] / (ds_stats["max_id"] - ds_stats["min_id"] + 1)
    # Prefer compact dense datasets so each dataset is 1-2 contiguous SOMA slices
    compact = ds_stats[(ds_stats["n_donors"] >= 3) & (ds_stats["n_cells"] >= 100) & (ds_stats["density"] >= 0.4) & (ds_stats["n_cells"] <= 80_000)]
    if len(compact) < 3:
        compact = ds_stats[(ds_stats["n_donors"] >= 3) & (ds_stats["n_cells"] >= 100)]
    ds_stats = compact.sort_values(["n_donors", "density"], ascending=False)
    chosen_ds = ds_stats.head(lineage_cfg["max_ds"])["dataset_id"].tolist()
    sub = sub[sub["dataset_id"].isin(chosen_ds)].sort_values("soma_joinid")

    # Keep <= max_cells contiguous cells (never scatter head(per_d) across giant datasets)
    if len(sub) > lineage_cfg["max_cells"]:
        sub = sub.head(lineage_cfg["max_cells"])

    # Drop donor-dataset pairs with < 15 cells
    counts = sub.groupby(["dataset_id", "donor_id"], observed=True)["soma_joinid"].transform("size")
    sub = sub[counts >= 15].sort_values("soma_joinid").reset_index(drop=True)

    print(f"[{name}] streaming {len(sub):,} cells across {sub['dataset_id'].nunique()} datasets, {sub['donor_id'].nunique()} donors...", flush=True)

    human = census["census_data"]["homo_sapiens"]
    X_raw = human.ms["RNA"].X["raw"]
    n_var = len(pc_vids)
    max_vid = max(pc_vids) + 1
    col_lut = np.full(max_vid, -1, dtype=np.int32)
    for col_i, vid in enumerate(pc_vids):
        col_lut[int(vid)] = col_i

    # Accumulate sum of log1p(CP10k) per (dataset_id, donor_id, assay, suspension_type)
    sub["grp_key"] = (
        sub["dataset_id"].astype(str) + "||"
        + sub["donor_id"].astype(str) + "||"
        + sub["assay"].astype(str) + "||"
        + sub["suspension_type"].astype(str)
    )
    unique_grps = sorted(sub["grp_key"].unique())
    grp_to_idx = {k: i for i, k in enumerate(unique_grps)}
    n_grp = len(unique_grps)

    sum_mat = np.zeros((n_grp, n_var), dtype=np.float64)
    cell_counts = np.zeros(n_grp, dtype=np.int64)

    all_ids = sub["soma_joinid"].to_numpy(dtype=np.int64)
    runs = get_contiguous_runs(all_ids, max_gap=20_000, max_span=50_000)

    for r_idx, (s_id, e_id) in enumerate(runs, 1):
        lo = int(np.searchsorted(all_ids, s_id, side="left"))
        hi = int(np.searchsorted(all_ids, e_id, side="right"))
        s_obs = sub.iloc[lo:hi].reset_index(drop=True)
        s_ids = s_obs["soma_joinid"].to_numpy(dtype=np.int64)
        n_s = len(s_ids)
        if n_s == 0:
            continue

        row_c, col_c, val_c = [], [], []
        # Read contiguous slice(None) across all columns (100x faster than 18,462 point ranges in TileDB!)
        for tbl in X_raw.read(coords=(slice(int(s_id), int(e_id)), slice(None))).tables():
            d0 = tbl["soma_dim_0"].to_numpy()
            d1 = tbl["soma_dim_1"].to_numpy()
            vals = tbl["soma_data"].to_numpy()
            pos = np.searchsorted(s_ids, d0)
            in_obs = (pos < n_s) & (s_ids[np.minimum(pos, n_s - 1)] == d0)
            in_var = (d1 >= 0) & (d1 < max_vid)
            c_idx = np.where(in_var, col_lut[np.minimum(np.maximum(d1, 0), max_vid - 1)], -1)
            valid = in_obs & (c_idx >= 0)
            if not np.any(valid):
                continue
            row_c.append(pos[valid])
            col_c.append(c_idx[valid])
            val_c.append(vals[valid])

        if not row_c:
            continue
        mat = sparse.csr_matrix(
            (np.concatenate(val_c).astype(np.float64), (np.concatenate(row_c), np.concatenate(col_c))),
            shape=(n_s, n_var),
        )
        # Sparse log1p(10000 * raw / raw_sum) directly on non-zeros!
        denom = np.maximum(s_obs["raw_sum"].to_numpy(dtype=np.float64), 1.0)
        mat = sparse.diags(1e4 / denom) @ mat
        mat.data = np.log1p(mat.data)

        g_indices = np.array([grp_to_idx[k] for k in s_obs["grp_key"]], dtype=np.int32)
        # Indicator matrix G (n_grp x n_s) to aggregate sparse rows instantaneously
        G = sparse.csr_matrix((np.ones(n_s, dtype=np.float64), (g_indices, np.arange(n_s))), shape=(n_grp, n_s))
        sum_mat += (G @ mat).toarray()
        np.add.at(cell_counts, g_indices, 1)

        print(f"  [{name}] slice {r_idx}/{len(runs)} ({time.time()-t0:.1f}s)", flush=True)

    valid_grp = cell_counts >= 15
    mean_mat = sum_mat[valid_grp] / cell_counts[valid_grp, None]
    meta_rows = []
    for k, cnt in zip(np.array(unique_grps)[valid_grp], cell_counts[valid_grp]):
        ds_id, don_id, assay, susp = k.split("||")
        meta_rows.append({"lineage": name, "dataset_id": ds_id, "donor_id": don_id, "assay": assay, "suspension_type": susp, "n_cells": int(cnt)})

    pb = pd.concat([pd.DataFrame(meta_rows), pd.DataFrame(mean_mat, columns=pc_symbols)], axis=1)
    pb.to_parquet(out_path, index=False)
    print(f"[{name}] saved {len(pb)} donor pseudobulks x {n_var} genes in {time.time()-t0:.1f}s", flush=True)
    return pb


def run_partial_corr_for_lineage(pb: pd.DataFrame, pc_symbols: List[str]) -> pd.DataFrame:
    name = str(pb["lineage"].iloc[0])
    if len(pb) < 20 or pb["dataset_id"].nunique() < 2:
        print(f"[{name}] skipping partial corr: n={len(pb)}, datasets={pb['dataset_id'].nunique()}")
        return pd.DataFrame()

    gene_cols = [c for c in pc_symbols if c in pb.columns]
    # Deduplicate to 1 pseudobulk per unique donor_id (selecting highest-cell row per donor) to prevent cross-region/cross-assay donor pseudoreplication
    pb_dedup = (
        pb.sort_values("n_cells", ascending=False)
        .drop_duplicates(subset=["donor_id"], keep="first")
        .reset_index(drop=True)
    )
    if len(pb_dedup) < 20:
        pb_dedup = pb.copy()

    mat = pb_dedup[gene_cols]
    # Keep genes expressed (>0.02 mean logCP10k) in >=20% of donors, plus all bait genes
    keep_mask = (mat > 0.02).mean(axis=0) >= 0.20
    keep_cols = sorted(set(mat.columns[keep_mask].tolist() + [g for g in BAIT_GENES if g in mat.columns]))
    mat = mat[keep_cols]

    # Covariates: dataset_id, suspension_type, log(n_cells), and top 2 global expression PCs
    scaled = (mat - mat.mean(axis=0)) / mat.std(axis=0).replace(0.0, 1.0)
    pcs = PCA(n_components=2, random_state=42).fit_transform(scaled.to_numpy())
    cov = pd.DataFrame(
        {
            "dataset_id": pb_dedup["dataset_id"].astype(str),
            "suspension_type": pb_dedup["suspension_type"].astype(str),
            "log_cells": np.log1p(pb_dedup["n_cells"].to_numpy(dtype=float)),
            "pc1": pcs[:, 0],
            "pc2": pcs[:, 1],
        }
    )
    res = partial_spearman_against_panel(mat, BAIT_GENES, cov)
    if res.empty:
        return res
    res["lineage"] = name

    # Check within-dataset replication across original per-dataset pseudobulks: same sign & |r|>=0.20 in >=2 datasets
    sig = res[(res["q_value"] < 0.01) & (res["partial_r"].abs() >= 0.35)].copy()
    rep_counts = []
    for _, row in sig.iterrows():
        b, c = row["ecs_bait_gene"], row["candidate_gene"]
        sgn = np.sign(row["partial_r"])
        n_rep = 0
        for _, dsub in pb.groupby("dataset_id"):
            if len(dsub) >= 6:
                r_ds = dsub[b].corr(dsub[c], method="spearman")
                if np.isfinite(r_ds) and np.sign(r_ds) == sgn and abs(r_ds) >= 0.20:
                    n_rep += 1
        rep_counts.append(n_rep)
    sig["n_replicated_datasets"] = rep_counts
    sig["is_target_partner_class"] = sig["candidate_gene"].map(is_candidate_partner_class)
    return sig


def annotate_top_partners(candidates: pd.DataFrame, ensg_lookup: Dict[str, str]) -> pd.DataFrame:
    """Cross-reference top replicated partner hits against Open Targets, Pharos/IDG, ChEMBL, STRING, and UniProt."""
    unique_hits = candidates["candidate_gene"].unique().tolist()[:60]
    ann_rows = []
    for sym in unique_hits:
        ensg = ensg_lookup.get(sym, "")
        rec = {
            "candidate_gene": sym,
            "ensembl_id": ensg,
            "pharos_tdl": "",
            "pharos_fam": "",
            "pharos_name": "",
            "ot_target_classes": "",
            "ot_sm_tractability": "",
            "uniprot_domains_or_function": "",
            "string_ecs_partners_score400": "",
        }
        # 1. Pharos / IDG
        try:
            ph = safe_post_json(
                "https://pharos-api.ncats.io/graphql",
                {"query": f'{{ target(q: {{sym: "{sym}"}}) {{ sym name tdl fam }} }}'},
            )
            t = (ph.get("data") or {}).get("target") or {}
            rec["pharos_tdl"] = t.get("tdl", "")
            rec["pharos_fam"] = t.get("fam", "")
            rec["pharos_name"] = t.get("name", "")
        except Exception:
            pass

        # 2. Open Targets targetClass & tractability & dbXrefs (GtoPdb)
        if ensg:
            try:
                ot = safe_post_json(
                    "https://api.platform.opentargets.org/graphql",
                    {"query": f'{{ target(ensemblId: "{ensg}") {{ targetClass {{ label }} tractability {{ label modality value }} dbXrefs {{ id source }} }} }}'},
                )
                td = (ot.get("data") or {}).get("target") or {}
                rec["ot_target_classes"] = "; ".join(x["label"] for x in (td.get("targetClass") or []))
                rec["ot_sm_tractability"] = "; ".join(x["label"] for x in (td.get("tractability") or []) if x.get("modality") == "SM" and x.get("value"))
                gtop = [x["id"] for x in (td.get("dbXrefs") or []) if x.get("source") == "GuidetoPHARMACOLOGY"]
                rec["gtopdb_id"] = "; ".join(gtop)
            except Exception:
                pass

        # 3. STRING v12 check against bait genes
        try:
            idents = "\r".join([sym] + BAIT_GENES)
            st_edges = safe_get_json(
                "https://string-db.org/api/json/network",
                params={"identifiers": idents, "species": 9606, "required_score": 400},
            )
            hits = []
            for e in st_edges or []:
                a, b = e.get("preferredName_A"), e.get("preferredName_B")
                if sym in (a, b):
                    other = b if a == sym else a
                    if other in BAIT_GENES:
                        hits.append(f"{other}({e.get('score')})")
            rec["string_ecs_partners_score400"] = "; ".join(sorted(set(hits)))
        except Exception:
            pass

        # 4. UniProt reviewed function / InterPro xrefs
        try:
            up = safe_get_json(
                "https://rest.uniprot.org/uniprotkb/search",
                params={"query": f"gene_exact:{sym} AND organism_id:9606 AND reviewed:true", "format": "json", "size": 1},
            )
            res = (up.get("results") or [])
            if res:
                entry = res[0]
                comms = [
                    t.get("value", "")
                    for c in (entry.get("comments") or [])
                    if c.get("commentType") == "FUNCTION"
                    for t in (c.get("texts") or [])
                ]
                ipr = [
                    f"{x.get('id')}:{next((p.get('value') for p in x.get('properties', []) if p.get('key') == 'EntryName'), '')}"
                    for x in (entry.get("uniProtKBCrossReferences") or [])
                    if x.get("database") == "InterPro"
                ]
                rec["uniprot_domains_or_function"] = (" | ".join(ipr[:4]) + " || " + " ".join(comms))[:350]
        except Exception:
            pass

        # 5. ChEMBL target check
        try:
            ch = safe_get_json(
                "https://www.ebi.ac.uk/chembl/api/data/target/search.json",
                params={"q": sym, "limit": 2},
            )
            tgs = [t.get("target_chembl_id") for t in (ch.get("targets") or []) if t.get("organism") == "Homo sapiens"]
            rec["chembl_ids"] = "; ".join(tgs)
        except Exception:
            pass

        ann_rows.append(rec)

    return pd.DataFrame(ann_rows)


def main():
    t0 = time.time()
    obs_df = load_primary_obs()

    with cellxgene_census.open_soma(census_version=CENSUS_VERSION) as census:
        human = census["census_data"]["homo_sapiens"]
        var_df = human.ms["RNA"].var.read(
            column_names=["soma_joinid", "feature_id", "feature_name", "feature_type", "nnz"]
        ).concat().to_pandas()
        # Filter to protein-coding genes with broad detection (>= 100k cells across Census)
        pc = var_df[(var_df["feature_type"] == "protein_coding") & (var_df["nnz"] >= 100_000)].copy()
        # Deduplicate symbol if any
        pc = pc.sort_values("nnz", ascending=False).drop_duplicates("feature_name").sort_values("soma_joinid")
        pc_vids = pc["soma_joinid"].tolist()
        pc_symbols = pc["feature_name"].tolist()
        ensg_lookup = dict(zip(pc["feature_name"], pc["feature_id"]))
        print(f"Engine 3 transcriptome universe: {len(pc_vids)} protein-coding genes", flush=True)

        pb_list = []
        for cfg in LINEAGES:
            pb = stream_lineage_full_transcriptome_pseudobulk(census, obs_df, cfg, pc_vids, pc_symbols)
            if not pb.empty:
                pb_list.append(pb)

    sig_tables = []
    for pb in pb_list:
        sig = run_partial_corr_for_lineage(pb, pc_symbols)
        if not sig.empty:
            sig_tables.append(sig)

    all_sig = pd.concat(sig_tables, ignore_index=True) if sig_tables else pd.DataFrame()
    all_sig.to_parquet(E3_DIR / "engine3_all_significant_coexpr.parquet", index=False)

    if not all_sig.empty:
        # Filter to target uncharacterized/transporter/hydrolase/GPCR partner classes replicated across >=2 datasets
        partners = all_sig[(all_sig["is_target_partner_class"]) & (all_sig["n_replicated_datasets"] >= 2)].copy()
        # Cross-lineage summary
        summary = (
            partners.groupby(["ecs_bait_gene", "candidate_gene"], as_index=False)
            .agg(
                n_lineages=("lineage", "nunique"),
                lineages=("lineage", lambda x: ", ".join(sorted(set(x)))),
                mean_partial_r=("partial_r", "mean"),
                max_abs_partial_r=("partial_r", lambda x: float(np.max(np.abs(x)))),
                min_q_value=("q_value", "min"),
                total_rep_datasets=("n_replicated_datasets", "sum"),
            )
            .sort_values(["n_lineages", "max_abs_partial_r"], ascending=[False, False])
        )
        summary.to_csv(E3_DIR / "engine3_replicated_partner_summary.csv", index=False)

        ann = annotate_top_partners(summary, ensg_lookup)
        ann.to_csv(E3_DIR / "engine3_partner_annotations.csv", index=False)
        merged = summary.merge(ann, on="candidate_gene", how="left")
        merged.to_csv(E3_DIR / "engine3_annotated_partners.csv", index=False)
        print("\nTop 25 replicated Engine 3 partner candidates:")
        print(merged.head(25)[["ecs_bait_gene", "candidate_gene", "n_lineages", "mean_partial_r", "min_q_value", "pharos_tdl", "pharos_fam", "string_ecs_partners_score400"]].to_string(index=False))

    print(f"\nEngine 3 complete in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
