"""Engine 1B: Sender-Receiver Circuit Discovery, Replication, and Healthy-vs-Disease Rewiring across 11 Organ Systems."""

from __future__ import annotations

import pathlib
import sys
import time
from typing import List

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from ecs_manifest import (
    CHAPERONE_GENES,
    NEGATIVE_CONTROL_GENES,
    OXIDATIVE_SHUNT,
    RECEIVER_RECEPTORS,
    SENDER_2AG_SINK,
    SENDER_2AG_SYNTH,
    SENDER_NAE_SINK,
    SENDER_NAE_SYNTH,
)
from ecs_utils import bh_fdr, zscore_within_group

ROOT = pathlib.Path(__file__).resolve().parent.parent
E1_DIR = ROOT / "results" / "engine1"


def compute_sender_receiver_scores(pb: pd.DataFrame) -> pd.DataFrame:
    """Compute dataset-standardized Sender, Shunt, Chaperone, and Receiver indices."""
    df = pb.copy()
    score_genes = sorted(
        set(SENDER_2AG_SYNTH + SENDER_2AG_SINK + SENDER_NAE_SYNTH + SENDER_NAE_SINK + OXIDATIVE_SHUNT + RECEIVER_RECEPTORS + CHAPERONE_GENES)
    )
    avail = [g for g in score_genes if g in df.columns]
    zdf = zscore_within_group(df, avail, group_col="dataset_id")

    df["sender_2ag_synth_z"] = zdf[[g for g in SENDER_2AG_SYNTH if g in zdf]].mean(axis=1)
    df["sender_2ag_sink_z"] = zdf[[g for g in SENDER_2AG_SINK if g in zdf]].mean(axis=1)
    df["sender_2ag_net_z"] = df["sender_2ag_synth_z"] - df["sender_2ag_sink_z"]

    df["sender_nae_synth_z"] = zdf[[g for g in SENDER_NAE_SYNTH if g in zdf]].mean(axis=1)
    df["sender_nae_sink_z"] = zdf[[g for g in SENDER_NAE_SINK if g in zdf]].mean(axis=1)
    df["sender_nae_net_z"] = df["sender_nae_synth_z"] - df["sender_nae_sink_z"]

    df["oxidative_shunt_z"] = zdf[[g for g in OXIDATIVE_SHUNT if g in zdf]].mean(axis=1)
    df["chaperone_score_z"] = zdf[[g for g in CHAPERONE_GENES if g in zdf]].mean(axis=1)
    df["receiver_composite_z"] = zdf[[g for g in RECEIVER_RECEPTORS if g in zdf]].mean(axis=1)

    for r in RECEIVER_RECEPTORS:
        if r in zdf:
            df[f"rec_z__{r}"] = zdf[r]
    return df


def discover_healthy_circuits(df: pd.DataFrame) -> pd.DataFrame:
    """Identify statistically enriched and cross-study-replicated Sender -> Receiver circuits in healthy tissues."""
    healthy = df[(df["disease"] == "normal") & (df["cell_type"] != "unknown")].copy()
    sender_axes = [
        ("2AG", "sender_2ag_net_z", "sender_2ag_synth_z"),
        ("NAE", "sender_nae_net_z", "sender_nae_synth_z"),
    ]

    sender_rows = []
    receiver_rows = []

    for organ, grp in healthy.groupby("organ_system"):
        # Aggregate per (dataset_id, donor_id, cell_type)
        donor_ct = grp.groupby(["dataset_id", "donor_id", "suspension_type", "cell_type"], as_index=False).mean(numeric_only=True)
        # Keep donors with >=3 distinct cell types so within-donor centering is well-defined
        ct_cnt = donor_ct.groupby(["dataset_id", "donor_id"])["cell_type"].transform("nunique")
        donor_ct = donor_ct[ct_cnt >= 3].copy()
        if donor_ct.empty:
            continue

        # Within-(dataset_id, donor_id) centered scores eliminate batch/zero-inflation false positives
        center_cols = ["sender_2ag_net_z", "sender_nae_net_z"] + [f"rec_z__{r}" for r in RECEIVER_RECEPTORS if f"rec_z__{r}" in donor_ct]
        for col in center_cols:
            donor_ct[f"{col}__c"] = donor_ct[col] - donor_ct.groupby(["dataset_id", "donor_id"])[col].transform("mean")

        for ct, ct_df in donor_ct.groupby("cell_type"):
            n_donors = ct_df["donor_id"].nunique()
            n_ds = ct_df["dataset_id"].nunique()
            if n_donors < 3:
                continue

            for axis_name, net_col, synth_col in sender_axes:
                c_col = f"{net_col}__c"
                vals = ct_df[c_col].dropna().to_numpy()
                if len(vals) < 3 or np.std(vals) == 0:
                    continue
                _, pval = stats.ttest_1samp(vals, 0.0, alternative="greater")
                # Check per-dataset replication (mean within-donor centered delta > 0 in >=2 studies)
                rep_ds = 0
                for ds_id, dsub in ct_df.groupby("dataset_id"):
                    if len(dsub) >= 2 and dsub[c_col].mean() > 0:
                        rep_ds += 1
                sender_rows.append(
                    {
                        "organ_system": organ,
                        "cell_type": ct,
                        "lipid_axis": axis_name,
                        "n_donors": int(n_donors),
                        "n_datasets": int(n_ds),
                        "n_replicated_datasets": int(rep_ds),
                        "mean_net_z": float(ct_df[net_col].mean()),
                        "mean_synth_z": float(ct_df[synth_col].mean()),
                        "delta_z": float(np.mean(vals)),
                        "p_value": float(pval),
                    }
                )

            for r in RECEIVER_RECEPTORS:
                rc = f"rec_z__{r}"
                c_col = f"{rc}__c"
                if c_col not in ct_df.columns:
                    continue
                raw_det = ct_df[f"{r}__det"].mean() if f"{r}__det" in ct_df else np.nan
                if np.nan_to_num(raw_det) < 0.01:
                    continue
                vals = ct_df[c_col].dropna().to_numpy()
                if len(vals) < 3 or np.std(vals) == 0:
                    continue
                _, pval = stats.ttest_1samp(vals, 0.0, alternative="greater")
                rep_ds = 0
                for ds_id, dsub in ct_df.groupby("dataset_id"):
                    if len(dsub) >= 2 and dsub[c_col].mean() > 0:
                        rep_ds += 1
                receiver_rows.append(
                    {
                        "organ_system": organ,
                        "receptor": r,
                        "cell_type": ct,
                        "n_donors": int(n_donors),
                        "n_datasets": int(n_ds),
                        "n_replicated_datasets": int(rep_ds),
                        "mean_rec_z": float(ct_df[rc].mean()),
                        "mean_det_frac": float(raw_det),
                        "mean_chaperone_z": float(ct_df["chaperone_score_z"].mean()),
                        "delta_z": float(np.mean(vals)),
                        "p_value": float(pval),
                    }
                )

    s_df = pd.DataFrame(sender_rows)
    r_df = pd.DataFrame(receiver_rows)
    if not s_df.empty:
        s_df["q_value"] = bh_fdr(s_df["p_value"])
        s_df.to_csv(E1_DIR / "engine1_enriched_senders.csv", index=False)
    if not r_df.empty:
        r_df["q_value"] = bh_fdr(r_df["p_value"])
        r_df.to_csv(E1_DIR / "engine1_enriched_receivers.csv", index=False)

    # Pair enriched senders (q<0.05, rep_ds>=2) with enriched receivers (q<0.05, rep_ds>=2) in same organ
    if s_df.empty or r_df.empty:
        return pd.DataFrame()
    s_sig = s_df[(s_df["q_value"] < 0.05) & (s_df["n_replicated_datasets"] >= 2) & (s_df["delta_z"] > 0.25)].copy()
    r_sig = r_df[(r_df["q_value"] < 0.05) & (r_df["n_replicated_datasets"] >= 2) & (r_df["delta_z"] > 0.25)].copy()

    # Check suspension_type (cell vs nucleus) consistency per organ
    susp_ok_sender = {}
    susp_ok_rec = {}
    for organ, grp in healthy.groupby("organ_system"):
        if grp["suspension_type"].nunique() < 2:
            continue
        for susp, sgrp in grp.groupby("suspension_type"):
            dct = sgrp.groupby(["dataset_id", "donor_id", "cell_type"], as_index=False).mean(numeric_only=True)
            for ct, csub in dct.groupby("cell_type"):
                for axis_name, net_col, _ in sender_axes:
                    val = csub[net_col].mean() - dct[net_col].mean()
                    susp_ok_sender.setdefault((organ, ct, axis_name), {})[str(susp)] = float(val)
                for r in RECEIVER_RECEPTORS:
                    rc = f"rec_z__{r}"
                    if rc in dct.columns:
                        val = csub[rc].mean() - dct[rc].mean()
                        susp_ok_rec.setdefault((organ, ct, r), {})[str(susp)] = float(val)

    circuits = s_sig.merge(r_sig, on="organ_system", suffixes=("_sender", "_receiver"))
    circuits["circuit_score"] = circuits["delta_z_sender"] + circuits["delta_z_receiver"]
    circuits["combined_fdr"] = np.maximum(circuits["q_value_sender"], circuits["q_value_receiver"])
    circuits["sender_cell_vs_nuc_consistent"] = [
        all(v > 0 for v in susp_ok_sender.get((r["organ_system"], r["cell_type_sender"], r["lipid_axis"]), {1: 1}).values())
        for _, r in circuits.iterrows()
    ]
    circuits["receiver_cell_vs_nuc_consistent"] = [
        all(v > 0 for v in susp_ok_rec.get((r["organ_system"], r["cell_type_receiver"], r["receptor"]), {1: 1}).values())
        for _, r in circuits.iterrows()
    ]
    circuits = circuits.sort_values(["circuit_score"], ascending=False)
    circuits.to_csv(E1_DIR / "engine1_replicated_circuits.csv", index=False)
    return circuits


def discover_disease_rewiring(df: pd.DataFrame) -> pd.DataFrame:
    """Test how Sender/Receiver scores rewire between normal and disease donors within each organ & cell type."""
    rows = []
    for (organ, disease), dis_df in df[df["disease"] != "normal"].groupby(["organ_system", "disease"]):
        if dis_df["donor_id"].nunique() < 3:
            continue
        norm_df = df[(df["organ_system"] == organ) & (df["disease"] == "normal")]
        if norm_df["donor_id"].nunique() < 3:
            continue

        shared_ds = set(dis_df["dataset_id"]).intersection(set(norm_df["dataset_id"]))
        if shared_ds:
            sub_dis = dis_df[dis_df["dataset_id"].isin(shared_ds)]
            sub_norm = norm_df[norm_df["dataset_id"].isin(shared_ds)]
            design_type = "within_dataset_matched"
        else:
            sub_dis = dis_df
            sub_norm = norm_df
            design_type = "cross_dataset"

        d_ct = sub_dis.groupby(["donor_id", "cell_type"], as_index=False).mean(numeric_only=True)
        n_ct = sub_norm.groupby(["donor_id", "cell_type"], as_index=False).mean(numeric_only=True)

        metrics = ["sender_2ag_net_z", "sender_nae_net_z", "oxidative_shunt_z", "chaperone_score_z"] + [
            f"rec_z__{r}" for r in RECEIVER_RECEPTORS if f"rec_z__{r}" in df.columns
        ]
        common_cts = set(d_ct["cell_type"]).intersection(set(n_ct["cell_type"]))
        for ct in common_cts:
            dfg = d_ct[d_ct["cell_type"] == ct]
            nbg = n_ct[n_ct["cell_type"] == ct]
            if len(dfg) < 3 or len(nbg) < 3:
                continue
            for m in metrics:
                a = dfg[m].dropna().to_numpy()
                b = nbg[m].dropna().to_numpy()
                if len(a) < 3 or len(b) < 3:
                    continue
                det_d, det_n = 1.0, 1.0
                if m.startswith("rec_z__"):
                    gene = m.split("__", 1)[1]
                    if f"{gene}__det" in dfg.columns:
                        det_d = float(dfg[f"{gene}__det"].mean())
                        det_n = float(nbg[f"{gene}__det"].mean())
                _, pval = stats.mannwhitneyu(a, b, alternative="two-sided")
                rows.append(
                    {
                        "organ_system": organ,
                        "disease": disease,
                        "cell_type": ct,
                        "metric": m,
                        "design_type": design_type,
                        "n_disease_donors": int(len(a)),
                        "n_normal_donors": int(len(b)),
                        "mean_disease": float(np.mean(a)),
                        "mean_normal": float(np.mean(b)),
                        "mean_det_disease": det_d,
                        "mean_det_normal": det_n,
                        "delta_disease_minus_normal": float(np.mean(a) - np.mean(b)),
                        "p_value": float(pval),
                    }
                )

    rw = pd.DataFrame(rows)
    if not rw.empty:
        rw["q_value"] = bh_fdr(rw["p_value"])
        rw["strict_pass"] = (
            (rw["q_value"] < 0.05)
            & (rw["delta_disease_minus_normal"].abs() >= 0.25)
            & (np.maximum(rw["mean_det_disease"], rw["mean_det_normal"]) >= 0.03)
        )
        rw = rw.sort_values(["q_value", "p_value"])
        rw.to_csv(E1_DIR / "engine1_disease_rewiring.csv", index=False)
    return rw


def main():
    t0 = time.time()
    pb = pd.read_parquet(E1_DIR / "all_11_organs_pseudobulk.parquet")
    scored = compute_sender_receiver_scores(pb)
    scored.to_parquet(E1_DIR / "all_11_organs_scored_pseudobulk.parquet", index=False)

    circuits = discover_healthy_circuits(scored)
    rewiring = discover_disease_rewiring(scored)

    print(f"Scored pseudobulks: {len(scored):,} across {scored['organ_system'].nunique()} organ systems")
    print(f"Replicated healthy circuits (q<0.05, >=2 studies): {len(circuits):,}")
    if not circuits.empty:
        print(circuits.head(20)[["organ_system", "cell_type_sender", "lipid_axis", "cell_type_receiver", "receptor", "circuit_score", "combined_fdr"]].to_string(index=False))
    print(f"Disease rewiring tests: {len(rewiring):,}; significant q<0.05: {int((rewiring['q_value'] < 0.05).sum()) if not rewiring.empty else 0}")
    if not rewiring.empty:
        sig_rw = rewiring[(rewiring["q_value"] < 0.05) & (rewiring["design_type"] == "within_dataset_matched")]
        print(f"Within-dataset matched significant rewiring (q<0.05): {len(sig_rw)}")
        print(sig_rw.head(20)[["organ_system", "disease", "cell_type", "metric", "delta_disease_minus_normal", "q_value"]].to_string(index=False))
    print(f"Engine 1B analysis complete in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
