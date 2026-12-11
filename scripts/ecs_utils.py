"""Shared statistical, pseudobulk, and API utility functions for the ECS discovery pipeline."""

from __future__ import annotations

import time
from typing import Any, Dict, Iterable, List, Optional, Tuple

import numpy as np
import pandas as pd
import requests
from scipy import sparse, stats
from statsmodels.stats.multitest import multipletests


def safe_get_json(
    url: str,
    params: Optional[Dict[str, Any]] = None,
    headers: Optional[Dict[str, str]] = None,
    retries: int = 4,
    timeout: int = 30,
) -> Any:
    """HTTP GET returning parsed JSON with exponential backoff."""
    hdrs = {"Accept": "application/json", "User-Agent": "HumanECSDiscovery/1.0"}
    if headers:
        hdrs.update(headers)
    last_err = None
    for attempt in range(retries):
        try:
            resp = requests.get(url, params=params, headers=hdrs, timeout=timeout)
            if resp.status_code in (429, 500, 502, 503, 504):
                time.sleep(1.5 * (2**attempt))
                continue
            resp.raise_for_status()
            return resp.json()
        except Exception as exc:
            last_err = exc
            time.sleep(1.5 * (2**attempt))
    raise RuntimeError(f"GET failed after {retries} attempts for {url}: {last_err}")


def safe_post_json(
    url: str,
    payload: Dict[str, Any],
    headers: Optional[Dict[str, str]] = None,
    retries: int = 4,
    timeout: int = 30,
) -> Any:
    """HTTP POST returning parsed JSON with exponential backoff."""
    hdrs = {"Content-Type": "application/json", "Accept": "application/json", "User-Agent": "HumanECSDiscovery/1.0"}
    if headers:
        hdrs.update(headers)
    last_err = None
    for attempt in range(retries):
        try:
            resp = requests.post(url, json=payload, headers=hdrs, timeout=timeout)
            if resp.status_code in (429, 500, 502, 503, 504):
                time.sleep(1.5 * (2**attempt))
                continue
            resp.raise_for_status()
            return resp.json()
        except Exception as exc:
            last_err = exc
            time.sleep(1.5 * (2**attempt))
    raise RuntimeError(f"POST failed after {retries} attempts for {url}: {last_err}")


def bh_fdr(pvals: Iterable[float]) -> np.ndarray:
    """Compute Benjamini-Hochberg FDR q-values, preserving NaNs."""
    arr = np.asarray(list(pvals), dtype=float)
    qvals = np.full_like(arr, np.nan)
    valid = np.isfinite(arr)
    if valid.sum() > 0:
        _, q, _, _ = multipletests(arr[valid], method="fdr_bh")
        qvals[valid] = q
    return qvals


def compute_log1p_cpm(X: sparse.spmatrix | np.ndarray, total_counts: np.ndarray) -> np.ndarray:
    """Normalize raw gene counts (cells x selected_genes) to log1p(CPM) using whole-cell library size."""
    if sparse.issparse(X):
        X_dense = X.toarray().astype(np.float64)
    else:
        X_dense = np.asarray(X, dtype=np.float64)
    denom = np.maximum(np.asarray(total_counts, dtype=np.float64), 1.0)[:, None]
    return np.log1p((X_dense / denom) * 1e4)


def zscore_within_group(df: pd.DataFrame, cols: List[str], group_col: str) -> pd.DataFrame:
    """Z-score columns within groups (e.g. dataset_id or organ) to mitigate batch scaling."""
    out = pd.DataFrame(index=df.index)
    for c in cols:
        grp_mean = df.groupby(group_col, observed=True)[c].transform("mean")
        grp_std = df.groupby(group_col, observed=True)[c].transform("std").replace(0.0, np.nan)
        out[c] = ((df[c] - grp_mean) / grp_std).fillna(0.0)
    return out


def pseudobulk_by_donor_celltype(
    obs: pd.DataFrame,
    expr_df: pd.DataFrame,
    group_cols: List[str],
    min_cells: int = 20,
) -> pd.DataFrame:
    """Aggregate cell-level log1p(CP10k) and detection fractions to pseudobulk donor-celltype units."""
    joined = pd.concat([obs[group_cols].reset_index(drop=True), expr_df.reset_index(drop=True)], axis=1)
    gene_cols = list(expr_df.columns)
    counts = joined.groupby(group_cols, observed=True).size().rename("n_cells")
    valid_idx = counts[counts >= min_cells].index

    mean_expr = joined.groupby(group_cols, observed=True)[gene_cols].mean().loc[valid_idx]
    det_frac = (joined[gene_cols] > 0).groupby([joined[c] for c in group_cols], observed=True).mean().loc[valid_idx]
    det_frac.columns = [f"{c}__det" for c in gene_cols]

    pb = pd.concat([counts.loc[valid_idx], mean_expr, det_frac], axis=1).reset_index()
    return pb


def residualize_matrix(Y: np.ndarray, covariates: np.ndarray) -> np.ndarray:
    """OLS residualization of Y (n x p) on design covariates (n x k) including intercept."""
    if covariates.ndim == 1:
        covariates = covariates[:, None]
    X = np.column_stack([np.ones(covariates.shape[0]), covariates])
    beta, _, _, _ = np.linalg.lstsq(X, Y, rcond=None)
    return Y - X @ beta


def partial_spearman_against_panel(
    mat_df: pd.DataFrame,
    target_genes: List[str],
    covariates_df: pd.DataFrame,
) -> pd.DataFrame:
    """Compute Spearman correlations after rank-transform + OLS covariate residualization."""
    available_targets = [g for g in target_genes if g in mat_df.columns]
    if not available_targets or mat_df.shape[0] < 15:
        return pd.DataFrame()

    # Rank-transform expression matrix across samples, then residualize covariates
    ranked = mat_df.rank(axis=0, method="average").to_numpy(dtype=np.float64)
    cov_num = pd.get_dummies(covariates_df, drop_first=True, dtype=float).to_numpy(dtype=float)
    res = residualize_matrix(ranked, cov_num) if cov_num.shape[1] > 0 else ranked - ranked.mean(axis=0)

    norms = np.linalg.norm(res, axis=0)
    norms[norms == 0] = np.nan
    res_norm = res / norms[None, :]

    gene_names = list(mat_df.columns)
    gene_idx = {g: i for i, g in enumerate(gene_names)}
    t_indices = [gene_idx[g] for g in available_targets]

    # Matrix multiply gives Pearson correlation of residualized ranks (= partial Spearman)
    corr_mat = res_norm.T @ res_norm[:, t_indices]  # (n_all_genes x n_targets)
    n_samples = mat_df.shape[0]
    df_eff = max(n_samples - cov_num.shape[1] - 2, 3)

    rows = []
    for j, t_gene in enumerate(available_targets):
        r_vals = corr_mat[:, j]
        t_stats = r_vals * np.sqrt(df_eff / np.maximum(1.0 - r_vals**2, 1e-12))
        p_vals = 2.0 * stats.t.sf(np.abs(t_stats), df=df_eff)
        for i, cand_gene in enumerate(gene_names):
            if cand_gene == t_gene or not np.isfinite(r_vals[i]):
                continue
            rows.append(
                {
                    "ecs_bait_gene": t_gene,
                    "candidate_gene": cand_gene,
                    "partial_r": float(r_vals[i]),
                    "p_value": float(p_vals[i]),
                    "n_samples": int(n_samples),
                }
            )
    out = pd.DataFrame(rows)
    if not out.empty:
        out["q_value"] = bh_fdr(out["p_value"])
    return out


def query_europepmc_and_pubmed(terms: List[str]) -> Dict[str, Any]:
    """Run automated novelty counts on Europe PMC and NCBI PubMed."""
    # Europe PMC full-text/abstract query
    epmc_query = " AND ".join(f'"{t}"' for t in terms)
    epmc = safe_get_json(
        "https://www.ebi.ac.uk/europepmc/webservices/rest/search",
        params={"query": epmc_query, "format": "json", "pageSize": 5, "resultType": "lite"},
    )
    epmc_hits = int(epmc.get("hitCount", 0))
    epmc_pmids = [
        r.get("pmid") or r.get("id")
        for r in epmc.get("resultList", {}).get("result", [])
        if r.get("pmid") or r.get("id")
    ]

    # PubMed E-utilities query
    pm_query = " AND ".join(f"{t}[Title/Abstract]" for t in terms)
    time.sleep(0.35)  # Respect NCBI 3 req/s rate limit without API key
    pm = safe_get_json(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
        params={"db": "pubmed", "term": pm_query, "retmode": "json", "retmax": 5},
    )
    esr = pm.get("esearchresult", {})
    pm_hits = int(esr.get("count", 0))
    pm_ids = esr.get("idlist", [])

    return {
        "query_terms": terms,
        "europepmc_query": epmc_query,
        "europepmc_hit_count": epmc_hits,
        "europepmc_sample_ids": epmc_pmids,
        "pubmed_query": pm_query,
        "pubmed_hit_count": pm_hits,
        "pubmed_sample_ids": pm_ids,
    }
