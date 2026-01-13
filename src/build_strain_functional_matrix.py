#!/usr/bin/env python3
"""
Build a single strain × functional module matrix with one row per strain.

The matrix is assembled by left-joining optional modality tables onto a required
strain metadata backbone. Column prefixes enforce non-overlapping namespaces:
    - Genome modules: gm__
    - Metabolite modules: mm__
    - Immune modules: im__
    - BGC class counts: already prefixed (bgc_class__)

Inputs (TSV):
    --strain-metadata (required): one row per strain_id; metadata columns kept raw
    --genome-modules: module scores, columns renamed with gm__*
    --metabolite-modules: optional scores, columns renamed with mm__*
    --immune-modules: optional scores, columns renamed with im__*
    --bgc-class-counts: optional strain-level BGC class counts (already prefixed)

Output (TSV):
    One row per strain with columns ordered as:
        strain_id, metadata cols, gm__*, mm__*, im__*, bgc_class__*
"""
from __future__ import annotations

import argparse
import os
from typing import Dict, Iterable, List, Optional

import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--strain-metadata", required=True, help="Strain metadata TSV with one row per strain_id")
    parser.add_argument("--genome-modules", required=False, help="Genome module scores TSV (will be prefixed gm__)")
    parser.add_argument("--metabolite-modules", required=False, help="Metabolite module scores TSV (prefixed mm__)")
    parser.add_argument("--immune-modules", required=False, help="Immune module scores TSV (prefixed im__)")
    parser.add_argument("--bgc-class-counts", required=False, help="Strain-level BGC class counts TSV (already bgc_class__ prefixed)")
    parser.add_argument("--out", required=True, help="Output TSV path")
    return parser.parse_args()


def normalize_strain_ids(df: pd.DataFrame, label: str) -> pd.DataFrame:
    if "strain_id" not in df.columns:
        if "strain" in df.columns:
            df = df.rename(columns={"strain": "strain_id"})
        else:
            df = df.rename(columns={df.columns[0]: "strain_id"})
    df["strain_id"] = df["strain_id"].astype(str).str.strip()
    missing = df["strain_id"].eq("").sum()
    if missing:
        raise ValueError(f"{label} table has {missing} empty strain_id values.")
    if not df["strain_id"].is_unique:
        raise ValueError(f"{label} table contains duplicate strain_id values.")
    df = df.drop_duplicates(subset=["strain_id"])
    return df


def load_table(path: str, label: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    return normalize_strain_ids(df, label)


def maybe_load_prefixed_table(path: Optional[str], label: str, prefix: str) -> Optional[pd.DataFrame]:
    if not path or not os.path.exists(path):
        return None
    df = load_table(path, label)
    feature_cols = [c for c in df.columns if c != "strain_id"]
    df = df.rename(columns={c: c if c.startswith(prefix) else f"{prefix}{c}" for c in feature_cols})
    return df.set_index("strain_id")


def maybe_load_bgc_counts(path: Optional[str]) -> Optional[pd.DataFrame]:
    if not path or not os.path.exists(path):
        return None
    df = load_table(path, "bgc_class_counts")
    return df.set_index("strain_id")


BUTYRATE_ROUTE_DEF = {
    "global_id": "SCFA_butyrate_biosynthesis",
    "routes": {
        "acetylCoA": "SCFA_butyrate_acetylCoA",
        "lysine": "SCFA_butyrate_lysine",
        "glutarate": "SCFA_butyrate_glutarate",
        "4Ab": "SCFA_butyrate_4Ab",
    },
    "present_threshold": 0.6,
}

PROPIONATE_ROUTE_DEF = {
    "global_id": "SCFA_propionate_biosynthesis",
    "routes": {
        "succinate": "SCFA_propionate_succinate_route",
        "bacteroides_succinate": "SCFA_propionate_bacteroides_succinate_route",
        "acrylate": "SCFA_propionate_acrylate_route",
        "propanediol": "SCFA_propionate_propanediol_route",
    },
}

ACETATE_ROUTE_DEF = {
    "global_id": "SCFA_acetate_biosynthesis",
    "routes": {
        "pta_ack": "SCFA_acetate_acetylCoA_PtaAck",
        "pyruvate_oxidase": "SCFA_acetate_pyruvateOxidase",
        "wood_ljungdahl": "SCFA_acetate_WoodLjungdahl",
    },
}

HISTAMINE_ROUTE_DEF = {
    "global_id": "Histamine_biosynthesis",
    "routes": {
        "simple": "Histamine_biosynthesis_simple",
        "histArg_threeComponent": "Histamine_biosynthesis_histArg_threeComponent_routeC",
    },
}

TMA_ROUTE_DEF = {
    "global_id": "TMA_biosynthesis",
    "routes": {
        "choline": "TMA_choline_CutC",
        "betaine": "TMA_betaine_Grd",
        "carnitine": "TMA_carnitine_CntAB",
    },
}


def aggregate_route(df_modules: pd.DataFrame, route_def: Dict) -> pd.DataFrame:
    """
    Given module scores indexed by strain (unprefixed module IDs), compute:
      - <global_id>_score (best route score)
      - <global_id>_present (1 if any route has required_fraction == 1.0)
    """
    routes = route_def["routes"]
    idx = df_modules.index
    route_scores = pd.DataFrame(0.0, index=idx, columns=routes.keys())
    route_essential = pd.DataFrame(0.0, index=idx, columns=routes.keys())
    for route_id, module_id in routes.items():
        if module_id in df_modules.columns:
            route_scores[route_id] = df_modules[module_id]
        req_col = f"{module_id}__required_fraction"
        if req_col in df_modules.columns:
            route_essential[route_id] = df_modules[req_col].fillna(0.0)
    best_route_score = route_scores.max(axis=1, skipna=True).fillna(0.0)
    best_required_fraction = route_essential.max(axis=1, skipna=True).fillna(0.0)
    present = (best_required_fraction >= 1.0).astype(int)
    global_id = route_def["global_id"]
    return pd.DataFrame(
        {
            f"{global_id}_score": best_route_score,
            f"{global_id}_present": present,
        },
        index=idx,
    )


def filter_genome_columns(genome_df: Optional[pd.DataFrame]) -> Optional[pd.DataFrame]:
    """
    Drop confidence columns and route-level columns from the genome module table
    before joining into the final matrix. Aggregated score/present are kept.
    """
    if genome_df is None:
        return None
    df = genome_df.copy()
    confidence_cols = [c for c in df.columns if c.endswith("__confidence")]
    df = df.drop(columns=confidence_cols, errors="ignore")

    drop_cols = [
        "gm__SCFA_butyrate_4Ab",
        "gm__SCFA_butyrate_4Ab__required_fraction",
        "gm__SCFA_butyrate_acetylCoA",
        "gm__SCFA_butyrate_acetylCoA__required_fraction",
        "gm__SCFA_butyrate_glutarate",
        "gm__SCFA_butyrate_glutarate__required_fraction",
        "gm__SCFA_butyrate_lysine",
        "gm__SCFA_butyrate_lysine__required_fraction",
        "gm__SCFA_butyrate_biosynthesis",
        "gm__SCFA_butyrate_biosynthesis__confidence",
        "gm__SCFA_butyrate_biosynthesis__required_fraction",
        "gm__SCFA_propionate_succinate_route",
        "gm__SCFA_propionate_succinate_route__required_fraction",
        "gm__SCFA_propionate_bacteroides_succinate_route",
        "gm__SCFA_propionate_bacteroides_succinate_route__required_fraction",
        "gm__SCFA_propionate_acrylate_route",
        "gm__SCFA_propionate_acrylate_route__required_fraction",
        "gm__SCFA_propionate_propanediol_route",
        "gm__SCFA_propionate_propanediol_route__required_fraction",
        "gm__SCFA_acetate_acetylCoA_PtaAck",
        "gm__SCFA_acetate_acetylCoA_PtaAck__required_fraction",
        "gm__SCFA_acetate_pyruvateOxidase",
        "gm__SCFA_acetate_pyruvateOxidase__required_fraction",
        "gm__SCFA_acetate_WoodLjungdahl",
        "gm__SCFA_acetate_WoodLjungdahl__required_fraction",
        "gm__Indole_IPA",
        "gm__Indole_IPA__required_fraction",
        "gm__Indole_IAld_IAA",
        "gm__Indole_IAld_IAA__required_fraction",
        "gm__Indole_tryptamine",
        "gm__Indole_tryptamine__required_fraction",
        "gm__Indole_skatole",
        "gm__Indole_skatole__required_fraction",
        "gm__Polyamine_spermidine_CAS",
        "gm__Polyamine_spermidine_CAS__required_fraction",
        "gm__Polyamine_spermidine_CAS_present",
        "gm__Polyamine_spermidine_ADC",
        "gm__Polyamine_spermidine_ADC__required_fraction",
        "gm__Polyamine_spermidine_ADC_present",
        "gm__Polyamine_spermidine_ODC",
        "gm__Polyamine_spermidine_ODC__required_fraction",
        "gm__Polyamine_spermidine_ODC_present",
        "gm__Polyamine_putrescine_AGMAT",
        "gm__Polyamine_putrescine_AGMAT__required_fraction",
        "gm__Polyamine_putrescine_AGMAT_present",
        "gm__Polyamine_putrescine_AGDI",
        "gm__Polyamine_putrescine_AGDI__required_fraction",
        "gm__Polyamine_putrescine_AGDI_present",
        "gm__Polyamine_putrescine_ODC",
        "gm__Polyamine_putrescine_ODC__required_fraction",
        "gm__Polyamine_putrescine_ODC_present",
        "gm__Polyamine_spermidine_CAS_score",
        "gm__Polyamine_spermidine_ADC_score",
        "gm__Polyamine_spermidine_ODC_score",
        "gm__Polyamine_putrescine_AGMAT_score",
        "gm__Polyamine_putrescine_AGDI_score",
        "gm__Polyamine_putrescine_ODC_score",
        "gm__Polyamine_biosynthesis",
        "gm__Polyamine_biosynthesis__required_fraction",
        "gm__Polyamine_biosynthesis__confidence",
        "gm__Bile_secondary_7a_bai_routeA",
        "gm__Bile_secondary_7a_bai_routeA__required_fraction",
        "gm__Bile_secondary_7a_bai_routeA_present",
        "gm__Bile_secondary_7b_bai_routeB",
        "gm__Bile_secondary_7b_bai_routeB__required_fraction",
        "gm__Bile_secondary_7b_bai_routeB_present",
        "gm__Bile_secondary_UDCA_epimerization_routeC",
        "gm__Bile_secondary_UDCA_epimerization_routeC__required_fraction",
        "gm__Bile_secondary_UDCA_epimerization_routeC_present",
        "gm__Histamine_biosynthesis_simple",
        "gm__Histamine_biosynthesis_simple__required_fraction",
        "gm__Histamine_biosynthesis_simple_score",
        "gm__Histamine_biosynthesis_histArg_threeComponent_routeC",
        "gm__Histamine_biosynthesis_histArg_threeComponent_routeC__required_fraction",
        "gm__Histamine_biosynthesis_histArg_threeComponent_routeC_score",
        "gm__TMA_choline_CutC",
        "gm__TMA_choline_CutC__required_fraction",
        "gm__TMA_choline_CutC_score",
        "gm__TMA_betaine_Grd",
        "gm__TMA_betaine_Grd__required_fraction",
        "gm__TMA_betaine_Grd_score",
        "gm__TMA_carnitine_CntAB",
        "gm__TMA_carnitine_CntAB__required_fraction",
        "gm__TMA_carnitine_CntAB_score",
        "gm__TMA_TMAO_reduction",
        "gm__TMA_TMAO_reduction__required_fraction",
        "gm__TMA_biosynthesis__required_fraction",
        "gm__TMAO_reduction__required_fraction",
    ]
    df = df.drop(columns=drop_cols, errors="ignore")
    return df


def order_columns(df: pd.DataFrame, metadata_cols: Iterable[str]) -> List[str]:
    gm_cols = sorted([c for c in df.columns if c.startswith("gm__")])
    mm_cols = sorted([c for c in df.columns if c.startswith("mm__")])
    im_cols = sorted([c for c in df.columns if c.startswith("im__")])
    bgc_cols = sorted([c for c in df.columns if c.startswith("bgc_class__")])
    return ["strain_id"] + list(metadata_cols) + gm_cols + mm_cols + im_cols + bgc_cols


def main():
    args = parse_args()
    metadata = load_table(args.strain_metadata, "metadata").set_index("strain_id")
    if not metadata.index.is_unique:
        raise ValueError("Metadata strain_id values must be unique.")

    genome_df = maybe_load_prefixed_table(args.genome_modules, "genome modules", "gm__")
    metabolite_df = maybe_load_prefixed_table(args.metabolite_modules, "metabolite modules", "mm__")
    immune_df = maybe_load_prefixed_table(args.immune_modules, "immune modules", "im__")
    bgc_df = maybe_load_bgc_counts(args.bgc_class_counts)

    # Compute butyrate route aggregate from unprefixed module scores.
    if args.genome_modules and os.path.exists(args.genome_modules):
        raw_genome = load_table(args.genome_modules, "genome modules").set_index("strain_id")
        agg_frames = []
        for route_def in (BUTYRATE_ROUTE_DEF, PROPIONATE_ROUTE_DEF, TMA_ROUTE_DEF, HISTAMINE_ROUTE_DEF):
            agg_id = route_def["global_id"]
            if agg_id not in raw_genome.columns:
                agg_frames.append(aggregate_route(raw_genome, route_def))
        if agg_frames:
            agg_combined = pd.concat(agg_frames, axis=1)
            agg_prefixed = agg_combined.rename(columns={c: f"gm__{c}" for c in agg_combined.columns})
            if genome_df is None:
                genome_df = agg_prefixed
            else:
                genome_df = genome_df.join(agg_prefixed, how="left")

    # Normalize aggregated score column names (ensure *_score suffix for aggregates present in input).
    if genome_df is not None:
        agg_ids = [
            "SCFA_butyrate_biosynthesis",
            "SCFA_propionate_biosynthesis",
            "SCFA_acetate_biosynthesis",
            "Indole_AhR",
            "Bile_BSH_primary_deconjugation",
            "Polyamine_spermidine_biosynthesis",
            "Polyamine_putrescine_biosynthesis",
            "Bile_secondary_7deoxy_biosynthesis",
            "Bile_secondary_UDCA_biosynthesis",
            "Histamine_biosynthesis",
            "TMA_biosynthesis",
        ]
        rename_map = {f"gm__{aid}": f"gm__{aid}_score" for aid in agg_ids if f"gm__{aid}" in genome_df.columns}
        for base in ("Indole_TnaA", "Indole_skatole",
                     "Polyamine_spermidine_CAS", "Polyamine_spermidine_ADC", "Polyamine_spermidine_ODC",
                     "Polyamine_putrescine_AGMAT", "Polyamine_putrescine_AGDI", "Polyamine_putrescine_ODC"):
            if f"gm__{base}" in genome_df.columns:
                rename_map[f"gm__{base}"] = f"gm__{base}_score"
        for base in ("Histamine_biosynthesis_simple", "Histamine_biosynthesis_histArg_threeComponent_routeC"):
            col = f"gm__{base}"
            if col in genome_df.columns:
                rename_map[col] = f"{col}_score"
        if "gm__Bile_BSH_primary_routeA" in genome_df.columns:
            rename_map["gm__Bile_BSH_primary_routeA"] = "gm__Bile_BSH_primary_routeA_score"
        genome_df = genome_df.rename(columns=rename_map)

    if genome_df is not None:
        # Derive aggregated TMA biosynthesis features across choline/betaine/carnitine routes.
        tma_req_cols = [c for c in ("gm__TMA_choline_CutC__required_fraction", "gm__TMA_betaine_Grd__required_fraction", "gm__TMA_carnitine_CntAB__required_fraction") if c in genome_df.columns]
        best_req = genome_df[tma_req_cols].max(axis=1, skipna=True).fillna(0.0) if tma_req_cols else pd.Series(0.0, index=genome_df.index)
        genome_df["gm__TMA_biosynthesis_score"] = best_req
        genome_df["gm__TMA_biosynthesis_present"] = (best_req >= 1.0).astype(int)
        if "gm__TMAO_reduction_present" not in genome_df.columns and "gm__TMAO_reduction__required_fraction" in genome_df.columns:
            genome_df["gm__TMAO_reduction_present"] = (genome_df["gm__TMAO_reduction__required_fraction"] >= 1.0).astype(int)

    # Compute polyamine aggregates before dropping route-level columns.
    genome_df = filter_genome_columns(genome_df)

    merged = metadata
    for table in (genome_df, metabolite_df, immune_df, bgc_df):
        if table is not None:
            merged = merged.join(table, how="left")
            if not merged.index.is_unique:
                raise ValueError("Join introduced duplicate strain_id values; check input tables for duplicates.")

    merged = merged.reset_index()
    metadata_cols = [c for c in merged.columns if c not in {"strain_id"} and not c.startswith(("gm__", "mm__", "im__", "bgc_class__"))]
    ordered_cols = order_columns(merged, metadata_cols)
    merged = merged.reindex(columns=ordered_cols)

    if merged.shape[0] != metadata.shape[0]:
        raise ValueError("Output row count does not match metadata strains; join likely misbehaved.")

    # Derive simple present flags for single-route modules with required_fraction.
    rf_cols = [c for c in merged.columns if c.endswith("__required_fraction")]
    single_prefixes = (
        "gm__Indole_TnaA",
        "gm__Indole_skatole",
        "gm__Bile_BSH_primary_routeA",
        "gm__Polyamine_spermidine_CAS",
        "gm__Polyamine_spermidine_ADC",
        "gm__Polyamine_spermidine_ODC",
        "gm__Polyamine_putrescine_AGMAT",
        "gm__Polyamine_putrescine_AGDI",
        "gm__Polyamine_putrescine_ODC",
        "gm__TMAO_reduction",
    )
    for col in rf_cols:
        base = col.replace("__required_fraction", "")
        present_col = f"{base}_present"
        if present_col not in merged.columns and base.startswith(single_prefixes):
            merged[present_col] = (merged[col] >= 1.0).astype(int)

    # For the primary bile deconjugation aggregate, mirror the single route if aggregate present is missing.
    if "gm__Bile_BSH_primary_deconjugation_present" not in merged.columns:
        if "gm__Bile_BSH_primary_routeA_present" in merged.columns:
            merged["gm__Bile_BSH_primary_deconjugation_present"] = merged["gm__Bile_BSH_primary_routeA_present"]
        if "gm__Bile_BSH_primary_routeA_score" in merged.columns and "gm__Bile_BSH_primary_deconjugation_score" not in merged.columns:
            merged["gm__Bile_BSH_primary_deconjugation_score"] = merged["gm__Bile_BSH_primary_routeA_score"]

    # Aggregated polyamine features: max over route scores/present.
    def aggregate_polyamine(prefix: str, routes):
        score_cols = [f"gm__{r}_score" for r in routes if f"gm__{r}_score" in merged.columns]
        present_cols = [f"gm__{r}_present" for r in routes if f"gm__{r}_present" in merged.columns]
        if score_cols:
            merged[f"gm__{prefix}_biosynthesis_score"] = merged[score_cols].max(axis=1)
        if present_cols:
            merged[f"gm__{prefix}_biosynthesis_present"] = (merged[present_cols].max(axis=1) >= 1).astype(int)

    aggregate_polyamine("Polyamine_spermidine", ["Polyamine_spermidine_CAS", "Polyamine_spermidine_ADC", "Polyamine_spermidine_ODC"])
    aggregate_polyamine("Polyamine_putrescine", ["Polyamine_putrescine_AGMAT", "Polyamine_putrescine_AGDI", "Polyamine_putrescine_ODC"])

    # Cast gm__ columns: present as int, scores/required_fraction as float for consistency.
    gm_cols = [c for c in merged.columns if c.startswith("gm__")]
    for col in gm_cols:
        if col.endswith("_present"):
            merged[col] = merged[col].astype("int64")
        else:
            merged[col] = merged[col].astype("float64")

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    merged.to_csv(args.out, sep="\t", index=False)
    print(f"[build_strain_functional_matrix] {merged.shape[0]} strains, {merged.shape[1]} columns -> {args.out}")


if __name__ == "__main__":
    main()
