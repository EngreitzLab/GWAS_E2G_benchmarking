"""Prepare the filtered AG2 consensus release for the matched GWAS panel."""
import argparse
import gzip
from pathlib import Path

import polars as pl

from prepare_models import panel, write


# CL identifiers within bone marrow or blood. Reuse reflects limited resolution.
MARROW = {
    "B1_B": "0000819", "CD14_pos_Mono": "0001054", "CD16_pos_Mono": "0002396",
    "CD4_pos_T_activated": "0000896", "CD4_pos_T_naive": "0000895",
    "CD8_pos_T": "0000906", "CD8_pos_T_naive": "0000900",
    "Erythroblast": "0000765", "ILC": "0001065", "NK": "0000623",
    "Naive_CD20_pos_B": "0000788", "Normoblast": "0000552",
    "Plasma_cell": "0000786", "Proerythroblast": "0000547", "Transitional_B": "0000818",
}
BLOOD = {
    "11_CD14.Mono.1": "0001054", "12_CD14.Mono.2": "0001054",
    "13_CD16.Mono": "0002396", "17_B": "0000236", "20_CD4.N1": "0000895",
    "22_CD4.M": "0000904", "24_CD8.CM": "0000907", "25_NK": "0000623",
}
CONDITIONS = {
    **{f"BMMC22_{k}": f"UBERON:0002371_CL:{v}" for k, v in MARROW.items()},
    **{f"PBMC_{k}": f"UBERON:0000178_CL:{v}" for k, v in BLOOD.items()},
}
PROXIES = {
    "BMMC22_CD8_pos_T": "activated CD8",
    "BMMC22_Normoblast": "orthochromatic erythroblast",
    "PBMC_22_CD4.M": "central memory CD4",
    "PBMC_11_CD14.Mono.1": "pooled CD14",
    "PBMC_12_CD14.Mono.2": "pooled CD14",
}


def export(source, destination):
    samples = panel("blood")[1]
    if set(samples) != set(CONDITIONS):
        raise ValueError("Update mapping for changed blood panel")
    keys = ["chr", "start", "end", "TargetGene"]
    data = (pl.scan_parquet(source)
            .filter(pl.col("condition").cast(pl.String).is_in(list(set(CONDITIONS.values()))))
            .select("condition", "biosample_name", chr="chromosome", start="enhancer_start",
                    end="enhancer_end", TargetGene="gene_name", gradient_score="gradient_score")
            .with_columns(pl.col("condition", "biosample_name", "chr", "TargetGene").cast(pl.String))
            .collect())
    missing = set(CONDITIONS.values()) - set(data["condition"])
    if missing:
        raise ValueError(f"Missing AG2 conditions: {sorted(missing)}")
    if (any(data.null_count().row(0)) or not data["gradient_score"].is_finite().all()
            or data["gradient_score"].min() < 0 or data["start"].min() < 0
            or (data["end"] <= data["start"]).any()
            or not data["chr"].str.starts_with("chr").all()
            or data["TargetGene"].str.contains(r"^$|\s").any()):
        raise ValueError("Invalid AG2 intervals, genes or scores")
    parts = data.partition_by("condition", as_dict=True)
    destination.mkdir(parents=True, exist_ok=False)
    manifest = []
    for sample in samples:
        condition = CONDITIONS[sample]
        part = parts[(condition,)]
        name = part["biosample_name"].unique().item()
        pairs = part.group_by(keys).agg(pl.col("gradient_score").max()).sort(keys)
        with gzip.open(destination / f"{sample}.tsv.gz", "wb") as stream:
            stream.write(pairs.write_csv(separator="\t").encode())
        manifest.append(dict(sample=sample, condition=condition, name=name,
                             proxy=PROXIES.get(sample, ""), rows=len(part), pairs=len(pairs)))
    write(destination / "mapping.tsv", manifest)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    export(args.source, args.destination)
