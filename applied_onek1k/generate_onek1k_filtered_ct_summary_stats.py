import pandas as pd

meta = pd.read_csv("cell_meta.csv", index_col=0)
summary = (
    meta.groupby(["celltype", "individual"]).size()
    .groupby("celltype")
    .agg(n_individuals="count", mean_cells_per_donor="mean",
         median_cells_per_donor="median", total_cells="sum")
)

by_size = summary.sort_values("total_cells", ascending=False)
by_size["total_cells"].to_csv("analysis/onek1k_cell_counts.csv", header=False)
by_size["n_individuals"].to_csv("analysis/onek1k_ind_per_ct.csv", header=False)
by_size["mean_cells_per_donor"].to_csv("analysis/onek1k_cells_per_ind.csv", header=False)

keep = summary[(summary["mean_cells_per_donor"] >= 5) & (summary["n_individuals"] >= 800)].copy()
keep["celltype"] = keep.index
keep.to_csv("onek1k_filtered_cts_summary_stats.csv", index=False)