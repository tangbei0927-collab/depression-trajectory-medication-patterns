"""
Network Pharmacology Workflow
=============================
This script documents the computational steps for network pharmacological
analysis linking GABA+SSRIs combination targets to depression-related genes.

NOTE: Parts of this analysis (PPI visualization in Cytoscape, Venn diagram
construction, GO/KEGG enrichment visualization) were performed using web-based
interfaces (STRING, Venny, Cytoscape) and are described as workflow steps below.

Inputs:  Drug target lists (from DrugBank), depression gene lists (from OMIM,
         TTD, GeneCards)
Outputs: intersecting_targets.csv, network_edges.csv
"""

import csv
import pandas as pd
from collections import defaultdict

# -----------------------------------------------------------------------------
# STEP 1: Drug Target Acquisition (DrugBank)
# -----------------------------------------------------------------------------
# In the original analysis, therapeutic targets for the 6 SSRIs and 9 GABAergic
# agents were queried through the DrugBank database (https://www.drugbank.ca/)
# using the bioservices Python package or web interface.
#
# Example code for programmatic access (requires free DrugBank account):
#   from bioservices import DrugBank
#   drugbank = DrugBank(username="YOUR_EMAIL", password="YOUR_PASSWORD")
#   drug = drugbank.drug("DB01104")
#   targets = drug.get("targets", [])
#
# For reproducibility, we provide the DrugBank IDs used in this study:

DRUG_IDS = {
    # SSRIs
    "sertraline": "DB01104",
    "paroxetine": "DB00715",
    "fluoxetine": "DB00472",
    "citalopram": "DB00215",
    "fluvoxamine": "DB00176",
    "vortioxetine": "DB09068",
    # GABAergic agents
    "zolpidem": "DB00425",
    "zopiclone": "DB01198",
    "valproate": "DB00313",
    "alprazolam": "DB00404",
    "estazolam": "DB01215",
    "diazepam": "DB00829",
    "lorazepam": "DB00186",
    "clonazepam": "DB01068",
    "oxazepam": "DB01443",
}

# The resulting target external identifiers (e.g., UniProt IDs) were saved
# as a CSV file for downstream analysis.


def load_drug_targets(filepath="data/drug_targets.csv"):
    """Load DrugBank-derived target list."""
    df = pd.read_csv(filepath)
    return df


# -----------------------------------------------------------------------------
# STEP 2: Disease Target Collection
# -----------------------------------------------------------------------------
# Depression-associated genes were collected using the keywords "depression"
# and "depressive disorder" from:
#   - OMIM (https://omim.org/)
#   - TTD (http://db.idrblab.net/ttd/)
#   - GeneCards (https://www.genecards.org/)
#
# Gene symbols were standardized using UniProt (https://www.uniprot.org/).
# The consolidated list of 1,104 depression-associated genes is provided as
# a supplementary file.


def load_depression_genes(filepath="data/depression_genes.csv"):
    """Load consolidated depression-associated gene list."""
    df = pd.read_csv(filepath)
    return set(df["gene_symbol"].dropna().unique())


# -----------------------------------------------------------------------------
# STEP 3: Identify Intersecting Targets
# -----------------------------------------------------------------------------
# Overlapping targets between the GABA+SSRIs combination and depression were
# identified using Venny 2.1.0 (https://bioinfogp.cnb.csic.es/tools/venny/).
# This step can also be reproduced programmatically:


def find_intersections(drug_targets_df, depression_genes):
    """
    Find intersecting targets between drug targets and depression genes.
    Parameters
    ----------
    drug_targets_df : pd.DataFrame
        Columns: ['drug_id', 'target_gene_symbol']
    depression_genes : set
        Set of depression-associated gene symbols.
    Returns
    -------
    pd.DataFrame
        Intersecting targets with metadata.
    """
    drug_genes = set(drug_targets_df["target_gene_symbol"].dropna().unique())
    intersection = drug_genes & depression_genes

    result = drug_targets_df[
        drug_targets_df["target_gene_symbol"].isin(intersection)
    ].copy()
    result["in_depression_list"] = True
    return result


# -----------------------------------------------------------------------------
# STEP 4: Protein-Protein Interaction (PPI) Network Construction
# -----------------------------------------------------------------------------
# PPI analysis was performed using STRING (https://cn.string-db.org/) with
# the 33 intersecting targets as input. The resulting PPI network was then
# imported into Cytoscape 3.10.3 for topological analysis.
#
# Key Cytoscape plugins used:
#   - CentiScaPe 2.2 (for closeness, betweenness, degree centrality)
#
# The top 10 key targets were identified using thresholds:
#   closeness >= 0.017, betweenness >= 30.667, degree >= 9.878


def export_for_string(intersecting_df, outfile="output/string_input.txt"):
    """Export gene list for direct input to STRING web interface."""
    genes = intersecting_df["target_gene_symbol"].unique()
    with open(outfile, "w") as f:
        f.write("\n".join(genes))
    print(f"Exported {len(genes)} genes to {outfile} for STRING analysis.")


# -----------------------------------------------------------------------------
# STEP 5: GO and KEGG Enrichment
# -----------------------------------------------------------------------------
# Gene Ontology (GO) and Kyoto Encyclopedia of Genes and Genomes (KEGG)
# pathway enrichment were performed within the STRING web interface.
# The top 10 enriched terms in each category (BP, CC, MF, KEGG) were
# visualized as dot plots (see manuscript Fig. S7).
#
# Enrichment results can also be obtained programmatically using:
#   - g:Profiler (https://biit.cs.ut.ee/gprofiler/)
#   - clusterProfiler (R Bioconductor package)


# -----------------------------------------------------------------------------
# Main execution
# -----------------------------------------------------------------------------
def main():
    import os
    os.makedirs("output", exist_ok=True)

    # Load pre-compiled target lists
    # NOTE: In a fully reproducible workflow, these are generated from
    # Steps 1 and 2 above. Here we assume they have been saved as CSVs.
    drug_targets = load_drug_targets("data/drug_targets.csv")
    depression_genes = load_depression_genes("data/depression_genes.csv")

    # Find intersections
    intersecting = find_intersections(drug_targets, depression_genes)
    intersecting.to_csv("output/intersecting_targets.csv", index=False)

    n_intersect = intersecting["target_gene_symbol"].nunique()
    print(f"Number of intersecting targets: {n_intersect}")

    # Export for STRING
    export_for_string(intersecting, "output/string_input.txt")

    # Summary statistics
    summary = {
        "total_drug_targets": drug_targets["target_gene_symbol"].nunique(),
        "total_depression_genes": len(depression_genes),
        "intersecting_targets": n_intersect,
        "ssris_included": 6,
        "gabaergic_agents_included": 9,
    }
    pd.Series(summary).to_csv("output/network_pharmacology_summary.csv")
    print("\nNetwork pharmacology summary saved.")


if __name__ == "__main__":
    main()
