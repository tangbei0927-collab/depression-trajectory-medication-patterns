"""
Frequent Itemset Mining (FIM)
=============================
Identifies common baseline medication mechanism combinations using:
1. FP-Growth algorithm (for constructing FP-trees / descriptive visualization)
2. Apriori algorithm (for calculating support values and defining exposure groups)

Inputs:  analytic_sample.csv (with mechanism_list per first visit)
Outputs: frequent_itemsets_apriori.csv, frequent_itemsets_fpgrowth.csv,
         support_by_group.csv
"""

import pandas as pd
import numpy as np
from mlxtend.frequent_patterns import apriori, fpgrowth, association_rules
from mechanism_dictionary import get_mechanisms


def load_and_prepare_data(filepath):
    """Load analytic sample and extract first-visit mechanisms per patient."""
    df = pd.read_csv(filepath)
    # Sort by patient and visit order; keep first visit only
    df = df.sort_values(["ID", "visit_order"])
    first_visit = df.groupby("ID").first().reset_index()
    # Map drugs to mechanisms
    first_visit["mechanism_list"] = first_visit["drug_list"].apply(get_mechanisms)
    return first_visit


def create_mechanism_matrix(df):
    """
    Create a binary matrix where rows = patients and columns = mechanisms.
    This is required input for mlxtend's Apriori / FP-Growth.
    """
    all_mechanisms = set()
    for mechs in df["mechanism_list"]:
        all_mechanisms.update(mechs)
    all_mechanisms = sorted(list(all_mechanisms))

    matrix = pd.DataFrame(False, index=df["ID"], columns=all_mechanisms, dtype=bool)
    for _, row in df.iterrows():
        for mech in row["mechanism_list"]:
            if mech in all_mechanisms:
                matrix.loc[row["ID"], mech] = True

    return matrix, all_mechanisms


def run_apriori(matrix, min_support=0.1):
    """
    Run Apriori algorithm to calculate support values for all itemsets.
    Support = proportion of patients whose first-visit prescription contains
    the given medication mechanism combination.
    """
    frequent_itemsets = apriori(
        matrix,
        min_support=min_support,
        use_colnames=True,
        verbose=1
    )
    # Sort by support descending
    frequent_itemsets = frequent_itemsets.sort_values("support", ascending=False)
    frequent_itemsets["itemsets"] = frequent_itemsets["itemsets"].apply(
        lambda x: ", ".join(sorted(list(x)))
    )
    return frequent_itemsets


def run_fpgrowth(matrix, min_support=0.1):
    """
    Run FP-Growth algorithm to construct frequent pattern trees.
    FP-Growth is used here as a descriptive visualization of baseline
    medication mechanism co-occurrence patterns.
    """
    frequent_itemsets = fpgrowth(
        matrix,
        min_support=min_support,
        use_colnames=True,
        verbose=1
    )
    frequent_itemsets = frequent_itemsets.sort_values("support", ascending=False)
    frequent_itemsets["itemsets"] = frequent_itemsets["itemsets"].apply(
        lambda x: ", ".join(sorted(list(x)))
    )
    return frequent_itemsets


def define_exposure_groups(df, top_n=3):
    """
    Define mutually exclusive medication mechanism combination groups based on
    support ranking in the overall population.
    Top 3 combinations -> separate groups; all others -> 'Others'.
    """
    matrix, _ = create_mechanism_matrix(df)
    freq = apriori(matrix, min_support=0.1, use_colnames=True)
    freq = freq.sort_values("support", ascending=False)

    # Top single mechanisms and combinations
    freq["length"] = freq["itemsets"].apply(lambda x: len(x))

    # For this study, we focus on the clinically relevant combinations:
    # GABAergic only, SSRIs only, GABA+SSRIs, and Others
    def assign_group(mechanism_list):
        has_gaba = "GABAergic" in mechanism_list
        has_ssri = "SSRIs" in mechanism_list
        if has_gaba and has_ssri:
            return "GABA_SSRIs"
        elif has_gaba and not has_ssri:
            return "GABA"
        elif not has_gaba and has_ssri:
            return "SSRIs"
        else:
            return "Others"

    df["med_group"] = df["mechanism_list"].apply(assign_group)
    return df


def analyze_by_trajectory_group(df, trajectory_file):
    """
    Calculate support values for each trajectory subgroup separately.
    """
    traj = pd.read_csv(trajectory_file)
    df = df.merge(traj[["ID", "trajectory_group"]], on="ID", how="left")

    results = []
    for group_name, group_df in df.groupby("trajectory_group"):
        matrix, mechanisms = create_mechanism_matrix(group_df)
        if matrix.shape[0] == 0:
            continue
        freq = apriori(matrix, min_support=0.05, use_colnames=True)
        freq["group"] = group_name
        freq["itemsets_str"] = freq["itemsets"].apply(
            lambda x: ", ".join(sorted(list(x)))
        )
        results.append(freq)

    if results:
        return pd.concat(results, ignore_index=True)
    return pd.DataFrame()


def main():
    import os
    os.makedirs("output", exist_ok=True)

    # Load data
    df = load_and_prepare_data("data/analytic_sample.csv")
    print(f"Loaded {len(df)} patients for FIM analysis.")

    # Create mechanism matrix
    matrix, mechanisms = create_mechanism_matrix(df)
    print(f"Mechanisms identified: {mechanisms}")

    # Run Apriori
    print("\nRunning Apriori algorithm...")
    apriori_results = run_apriori(matrix, min_support=0.1)
    apriori_results.to_csv("output/frequent_itemsets_apriori.csv", index=False)
    print("Top 10 Apriori itemsets:")
    print(apriori_results.head(10))

    # Run FP-Growth
    print("\nRunning FP-Growth algorithm...")
    fpgrowth_results = run_fpgrowth(matrix, min_support=0.1)
    fpgrowth_results.to_csv("output/frequent_itemsets_fpgrowth.csv", index=False)
    print("Top 10 FP-Growth itemsets:")
    print(fpgrowth_results.head(10))

    # Define exposure groups
    df_grouped = define_exposure_groups(df)
    print("\nExposure group distribution:")
    print(df_grouped["med_group"].value_counts())

    # Subgroup analysis by trajectory
    print("\nAnalyzing by trajectory group...")
    subgroup_results = analyze_by_trajectory_group(df_grouped, "output/PHQ_group.csv")
    if not subgroup_results.empty:
        subgroup_results.to_csv("output/support_by_group.csv", index=False)
        print("Subgroup support values saved.")

    print("\nFrequent itemset mining complete.")


if __name__ == "__main__":
    main()
