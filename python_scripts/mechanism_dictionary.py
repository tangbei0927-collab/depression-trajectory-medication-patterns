"""
Mechanism Dictionary
====================
Maps trade-name medications to their pharmacological mechanisms.
Based on DrugBank classification and pharmacological principles.
"""

MECHANISM_DICT = {
    # SSRIs (Selective Serotonin Reuptake Inhibitors)
    "sertraline": "SSRIs",
    "paroxetine": "SSRIs",
    "vortioxetine": "SSRIs",
    "fluoxetine": "SSRIs",
    "citalopram": "SSRIs",
    "fluvoxamine": "SSRIs",
    # SARI (Serotonin Antagonist and Reuptake Inhibitor)
    "trazodone": "SARI",
    # 5-HT1A partial agonists
    "tandospirone": "5HT1A_agonist",
    "buspirone": "5HT1A_agonist",
    # Atypical antipsychotics with partial agonism
    "aripiprazole": "Dopamine_5HT_antagonist",
    # SNRIs (Serotonin-Norepinephrine Reuptake Inhibitors)
    "venlafaxine": "SNRIs",
    "duloxetine": "SNRIs",
    "milnacipran": "SNRIs",
    # NaSSA (Noradrenergic and Specific Serotonergic Antidepressant)
    "mirtazapine": "NaSSA",
    # DNRIs (Dopamine-Norepinephrine Reuptake Inhibitors)
    "bupropion": "DNRIs",
    # Dopamine-5-HT receptor antagonists (atypical antipsychotics)
    "olanzapine": "Dopamine_5HT_antagonist",
    "quetiapine": "Dopamine_5HT_antagonist",
    "risperidone": "Dopamine_5HT_antagonist",
    "paliperidone": "Dopamine_5HT_antagonist",
    "ziprasidone": "Dopamine_5HT_antagonist",
    "lurasidone": "Dopamine_5HT_antagonist",
    "clozapine": "Dopamine_5HT_antagonist",
    "perospirone": "Dopamine_5HT_antagonist",
    "blonanserin": "Dopamine_5HT_antagonist",
    # GABAergic agents
    "zolpidem": "GABAergic",
    "zopiclone": "GABAergic",
    "valproate": "GABAergic",
    "alprazolam": "GABAergic",
    "estazolam": "GABAergic",
    "diazepam": "GABAergic",
    "lorazepam": "GABAergic",
    "clonazepam": "GABAergic",
    "oxazepam": "GABAergic",
    # Melatonin receptor agonists
    "agomelatine": "Melatonin_agonist",
    # TCAs (Tricyclic Antidepressants)
    "clomipramine": "TCAs",
    "amitriptyline": "TCAs",
    # Tetracyclic antidepressants
    "mianserin": "Tetracyclic",
    "melitracen": "Tetracyclic",
    # Sodium channel blockers
    "lamotrigine": "Na_channel_blocker",
    "carbamazepine": "Na_channel_blocker",
    # Beta blockers
    "propranolol": "Beta_blocker",
    "metoprolol": "Beta_blocker",
    # Anticholinergics
    "trihexyphenidyl": "Anticholinergic",
    # Multi-target agents
    "lithium": "Multi_target",
    # Traditional Chinese Medicine / other preparations
    "Shumian_capsule": "Other",
    "Tianmeng": "Other",
    "Peiyuantongnao": "Other",
    "Qinyuan": "Other",
    "Daying_tablet": "Other",
    "Yixinbadiran": "Other",
    # Vitamins / minerals
    "vitamin_B6": "Other",
    "oxalic_acid": "Other",
    "sodium": "Other",
}


def get_mechanisms(drug_list):
    """
    Map a comma-separated drug list to unique mechanisms.
    Parameters
    ----------
    drug_list : str
        Comma-separated drug names.
    Returns
    -------
    list
        Sorted list of unique mechanisms.
    """
    if not drug_list or str(drug_list).lower() in ("nan", "none", ""):
        return []
    drugs = [d.strip() for d in str(drug_list).split(",")]
    mechanisms = {MECHANISM_DICT[d] for d in drugs if d in MECHANISM_DICT}
    return sorted(list(mechanisms))


if __name__ == "__main__":
    # Example usage
    example = "sertraline, zolpidem, mirtazapine"
    print(f"Drugs: {example}")
    print(f"Mechanisms: {get_mechanisms(example)}")
