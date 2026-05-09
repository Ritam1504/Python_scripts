import pandas as pd
import requests
import seaborn as sns
import matplotlib.pyplot as plt
import os
import time

# --- CONFIGURATION ---
FILE_NAME = "Paralogs_all.xlsx"
TAXON_ID = 9606 
SCORE_THRESHOLD = 700 

def get_interactors(gene_name):
    """Fetch physical interactors with mapping and error handling."""
    if pd.isna(gene_name): return set()
    map_url = "https://string-db.org/api/json/get_string_ids"
    try:
        map_res = requests.get(map_url, params={"identifiers": gene_name, "species": TAXON_ID})
        map_data = map_res.json()
        if not map_data: return set()
        string_id = map_data[0]['stringId']
        int_url = "https://string-db.org/api/json/interaction_partners"
        params = {"identifiers": string_id, "species": TAXON_ID, "required_score": SCORE_THRESHOLD, "network_type": "physical"}
        response = requests.post(int_url, data=params)
        data = response.json()
        if isinstance(data, list) and len(data) > 0:
            return {interaction.get('preferredName_B') for interaction in data if 'preferredName_B' in interaction}
        return set()
    except Exception: return set()

def classify_risk(j_score):
    """Tiered Pathogenicity Risk Logic."""
    if j_score < 0.3:
        return "High Risk (Unique)"
    elif 0.3 <= j_score <= 0.7:
        return "May be Replaceable (Partial)"
    else:
        return "Low Risk (Similar/Redundant)"

# --- EXECUTION ---
if os.path.exists(FILE_NAME):
    xls = pd.ExcelFile(FILE_NAME)
    all_results = []
    print(f"Analyzing {len(xls.sheet_names)} families...")

    for sheet in xls.sheet_names:
        df = pd.read_excel(FILE_NAME, sheet_name=sheet)
        if df.empty or 'target_gene' not in df.columns: continue
        main_gene = df['target_gene'].iloc[0]
        paralogs = df['hsapiens_paralog_associated_gene_name'].dropna().unique().tolist()
        
        print(f"Processing {main_gene}...")
        main_interactome = get_interactors(main_gene)
        time.sleep(0.2)
        
        if not paralogs:
            all_results.append({"Family": main_gene, "Paralog": "None", "Jaccard_Index": 0.0, "Classification": "High Risk (Unique)"})
            continue

        for paralog in paralogs:
            paralog_interactome = get_interactors(paralog)
            j_score = len(main_interactome.intersection(paralog_interactome)) / len(main_interactome.union(paralog_interactome)) if main_interactome or paralog_interactome else 0.0
            all_results.append({
                "Family": main_gene, "Paralog": paralog, 
                "Jaccard_Index": round(j_score, 4), 
                "Classification": classify_risk(j_score)
            })

    results_df = pd.DataFrame(all_results)
    results_df.to_csv("Comparative_Interactomics_Results_Updated.csv", index=False)
    print("General Analysis Complete.")
