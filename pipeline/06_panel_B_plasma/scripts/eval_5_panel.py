import numpy as np
import pandas as pd
from pathlib import Path
from sklearn.ensemble import RandomForestClassifier
from sklearn.impute import SimpleImputer
from sklearn.model_selection import StratifiedKFold, cross_val_score
import warnings
warnings.filterwarnings('ignore')

# Paths
DATA_FILE = Path(__file__).parent.parent.parent.parent / "data" / "hyon2025_plasma_EVs" / "Hyon2025_supplementaryS2.xlsx"

# The 5 proteins to test
PANEL = ['RPS10', 'HIST1H1B', 'C8A', 'CD9', 'B2M'] 
# Note: HIST1H1B is the dataset gene name for H1-5

def main():
    print("Loading data...")
    df = pd.read_excel(DATA_FILE, sheet_name='Protein ID')
    
    # Extract rows matching our 5 genes
    pattern = '|'.join([f'(?i)\\b{g}\\b' for g in PANEL])
    matched_df = df[df['Gene.names'].astype(str).str.contains(pattern, na=False, regex=True)].copy()
    
    # Clean gene names
    def extract_main_gene(name_str):
        for g in PANEL:
            if g.lower() in name_str.lower():
                mapping = {'HIST1H1B':'H1-5'}
                return mapping.get(g, g.upper())
        return name_str.split(';')[0].upper()
        
    matched_df['Clean_Gene'] = matched_df['Gene.names'].apply(extract_main_gene)
    
    # Get Normal and TNBC columns
    sample_cols = [c for c in df.columns if any(x in c for x in ['Normal', 'TNBC'])]
    
    # Build dataset: Samples as rows, Genes as columns
    X_data = []
    
    for col in sample_cols:
        group = "Normal" if "Normal" in col else "TNBC" if "TNBC" in col else None
        if not group:
            continue
            
        row_data = {'Sample': col, 'Group': group}
        for _, r in matched_df.iterrows():
            gene = r['Clean_Gene']
            val = r[col]
            row_data[gene] = float(val) if pd.notna(val) else np.nan
            
        X_data.append(row_data)
        
    ml_df = pd.DataFrame(X_data)
    
    # Select the specific features we want
    features = ['RPS10', 'H1-5', 'C8A', 'CD9', 'B2M']
    
    # Check if all features were found
    missing = [f for f in features if f not in ml_df.columns]
    if missing:
        print(f"Warning: Missing features in dataset: {missing}")
        features = [f for f in features if f in ml_df.columns]
        
    print(f"\nEvaluating Panel: {features}")
    
    X = ml_df[features].values
    y = ml_df['Group'].values
    
    # Create the label array for ROC AUC: TNBC as positive class
    # The scoring="roc_auc" expects binary labels. 
    # Let's map Normal to 0 and TNBC to 1
    y_bin = np.where(y == 'TNBC', 1, 0)
    
    imp = SimpleImputer(strategy="median")
    X_imp = imp.fit_transform(X)
    
    rf = RandomForestClassifier(n_estimators=500, class_weight="balanced", random_state=42)
    
    # Evaluate performance
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    scores = cross_val_score(rf, X_imp, y_bin, cv=cv, scoring="roc_auc")
    
    print("-" * 40)
    print(f"Panel 5-Proteins (Normal vs TNBC)")
    print(f"Mean AUC: {scores.mean():.3f} +/- {scores.std():.3f}")
    print("Scores per fold:", [round(s, 3) for s in scores])
    print("-" * 40)

if __name__ == "__main__":
    main()
