
def parse_label(sample_name):
    donor, stim = sample_name.split(":")
    cyto1, cyto2 = stim.split("_")
    return donor, cyto1, cyto2

def train_model(X, metadata, mask):

    single_train_mask = mask & metadata["donor"]

    # training data
    X_train_single = X.loc[single_train_mask]
    y_train_single = metadata.loc[single_train_mask, "cyto2"]
    Y_train_single_matrix = pd.get_dummies(y_train_single).astype(int)
    donors_train_single = metadata.loc[single_train_mask, "donor"]

    # fit/transform test data into training data scaler
    scaler = StandardScaler()
    X_train_single_scaled = scaler.fit_transform(X_train_single)
    
    # PLSDA
    plsda = PLSRegression(
        n_components=7,
        scale=False,
        max_iter=2000
    )
    
    plsda.fit(X_train_single_scaled, Y_train_single_matrix)

    # saving model to apply to future stuff
    model_save_file = {
        'model': plsda,
        'scaler': scaler,
        'classes': Y_train_single_matrix.columns
    }
    joblib.dump(model_save_file, "data/PLSDA/plsda_model.joblib")

    genes = X.columns
    classes = Y_train_single_matrix.columns
    coef_gene = plsda.coef_

    coef_df = pd.DataFrame(
        coef_gene.T,
        index=genes,
        columns=classes)

    top_n = 9889
    top_genes_list = []

    for cyto in classes:
        coefs = coef_df.loc[:,cyto]
        top_pos = coefs.sort_values(ascending=False).head(top_n)
        top_neg = coefs.sort_values(ascending=True).head(top_n)

        df_pos = pd.DataFrame({
            "cytokine": cyto,
            "gene": top_pos.index,
            "coefficient": top_pos.values,
            "direction": "positive"
        })
        df_neg = pd.DataFrame({
            "cytokine": cyto,
            "gene": top_neg.index,
            "coefficient": top_neg.values,
            "direction": "negative"
        })

        top_genes_list.append(df_pos)
        top_genes_list.append(df_neg)

    top_genes_df = pd.concat(top_genes_list)

    top_genes_df.to_csv("data/PLSDA/top_marker_genes_per_cyto.csv")
    

import pandas as pd
import numpy as np
import argparse
import joblib

from sklearn.preprocessing import StandardScaler
from sklearn.cross_decomposition import PLSRegression
from sklearn.metrics import accuracy_score

parser = argparse.ArgumentParser(description='input normalized counts to run PLS-DA')
parser.add_argument('-f', '--filename', type=str,
                    help='filepath for normalized counts csv')
parser.add_argument('-g', '--gene_file', type=str,
                    help='list of genes for the model to use')
args = parser.parse_args()

# load data
df = pd.read_csv(args.filename, index_col=0)
with open(args.gene_file, 'r') as f:
    genes = f.read().splitlines()

# only want subset of genes that are present in every dataset, .T to make it samples x genes
X = df.loc[genes,].T

# split labels into separate metadata columns
metadata = X.index.to_series().apply(parse_label)
metadata = pd.DataFrame(metadata.tolist(), index=X.index,
                        columns=["donor", "cyto1", "cyto2"])

mask = (metadata["cyto1"].isin(["none"]) | metadata["cyto2"].isin(["none"]) |
     (metadata["cyto1"] == metadata["cyto2"]))

train_model(X, metadata, mask)


