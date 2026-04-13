
def parse_label(sample_name):
    donor, stim = sample_name.split(":")
    cyto1, cyto2 = stim.split("_")
    return donor, cyto1, cyto2

def generate_predictions(X, metadata, mask, return_repol=False,
	train_donors=["A","B","H","I"],
    test_donors=["C","G"]):
    
    # separate train, test, and repol data
    single_train_mask = mask & metadata["donor"].isin(train_donors)
    single_test_mask = mask & metadata["donor"].isin(test_donors)
    repol_mask = ~mask # training data is not present in repol data

    # training data
    X_train_single = X.loc[single_train_mask]
    y_train_single = metadata.loc[single_train_mask, "cyto2"]
    Y_train_single_matrix = pd.get_dummies(y_train_single).astype(int)
    donors_train_single = metadata.loc[single_train_mask, "donor"]

    # testing data
    X_test_single = X.loc[single_test_mask]
    y_test_single = metadata.loc[single_test_mask, "cyto2"]
    donors_test_single = metadata.loc[single_test_mask, "donor"]
    
    # repol data
    X_repol = X.loc[repol_mask]
    metadata_repol = metadata.loc[repol_mask]

    # fit/transform test data into training data scaler
    scaler = StandardScaler()
    X_train_single_scaled = scaler.fit_transform(X_train_single)
    X_test_single_scaled = scaler.transform(X_test_single)
    X_repol_scaled = scaler.transform(X_repol)
    
    # PLSDA
    plsda = PLSRegression(
        n_components=7,
        scale=False,
        max_iter=2000
    )
    
    plsda.fit(X_train_single_scaled, Y_train_single_matrix)
    
    # test on other donors
    Y_pred_single_matrix = plsda.predict(X_test_single_scaled)
    single_stim_predictions = pd.DataFrame(Y_pred_single_matrix, columns=Y_train_single_matrix.columns,
                                      index = y_test_single.index)
    
    y_pred_single = Y_pred_single_matrix.argmax(axis=1)
    y_pred_single = [Y_train_single_matrix.columns[i] for i in y_pred_single]
    acc = accuracy_score(list(y_test_single), y_pred_single)
    
    #print(f"Actual Categories:   {list(y_test_single)}")
    #print(f"Predicted Categories: {y_pred_single}")
    
    if return_repol == True:

        # saving model to apply to future stuff
        model_save_file = {
            'model': plsda,
            'scaler': scaler,
            'classes': Y_train_single_matrix.columns
        }
        joblib.dump(model_save_file, "data/PLSDA/plsda_model.joblib")

        # apply to repolarizaiton data
        Y_pred_repol_matrix = plsda.predict(X_repol_scaled)
        repol_predictions = pd.DataFrame(Y_pred_repol_matrix, columns=Y_train_single_matrix.columns,
            index = metadata_repol.index)

        genes = X.columns
        classes = Y_train_single_matrix.columns
        coef_gene = plsda.coef_

        coef_df = pd.DataFrame(
            coef_gene.T,
            index=genes,
            columns=classes)

        top_n = 1000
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

        return repol_predictions, top_genes_df

    else:
        return acc

    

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
parser.add_argument('-m', '--model', type=str,
                    help='which training data to use')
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

training_masks = [
     # train on none_cyto
    metadata["cyto1"].isin(["none"]),
     # train on none_cyto + cyto_none
    (metadata["cyto1"].isin(["none"]) | metadata["cyto2"].isin(["none"])),
     # train on none_cyto + cyto_cyto
    (metadata["cyto1"].isin(["none"]) | (metadata["cyto1"] == metadata["cyto2"])),
     # train on none_cyto + cyto_none + cyto_cyto
    (metadata["cyto1"].isin(["none"]) | metadata["cyto2"].isin(["none"]) |
     (metadata["cyto1"] == metadata["cyto2"]))]

names = ["cyto2only","cyto1only_cyto2only","cyto2only_bothcytos","all_single_data"]
accuracies = []

for i in range(len(training_masks)):
    mask = training_masks[i]

    acc = generate_predictions(X, metadata, mask)

    accuracies.append(acc)
    print(f"model: {names[i]},   accuracy: {acc}")

mask = training_masks[names.index(args.model)]
repol_results, top_genes_df = generate_predictions(X, metadata, mask, return_repol=True,
    train_donors=["A","B","C","G","H","I"], test_donors=["A","B","C","G","H","I"])

repol_results.to_csv("data/PLSDA/repol_predictions.csv")
top_genes_df.to_csv("data/PLSDA/top_marker_genes_per_cyto.csv")


