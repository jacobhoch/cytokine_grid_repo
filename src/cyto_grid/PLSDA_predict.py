def parse_label(sample_name):
    donor, stim = sample_name.split(":")
    cyto1, cyto2 = stim.split("_")
    return donor, cyto1, cyto2

def generate_predictions(X, metadata, model_save_file):
    plsda = model_save_file['model']
    scaler = model_save_file['scaler']
    classes = model_save_file['classes']

    X_scaled = scaler.transform(X)
    Y_pred_matrix = plsda.predict(X_scaled)
    predictions = pd.DataFrame(Y_pred_matrix, columns=classes, index = metadata.index)

    return predictions


import pandas as pd
import numpy as np
import argparse
import joblib

from sklearn.preprocessing import StandardScaler
from sklearn.cross_decomposition import PLSRegression
from sklearn.metrics import accuracy_score


parser = argparse.ArgumentParser(description='input normalized counts to run PLS-DA')
parser.add_argument('-f', '--filestem', type=str,
                    help='filestem for experiment with normalized counts matrix')
parser.add_argument('-g', '--gene_file', type=str,
                    help='list of genes for the model to use')
parser.add_argument('-m', '--model', type=str,
                    help='filepath for trained PLSDA model, as .joblib')
args = parser.parse_args()

df = pd.read_csv(f"data/normalized_counts/{args.filestem}.csv", index_col=0)
with open(args.gene_file, 'r') as f:
    genes = f.read().splitlines()

X = df.loc[genes,].T

# split labels into separate metadata columns
metadata = X.index.to_series().apply(parse_label)
metadata = pd.DataFrame(metadata.tolist(), index=X.index,
                        columns=["donor", "day1", "day2"])

# if predicting the same experiment as the training dataset, remove the training data
if args.filestem == "241120_primeseq":

    mask = ~(metadata["day1"].isin(["none"]) | metadata["day2"].isin(["none"]) |
     (metadata["day1"] == metadata["day2"]))
    X = X.loc[mask]
    metadata = metadata.loc[mask]

# loading trained model
model_save_file = joblib.load(args.model)

# train model
predictions = generate_predictions(X, metadata, model_save_file)

predictions.to_csv(f"data/PLSDA/{args.filestem}_pred.csv")
