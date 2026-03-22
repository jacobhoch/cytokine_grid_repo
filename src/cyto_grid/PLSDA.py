
def parse_label(sample_name):
    donor, stim = sample_name.split(":")
    cyto1, cyto2 = stim.split("_")
    return donor, cyto1, cyto2

def generate_predictions(X, metadata, mask,
	train_donors=["A","B","H","I"], test_donors=["C","G"]):
    
    # separate train, test, and repol data
    single_train_mask = mask & metadata["donor"].isin(train_donors)
    single_test_mask = mask & metadata["donor"].isin(test_donors)
    repol_mask = ~mask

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
        n_components=5,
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
    
    # apply to repolarizaiton data
    Y_pred_repol_matrix = plsda.predict(X_repol_scaled)
    repol_predictions = pd.DataFrame(Y_pred_repol_matrix, columns=Y_train_single_matrix.columns,
                                      index = metadata_repol.index)

    return single_stim_predictions, repol_predictions, acc

import pandas as pd
import numpy as np
import argparse

from sklearn.preprocessing import StandardScaler
from sklearn.cross_decomposition import PLSRegression
from sklearn.metrics import accuracy_score

parser = argparse.ArgumentParser(description='input normalized counts to run PLS-DA')
parser.add_argument('-f', '--filename', type=str,
                    help='filepath for normalized counts csv')
args = parser.parse_args()

# load data
df = pd.read_csv(args.filename, index_col=0)

X = df.T  # samples x genes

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

    test_results, repol_results, acc = generate_predictions(X, metadata, mask)

    accuracies.append(acc)
    print(f"model: {names[i]},   accuracy: {acc}")
    
    test_results.to_csv(f"data/PLSDA/single_stim_predictions_{names[i]}.csv")
    repol_results.to_csv(f"data/PLSDA/repol_predictions_{names[i]}.csv")

best_model = names[accuracies.index(max(accuracies))]
print(f"\nmost accurate model: {best_model}")
with open("data/PLSDA/model.txt", "w") as file:
    file.write(best_model)