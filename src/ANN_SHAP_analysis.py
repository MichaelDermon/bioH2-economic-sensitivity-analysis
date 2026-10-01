from sklearn.metrics import accuracy_score
from keras.layers import Dropout
from sklearn.model_selection import KFold
import optuna
import numpy as np

# Optuna study (Bayesian Optimization & Cross_Validation)
def objective(trial):

    # Hyperparameters
    n_layers = trial.suggest_int("n_layers", 1, 3)
    lr = trial.suggest_float("lr", 1e-5, 1e-2, log=True)
    dropout = trial.suggest_float("dropout", 0.1, 0.5)

    kf = KFold(n_splits=10, shuffle=True, random_state=42)
    accuracies = []

    for train_idx, val_idx in kf.split(npv_params):
        X_train, X_val = npv_params.iloc[train_idx], npv_params.iloc[val_idx]
        y_train, y_val = npv_data.iloc[train_idx], npv_data.iloc[val_idx]

        model = keras.Sequential()
        model.add(keras.layers.Input(shape=(npv_params.shape[1],)))

        for i in range(n_layers):
            units = trial.suggest_int(f"units_l{i}", 32, 128)
            model.add(keras.layers.Dense(units, activation="relu"))
            model.add(keras.layers.Dropout(dropout))
        model.add(Dense(1, activation="sigmoid"))
        model.compile(optimizer=keras.optimizers.Adam(lr), 
                      loss="binary_crossentropy", metrics=["accuracy"])
        # Scaling
        scaler_X = StandardScaler()

        X_train_sc = scaler_X.fit_transform(X_train)
        X_val_sc = scaler_X.transform(X_val)

        early_stop = keras.callbacks.EarlyStopping(patience=4, restore_best_weights=True)

        model.fit(X_train_sc, y_train,
                            validation_data=(X_val_sc, y_val),
                            epochs=15,
                            callbacks=early_stop,
                            verbose=-1)
        
        y_pred_prob = model.predict(X_val_sc)
        y_pred = (y_pred_prob > 0.5).astype(int)
        accuracy = accuracy_score(y_val, y_pred)
        accuracies.append(accuracy)

    return np.mean(accuracies)


# Best_params generation function
def best_params():
  study = optuna.create_study(direction="maximize")
  study.optimize(objective, n_trials=10)
  best = study.best_params
  return (best)


# Model building function 
def model_build_classifier(params, data):  # accepts best_params & input data as two input variables
  model = Sequential()
  model.add(keras.layers.Input(shape=(data.shape[1],)))
  for i in range(0, params["n_layers"]-1):
      model.add(keras.layers.Dense(params[f"units_l{i}"], activation="relu"))
      model.add(keras.layers.Dropout(params["dropout"]))
  model.add(keras.layers.Dense(1, activation="sigmoid"))
  model.compile(optimizer=keras.optimizers.Adam(params["lr"]), loss="binary_crossentropy",
                metrics=["accuracy"])
  return model



  
# SHAP analysis function for ANN model
def shap_analysis(npv_params, npv_data, best_npv_params):                                # accepts npv_params & npv_data (0's and 1's) & best_params from optuna study as inputs                                                                                 
                                                                                         # npv_params & npv_data [1-D array] are both generated using the LHS algorithm
  import shap
  x_SHAP_scaled = npv_X_scaler.transform(npv_params)                                     # NPV_data_scaler needs to be loaded
  X_train, X_test, y_train, y_test = train_test_split(x_SHAP_scaled, npv_data,
                                                      test_size=0.2, random_state=42)
  random_idx = np.random.choice(X_train.shape[0], 500, replace=False)
  X_back = X_train[random_idx]

  model_SHAP = model_build_classifier(best_npv_params, npv_params)
  model_SHAP.fit(X_train, y_train)

  explainer = shap.DeepExplainer(model_SHAP, X_back)
  shap_values = explainer(X_test)
  shap.initjs

  shap_values_2d = np.squeeze(shap_values.values) # removes extra dimension

  shap.summary_plot(shap_values_2d, X_test, feature_names=npv_params.columns.tolist(), show=False)

  ax = plt.gca()
  ax.set_yticklabels(ax.get_yticklabels(), fontsize=8)  

  plt.tight_layout()
  plt.show()
