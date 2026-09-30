import joblib
import os

def load_scaler():
    base = os.path.dirname(__file__)      # folder where this .py lives
    scaler_path = os.path.join(base, "NPV_data_scaler.joblib")

    scaler = joblib.load(scaler_path)
    return scaler
