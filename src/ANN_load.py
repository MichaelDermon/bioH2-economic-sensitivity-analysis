from tensorflow.keras.models import load_model
import os

def load_ann_model():
    base = os.path.dirname(__file__)      # folder where this .py lives
    model_path = os.path.join(base, "ann_model.keras")

    model = load_model(model_path)
    return model
