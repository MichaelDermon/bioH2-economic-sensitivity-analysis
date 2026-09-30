from tensorflow.keras.models import load_model


def load_ann_model(model_path="ann_model.keras"):
    model = load_model(model_path)
    return model
