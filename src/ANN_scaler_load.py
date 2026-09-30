from tensorflow.keras.models import load_model
import joblib


def generate_NPV_samples(Lhs_data, sys, sulfuric_acid_dilute, enzyme_stream,
                         Enzymatic_CSTR, feed_LCB, Acid_reactor, Neutral_CSTR,
                         ammonia, bacteria, Fermentation, Separator5, CaOH2,
                         hcl, naoh_stream, H_sol):
                           npv_list = []
                           counter = 0
                           for row in Lhs_data[1].to_dict("records"):
                           counter += 1
                           npv = set_param(row, sys, sulfuric_acid_dilute, enzyme_stream, Enzymatic_CSTR,
                                           feed_LCB, Acid_reactor, Neutral_CSTR, ammonia, bacteria, Fermentation,
                                           Separator5, CaOH2, hcl, naoh_stream, H_sol)
                           npv_list.append(npv)
                           npv_data = pd.DataFrame(npv_list)
                           return (npv_data)

def load_ann_model(model_path="ann_model.keras"):
    model = load_model(model_path)
    return model
  
def load_scaler(scaler_path="NPV_data_scaler.joblib"):
    
    return scaler
