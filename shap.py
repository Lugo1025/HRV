import shap
import numpy as np
import matplotlib.pyplot as plt
from tensorflow.keras.models import load_model

# Load trained ANN model and data
model = load_model("models/ann_corr_top15.h5")
X_val = np.load("data/X_val.npy")
y_val = np.load("data/y_val.npy")
feature_names = ['SOFA', 'PLAQ', 'ALB', 'Days_ICU', 'Max_HR', 'Age',
                 'Mean_HR', 'Mean_RR', 'SNS_Index', 'Peak_Freq_LF',
                 'Peak_Freq_VLF', 'pNN50', 'NN50', 'Leucos', 'CREAT']

# Compute SHAP values with DeepExplainer
explainer = shap.DeepExplainer(model, X_val[:100])  # background subset
shap_values = explainer.shap_values(X_val)[0]

# Global feature importance
shap.summary_plot(shap_values, X_val, feature_names=feature_names, show=False)
plt.tight_layout()
plt.savefig("supplement_figures/shap_summary.png", dpi=300)

# Local interpretability example (single patient)
sample_idx = 10
shap.force_plot(
    explainer.expected_value[0],
    shap_values[sample_idx, :],
    X_val[sample_idx, :],
    feature_names=feature_names,
    matplotlib=True
)
plt.savefig("supplement_figures/shap_force_patient10.png", dpi=300)

