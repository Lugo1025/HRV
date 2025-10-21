import numpy as np
from sklearn.metrics import roc_auc_score, f1_score
from sklearn.model_selection import StratifiedKFold

def stratified_bootstrap_ci(model, X, y, n_boot=2000, n_splits=5, random_state=42):
    """
    Compute 95% confidence intervals for AUC and F1-score using stratified bootstrap.
    
    Parameters
    ----------
    model : sklearn-compatible classifier
        Predefined model (e.g., trained ANN, LogisticRegression, etc.)
    X : ndarray
        Feature matrix (n_samples x n_features)
    y : ndarray
        Binary outcome vector (0 = deceased, 1 = survived)
    n_boot : int
        Number of bootstrap replicates (default = 2000)
    n_splits : int
        Number of folds for stratified cross-validation (default = 5)
    random_state : int
        Random seed for reproducibility
    
    Returns
    -------
    auc_mean, auc_ci, f1_mean, f1_ci : tuple
        Mean values and 95% confidence intervals for AUC and F1-score
    """

    rng = np.random.RandomState(random_state)
    auc_scores, f1_scores = [], []

    for i in range(n_boot):
        # Stratified bootstrap resampling
        idx = rng.choice(np.arange(len(y)), size=len(y), replace=True)
        X_res, y_res = X[idx], y[idx]

        # Preserve class ratio within folds
        skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=rng.randint(0, 1e6))
        y_true_all, y_pred_all = [], []

        for train_idx, test_idx in skf.split(X_res, y_res):
            model.fit(X_res[train_idx], y_res[train_idx])
            y_pred_prob = model.predict_proba(X_res[test_idx])[:, 1]
            y_pred_bin = (y_pred_prob >= 0.5).astype(int)
            y_true_all.extend(y_res[test_idx])
            y_pred_all.extend(y_pred_prob)

        # Compute metrics for this bootstrap sample
        auc_scores.append(roc_auc_score(y_true_all, y_pred_all))
        f1_scores.append(f1_score(y_true_all, np.array(y_pred_all) >= 0.5))

    # Compute mean and percentile-based 95% CIs
    def ci_bounds(values):
        return (np.mean(values), np.percentile(values, 2.5), np.percentile(values, 97.5))

    auc_mean, auc_low, auc_high = ci_bounds(auc_scores)
    f1_mean, f1_low, f1_high = ci_bounds(f1_scores)

    print(f"AUC: {auc_mean:.3f} (95% CI {auc_low:.3f}–{auc_high:.3f})")
    print(f"F1 : {f1_mean:.3f} (95% CI {f1_low:.3f}–{f1_high:.3f})")

    return (auc_mean, (auc_low, auc_high)), (f1_mean, (f1_low, f1_high))

