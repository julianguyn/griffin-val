"""Predict ER status from Griffin coverage files with the published Griffin model.

Reads   data/rawdata/cfDNA/<cohort>/<sample>/<sample>.GC_corrected.coverage.tsv
Writes  data/procdata/er_status_features.tsv     (12 model features per sample)
        data/results/er_status_predictions.tsv   (one prediction per sample)
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data/rawdata/cfDNA"
MODEL_FILE = ROOT / "data/procdata/griffin/model.json"
VALIDATION_DIR = ROOT / "data/rawdata/griffin"

# our site_name -> (name used by the model, number of sites in the authors' list)
SITES = {
    "ER_negative_hematopoietic": ("ER_neg_heme.5e-4_qval", 22365),
    "ER_positive_hematopoietic": ("ER_pos_heme.5e-4_qval", 9930),
    "ER_positive_non_hematopoietic": ("ER_pos_specific.5e-4_qval", 18240),
    "ER_negative_non_hematopoietic": ("ER_neg_specific.5e-4_qval", 19347),
}
FEATURES = ["central_coverage", "mean_coverage", "amplitude"]


def load_sample(path: Path) -> dict:
    """Turn one sample's 4-row coverage file into a single row of 12 features."""
    df = pd.read_csv(path, sep="\t").set_index("site_name")
    if sorted(df.index) != sorted(SITES):
        raise ValueError(f"{path}: unexpected sites {list(df.index)}")
    if set(df["correction"]) != {"GC_corrected"} or df["CNA_normalization"].any():
        raise ValueError(f"{path}: must be GC corrected without CNA normalization")

    row = {"sample": path.parent.name, "cohort": path.parents[1].name}
    if set(df["sample"]) != {row["sample"]}:
        raise ValueError(f"{path}: sample column does not match folder name")
    for site, (model_site, n_sites) in SITES.items():
        if df.loc[site, "number_of_sites"] != n_sites:
            raise ValueError(f"{path}: {site} does not have {n_sites} sites")
        for feature in FEATURES:
            row[f"{feature}_{model_site}"] = df.loc[site, feature]
    return row


def predict(features: pd.DataFrame, model: dict) -> pd.DataFrame:
    """Scale features with the training mean/SD, then apply the logistic model."""
    params = pd.DataFrame(model["features"]).T
    x = features[params.index]
    if x.isna().any(axis=None):
        raise ValueError("missing feature values")
    z = (x - params["mean"]) / params["scale"]
    prob = 1 / (1 + np.exp(-(z @ params["coef"] + model["intercept"])))
    return pd.DataFrame(
        {
            "probability_ER_positive": prob,
            "predicted_ER_status": np.where(prob > 0.5, "ER+", "ER-"),
            # distance of the most unusual feature from the training mean, in SDs
            "max_abs_z": z.abs().max(axis=1),
        }
    )


def check_against_authors(model: dict) -> None:
    """Stop unless we reproduce the authors' published validation predictions."""
    x = pd.read_csv(VALIDATION_DIR / "authors_validation_features.tsv", sep="\t")
    y = pd.read_csv(VALIDATION_DIR / "authors_validation_predictions.tsv", sep="\t")
    ours = predict(x.set_index("sample"), model)["probability_ER_positive"]
    theirs = y.set_index("sample")["probability"].reindex(ours.index)
    diff = (ours - theirs).abs().max(skipna=False)
    if not diff < 1e-6:
        raise RuntimeError(f"model does not reproduce published results ({diff=})")
    print(f"Model check passed: {len(ours)} published predictions, max diff {diff:.1e}")


def main() -> None:
    model = json.loads(MODEL_FILE.read_text())
    check_against_authors(model)

    files = sorted(RAW.glob("*/*/*.GC_corrected.coverage.tsv"))
    if not files:
        raise FileNotFoundError(f"no GC_corrected coverage files under {RAW}")
    features = pd.DataFrame([load_sample(f) for f in files]).set_index("sample")
    if features.index.has_duplicates:
        raise ValueError("duplicate sample names")
    results = features[["cohort"]].join(predict(features, model))

    for df, out in [
        (features, ROOT / "data/procdata/er_status_features.tsv"),
        (results, ROOT / "data/results/er_status_predictions.tsv"),
    ]:
        out.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(out, sep="\t")
        print(f"Wrote {len(df)} samples to {out.relative_to(ROOT)}")
    print(results.groupby("cohort")["predicted_ER_status"].value_counts().to_string())


if __name__ == "__main__":
    main()
