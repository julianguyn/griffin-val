"""Convert pretrained Griffin ER status model from pickle to JSON.
    python workflow/scripts/convert_er_model_to_json.py [output.json]
"""

import hashlib
import io
import json
import pickle
import sys
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "data/procdata/griffin/model.json"

COMMIT = "75467e438a88029206d8d778ddce05eb0ab6efa8"
REPO = "adoebley/Griffin_analyses"
RAW_URL = f"https://raw.githubusercontent.com/{REPO}/{COMMIT}"

# path in the authors' repo
SCALER = "final_models/ER_status/ER_status_scaler.pkl"
MODEL = "final_models/ER_status/ER_status_model.pkl"
TRAINING = (
    "MBC/ATAC_nucleosome_profiling/analysis/merged_data/5e-4_qval_reformatted.txt"
)
SHA256 = {
    SCALER: "b0d5940ae2fde416cf0b762bef16b56e2059c414d11d50b8d6c79f7f82c44521",
    MODEL: "8294f24452a517ab84a5da1003fe9f394cd88a3377381f700ac53f04496bf786",
    TRAINING: "10fd82b8daf3068b1607445f16cdcd9d8da84f5781dce8dc54bb2b414482b4a9",
}


def download(path: str) -> bytes:
    with urllib.request.urlopen(f"{RAW_URL}/{path}", timeout=60) as response:
        content = response.read()
    if hashlib.sha256(content).hexdigest() != SHA256[path]:
        raise RuntimeError(f"checksum mismatch: {path}")
    return content


def main() -> None:
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_OUT
    scaler = pickle.loads(download(SCALER))
    model = pickle.loads(download(MODEL))

    training = pd.read_csv(io.BytesIO(download(TRAINING)), sep="\t")
    prefixes = ("central_cov", "mean_cov", "amplitude")
    names = [c for c in training.columns if c.startswith(prefixes)]

    if abs(training[names].mean().to_numpy() - scaler.mean_).max() > 1e-12:
        raise RuntimeError("feature order does not match the scaler")

    converted = {
        "source": f"https://github.com/{REPO}/tree/{COMMIT}/final_models/ER_status",
        "note": "Parameters copied unchanged from ER_status_scaler.pkl and "
        "ER_status_model.pkl. probability = P(ER+).",
        "intercept": float(model.intercept_[0]),
        "features": {
            name: {"mean": float(mean), "scale": float(scale), "coef": float(coef)}
            for name, mean, scale, coef in zip(
                names, scaler.mean_, scaler.scale_, model.coef_[0], strict=True
            )
        },
    }
    out.write_text(json.dumps(converted, indent=2))
    print(f"Wrote {len(names)} features to {out}")


if __name__ == "__main__":
    main()
