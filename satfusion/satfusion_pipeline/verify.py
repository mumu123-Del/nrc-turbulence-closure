"""Inference-only reproduction: recompute the committed test cases from raw public data and compare.

    python -m satfusion_pipeline.verify            # all six test times
    python -m satfusion_pipeline.verify A1 B2      # a subset
"""
import json
import platform
import sys

from .evaluate import CASES, T, nowcast_score, scene, score


def main(names):
    ref = json.load(open("satfusion_results/stereo_test.json"))["cases"]
    bad = 0
    print("host:", platform.node(), platform.machine(), "python", platform.python_version())
    for name, box, t in CASES["test"]:
        if names and name not in names:
            continue
        st, nc = score(scene(box, T(t))), nowcast_score(box, T(t))
        pairs = [(k, st[k], ref[name]["stereo"][k]) for k in ("clear_median_abs_km", "stereo_vs_acha_medae_km", "naive_vs_acha_medae_km")]
        pairs += [(f"rmse_flow_{k}", nc[k]["rmse_flow"], ref[name]["nowcast"][k]["rmse_flow"]) for k in ("30", "60")]
        diff = max(abs(a - b) for _, a, b in pairs)
        ok = diff < 0.05
        bad += not ok
        print(name, t, "OK " if ok else "DIFF", f"max|delta|={diff:.4f}", " ".join(f"{k}={a:.3f}" for k, a, _ in pairs), flush=True)
    print("verification", "PASSED" if not bad else f"FAILED ({bad} cases)")
    sys.exit(bool(bad))


if __name__ == "__main__":
    main(sys.argv[1:])
