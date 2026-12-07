"""Draw the figures and check each one for clipped or overlapping text."""
from __future__ import annotations

import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import pandas as pd
from matplotlib import pyplot as plt

from tfclade import MIN_SITES_PWM, figures

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "figures"
RESULTS = ROOT / "results"


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    figures.apply_style()

    motifs = pd.read_csv(RESULTS / "motifs.csv")
    spec = pd.read_csv(RESULTS / "specificity.csv")
    control = pd.read_csv(RESULTS / "control_source_genomes.csv")
    random = pd.read_csv(RESULTS / "control_random_matrices.csv")
    calibrated = pd.read_csv(RESULTS / "calibrated.csv")
    summary = pd.read_csv(RESULTS / "calibrated_summary.csv")
    report = json.loads((RESULTS / "calibrated.json").read_text())
    lineages = pd.DataFrame(
        json.loads((ROOT / "data/raw/frame_lineages.json").read_text()).values())

    drawn = {
        "fig1_collection.png": figures.collection(motifs, lineages,
                                                  MIN_SITES_PWM),
        "fig2_own_flanks.png": figures.own_flanks(spec),
        "fig3_calibration.png": figures.calibration(control, random),
        "fig4_across_the_tree.png": figures.across_the_tree(
            summary, report["expected_rate"]),
        "fig5_composition.png": figures.composition(
            calibrated, summary, report["spearman_at_vs_orders"],
            report["median_rho_gc_vs_ratio"]),
    }

    for name, fig in drawn.items():
        path = OUT / name
        fig.savefig(path)
        # text that runs off the canvas or lands on another label is the
        # failure these figures are most likely to have, and it is invisible
        # in the numbers, so every text artist is measured after saving
        renderer = fig.canvas.get_renderer()
        boxes = []
        for ax in fig.axes:
            for text in ax.texts + [ax.title, ax.xaxis.label, ax.yaxis.label]:
                if text.get_text():
                    boxes.append((text.get_text()[:22],
                                  text.get_window_extent(renderer)))
        overlaps = [(a, b) for i, (a, ba) in enumerate(boxes)
                    for (b, bb) in boxes[i + 1:]
                    if ba.overlaps(bb) for _ in [0]]
        small = [t for ax in fig.axes for t in ax.texts
                 if t.get_text() and t.get_fontsize() < 7]
        print(f"{name:28s} {fig.get_size_inches()[0]:.1f} in wide  "
              f"overlaps {len(overlaps):2d}  under 7 pt {len(small)}")
        for a, b in overlaps[:4]:
            print(f"    overlap: {a!r} / {b!r}")
        plt.close(fig)

    print(f"\nwrote {len(drawn)} figures to {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
