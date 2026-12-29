"""The figure in the README, from results/study.json. Needs matplotlib.

    python3 scripts/plot.py        (after make study)
"""

import argparse
import json
import pathlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parent.parent
BLUE, RED, GREY, GREEN, ORANGE = "#1a73e8", "#d93025", "#5f6368", "#188038", "#f29900"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", type=pathlib.Path, default=ROOT / "results/study.json")
    parser.add_argument("--out", type=pathlib.Path, default=ROOT / "docs/overview.png")
    arguments = parser.parse_args()
    if not arguments.results.exists():
        raise SystemExit(f"{arguments.results} is missing: run `make study` first")
    results = json.loads(arguments.results.read_text())
    figure, ((broad, refit), (warm, smooth)) = plt.subplots(2, 2, figsize=(13, 9))

    def scene(name):
        return [row for row in results["broad"] if row["scene"] == name]
    counts = [row["boxes"] for row in scene("scattered")]
    broad.plot(counts, [row["brute"] for row in scene("scattered")], "o-", color=GREY, label="every pair")
    broad.plot(counts, [row["sweep"] for row in scene("scattered")], "s-", color=ORANGE, label="sort and sweep, boxes scattered")
    broad.plot(counts, [row["sweep"] for row in scene("slab")], "s--", color=ORANGE, label="sort and sweep, boxes in a slab")
    broad.plot(counts, [row["tree"] for row in scene("scattered")], "^-", color=BLUE, label="tree, boxes scattered")
    broad.plot(counts, [row["tree"] for row in scene("slab")], "^--", color=BLUE, label="tree, boxes in a slab")
    broad.set_xscale("log")
    broad.set_yscale("log")
    broad.set_xlabel("boxes")
    broad.set_ylabel("box-against-box tests to find every overlapping pair")
    broad.set_title("Broad phase: how the work grows")
    broad.legend(frameon=False, fontsize=9)

    rounds = [row["rounds"] for row in results["refit"]]
    refit.plot(rounds, [row["refitted"] / 1000 for row in results["refit"]], "o-", color=RED, label="the first tree, refitted after each move")
    refit.plot(rounds, [row["rebuilt"] / 1000 for row in results["refit"]], "o-", color=BLUE, label="a new tree")
    refit.set_xlabel("rounds of drift (each moves every box by up to half its size)")
    refit.set_ylabel("box tests, thousands (10,000 boxes)")
    refit.set_ylim(0, None)
    refit.set_title("A tree that is only refitted goes stale")
    refit.legend(frameon=False, fontsize=9)

    for pair, colour in (("box-box", BLUE), ("lump-lump", GREEN), ("cylinder-box", ORANGE)):
        rows = [row for row in results["warm"] if row["pair"] == pair]
        steps = [row["step_deg"] for row in rows]
        warm.plot(steps, [row["cold"] for row in rows], "o--", color=colour, label=f"{pair}, from scratch")
        warm.plot(steps, [row["simplex"] for row in rows], "o-", color=colour, label=f"{pair}, from the last simplex")
    warm.set_xscale("log")
    warm.set_xticks([0.1, 1, 5, 20])
    warm.set_xticklabels(["0.1", "1", "5", "20"])
    warm.set_ylim(0, None)
    warm.set_xlabel("how far one body circles the other between queries (degrees)")
    warm.set_ylabel("support-function calls per distance query")
    warm.set_title("Remembering the last answer")
    warm.legend(frameon=False, fontsize=8.5, ncol=2, loc="upper left", bbox_to_anchor=(0.0, 0.82))

    rows = results["smooth"]["sphere-sphere"]
    names = list(rows)
    where = range(len(names))
    smooth.bar(where, [rows[name]["epa_mean"] for name in names], 0.55, color=ORANGE)
    for x, name in zip(where, names):
        smooth.text(x, rows[name]["epa_mean"] + 2, f"worst error\n{rows[name]['worst_error_overlapping']:.1g}\n{rows[name]['unreliable']} gave up",
                    ha="center", fontsize=8.5)
    smooth.set_xticks(list(where))
    smooth.set_xticklabels([name.replace("polytope tolerance ", "") for name in names])
    smooth.set_ylim(0, 1.35 * max(rows[name]["epa_mean"] for name in names))
    smooth.set_xlabel("tolerance asked of the polytope search (fraction of the shapes' size)")
    smooth.set_ylabel("polytope rounds per query, mean")
    smooth.set_title(f"Depth of two spheres as smooth shapes ({rows[names[0]]['overlapping']:,} pairs)\nAs points with radii: no polytope, exact")

    for axis in (broad, refit, warm, smooth):
        axis.grid(alpha=0.25, which="major")
        axis.spines[["top", "right"]].set_visible(False)
    figure.tight_layout()
    arguments.out.parent.mkdir(exist_ok=True)
    figure.savefig(arguments.out, dpi=120, metadata={"Software": None})


if __name__ == "__main__":
    main()
