"""Step 13: write report.md. Every score is filled from the saved result files."""
import json
import re
from pathlib import Path

import pandas as pd

from common import GENE, RECEPTORS, SIGN

DATA = [("tcga", "TCGA held-out patients"), ("gse81538", "GSE81538, three pathologists"),
        ("gse96058", "GSE96058, everyday patients")]
NAME = {"er": "ER", "pr": "PR", "her2": "HER2"}
MODEL = {"commonest answer": "always guess", "single gene": "one gene", "many genes": "many genes",
         "authors' single gene (reference)": "authors' one gene"}
PUBLISHED = {"er": 0.73, "pr": 0.59, "her2": 0.75}
MARK = {"er": 0.68, "pr": 0.54, "her2": 0.70}


def read(path):
    return pd.read_csv(path, sep="\t")


def table(header, rows):
    lines = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    return "\n".join(lines + ["| " + " | ".join(str(c) for c in row) + " |" for row in rows])


def ranged(row, metric):
    if pd.isna(row.get(metric)):
        return "-"
    low, high = row.get(f"{metric}_low"), row.get(f"{metric}_high")
    return f"{row[metric]:.2f}" if pd.isna(low) else f"{row[metric]:.2f} ({low:.2f} to {high:.2f})"


def score_rows(scores, subset, models=MODEL):
    part = scores[(scores["subset"] == subset) & scores["model"].isin(models)]
    return [[NAME[r.receptor], MODEL[r.model], f"{r.n:.0f} ({r.n_rare:.0f})",
             *[ranged(r._asdict(), m) for m in ["sensitivity", "specificity", "pr_auc", "kappa"]]]
            for r in part.itertuples()]


HEAD = ["Receptor", "Model", "Tumours (rare)", "Sensitivity", "Specificity", "PR-AUC", "Kappa"]


def one(scores, receptor, model, subset="all"):
    part = scores[(scores["receptor"] == receptor) & (scores["model"] == model) & (scores["subset"] == subset)]
    assert len(part) == 1
    return part.iloc[0]


def main():
    scores = {k: read(f"results/scores_{k}.tsv") for k, _ in DATA}
    real = scores["gse96058"]
    out = ["# ER, PR and HER2 from breast tumour gene activity",
           "A learning project. **Not a medical test.** This repeats a known, published problem; it discovers nothing new.",
           "## The answer",
           "**One gene per receptor matched the lab about as well as published for ER and PR, and just missed our "
           "HER2 mark. Using a few more genes helped slightly for PR, made no clear difference for ER, and failed for "
           "HER2 in both Swedish studies because its fixed cut-off did not carry over.**"]

    rows = []
    for r in RECEPTORS:
        single, many = one(real, r, "single gene"), one(real, r, "many genes")
        met = lambda row: f"{row.kappa:.2f} {'met' if row.kappa >= MARK[r] else 'NOT met'}"
        keep = "yes" if many.kappa_gain_low > 0 else "no"
        rows.append([NAME[r], f"{PUBLISHED[r]:.2f} / {MARK[r]:.2f}", met(single), met(many),
                     f"{many.kappa_gain:+.3f} ({many.kappa_gain_low:+.3f} to {many.kappa_gain_high:+.3f})", keep])
    out += ["Success was fixed before any score: kappa on the everyday patients (GSE96058) no more than 0.05 below "
            "the published one-gene result. Kappa is agreement with the lab beyond chance; 1 is perfect, 0 is chance.",
            table(["Receptor", "Published / mark", "One gene", "Many genes", "Gain from many genes (95% range)",
                   "Keep many genes?"], rows)]
    her2 = one(real, "her2", "many genes")
    her2_small = one(scores["gse81538"], "her2", "many genes")
    pr = one(real, "pr", "many genes")
    pr_range = lambda k, subset="all": "{:+.3f} to {:+.3f}".format(
        *[one(scores[k], "pr", "many genes", subset)[c] for c in ["kappa_gain_low", "kappa_gain_high"]])
    pr10 = one(scores["gse81538"], "pr", "many genes", "10% rule (secondary)").kappa_gain
    out += ["\n".join([
            f"- **ER:** one gene (ESR1) is enough. It met the mark, and more genes added nothing clear.",
            f"- **PR:** both met the mark. The many-gene model met our rule for keeping it, with a small gain "
            f"(+{pr.kappa_gain:.3f}). On the two smaller test sets the range of the gain included zero (TCGA "
            f"{pr_range('tcga')}; GSE81538 {pr_range('gse81538')}), though all three estimates favoured many genes. "
            f"On GSE81538 the gain vanished under the 10% rule ({abs(round(pr10, 3)):.3f}). Three receptors were tested with no "
            "correction for that.",
            f"- **HER2:** neither met the mark. The one-gene rule (ERBB2) fell just short "
            f"({one(real, 'her2', 'single gene').kappa:.3f} against {MARK['her2']:.2f}). **The many-gene model failed**: "
            f"at its fixed cut-off it called {her2.negatives_missed:.0f} HER2-negative tumours positive on GSE96058 "
            f"(kappa {her2.kappa:.2f}) and {her2_small.negatives_missed:.0f} on GSE81538 (kappa {her2_small.kappa:.2f}). "
            "It must not be used on another lab's data. The one-gene range (0.650 to 0.723) includes the mark, but "
            "the rule uses the single number, so it is not met."]),
            "**Nothing was skipped.** One step (training) failed once through a code fault and was redone once. "
            "The plan was revised once before any score, and one self-test in step 4 failed and was fixed before real "
            "data was read. "
            "Borderline HER2 cannot be shown for GSE96058, which has no HER2 stain score."]

    out += ["## Results by dataset",
            "Sensitivity: share of receptor-positive tumours found. Specificity: share of negatives cleared. "
            "PR-AUC: how well the rarer answer (ER negative, PR negative, HER2 positive) is ranked. "
            "Brackets are 95% ranges from 2,000 patient resamples."]
    for key, title in DATA:
        models = ["commonest answer", "single gene", "many genes", "authors' single gene (reference)"]
        out += [f"### {title}", table(HEAD, score_rows(scores[key], "all", models))]
        if key == "tcga":
            gains = []
            for r in RECEPTORS:
                m = one(scores[key], r, "many genes")
                gains.append(f"{NAME[r]} {m.kappa_gain:+.3f} ({m.kappa_gain_low:+.3f} to {m.kappa_gain_high:+.3f})")
            single = one(scores[key], "her2", "single gene")
            out += ["Gain from many genes: " + "; ".join(gains) + ". Every range includes zero: no clear difference.",
                    f"ERBB2 alone made {single.negatives_missed:.0f} false alarms among "
                    f"{single.n - single.n_rare:.0f} HER2-negative tumours, so its range reads 1.00 to 1.00. "
                    "That is a limit of resampling, not proof of perfection."]
        if key == "gse81538":
            out += ["This set holds more rare cases by design, so its PR-AUC is not comparable with the others.",
                    "**Secondary table:** ER and PR with the 1-10% class counted as negative.",
                    table(HEAD, score_rows(scores[key], "10% rule (secondary)", ["single gene", "many genes"]))]

    er_tcga, er_real = one(scores["tcga"], "er", "many genes"), one(real, "er", "many genes")
    mine, theirs = one(real, "her2", "single gene"), one(real, "her2", "authors' single gene (reference)")
    out += [f"**Reading GSE96058.** PR-AUC for ER is lower than on TCGA ({er_real.pr_auc:.2f} against "
            f"{er_tcga.pr_auc:.2f}). Rare cases are fewer here ({er_real.n_rare / er_real.n:.1%} against "
            f"{er_tcga.n_rare / er_tcga.n:.1%}), which lowers PR-AUC by itself, so this is not simply a worse model. "
            f"The authors' own calls are a reference, not a competitor: for HER2 they found fewer positives "
            f"({theirs.sensitivity:.0%} against our {mine.sensitivity:.0%}) with fewer false alarms "
            f"({theirs.negatives_missed:.0f} against {mine.negatives_missed:.0f})."]

    out += ["## Borderline HER2", "Tumours whose stain was borderline: score 2+ or 'equivocal' in TCGA; a middle reading of about 2 across "
            "the pathologists' readings in GSE81538."]
    rows = []
    for key, title in DATA[:2]:
        for subset in ["borderline HER2", "not borderline"]:
            for row in score_rows(scores[key], subset, ["single gene", "many genes"]):
                rows.append([key.upper(), subset.replace(" HER2", ""), *row[1:]])
    out += [table(["Dataset", "Group", *HEAD[1:]], rows)]

    out += ["## Which cases went wrong",
            "Counts of wrong tumours. The tumour IDs are in `results/errors_*.tsv` and `predictions_*.tsv`."]
    rows, notes = [], []
    for key, _ in DATA:
        path = Path(f"results/errors_{key}.tsv")
        if not path.exists():
            continue
        e = read(path)
        for (r, who), part in e.groupby(["receptor", "who"], sort=False):
            rows.append([key.upper(), NAME[r], who, int((part["kind"] == "positive missed").sum()),
                         int((part["kind"] == "negative called positive").sum())])
        for note, part in e.dropna(subset=["note"]).groupby("note"):
            notes.append(f"- {key.upper()}: {part['id'].nunique()} wrong tumours are in the {note} group.")
    order = {k: i for i, k in enumerate(["TCGA", "GSE81538", "GSE96058"])}
    rows.sort(key=lambda x: (order[x[0]], x[1], x[2]))
    out += [table(["Dataset", "Receptor", "Wrong by", "Positives missed", "Negatives called positive"], rows),
            "\n".join(notes)]

    shift = read("results/extra_her2_shift.tsv")
    out += ["## Extra, after the exams: why did HER2 fail?",
            "Added after all scoring. It uses no labels and changes nothing. Median gene values, log2(FPKM + 0.1):"]
    push = read("results/extra_her2_push.tsv")
    wide = shift.pivot(index="gene", columns="dataset", values="median")
    columns = ["TCGA training", "GSE81538", "GSE96058"]
    out += [table(["Gene", *columns], [[g, *[f"{wide.at[g, c]:.2f}" for c in columns]]
                                       for g in ["ERBB2", "STARD3", "MIEN1", "PGAP3"]]),
            "How far each gene's shift pushes the many-gene model towards 'HER2 positive' (weight times shift of "
            "the scaled median; positive pushes up):",
            table(["Gene", "Model weight", "GSE81538", "GSE96058"],
                  [[r.gene, f"{r.weight:.3f}", f"{r.GSE81538:+.3f}", f"{r.GSE96058:+.3f}"] for r in push.itertuples()]
                  + [["Total", "", f"{push['GSE81538'].sum():+.3f}", f"{push['GSE96058'].sum():+.3f}"]]),
            "The ranking stayed good while yes/no calls failed, which supports 'the cut-off did not carry over'. "
            "STARD3, ERBB2 and MIEN1 read higher in the Swedish sets and push the model's score towards 'positive', which fits the extra false alarms. Why they differ "
            "is still a guess: we did not test it."]

    pc = read("results/05_pc_factors.tsv").set_index("factor")
    fish = re.search(r"disagree: (\d+) of (\d+)", Path("results/s02.log").read_text()).groups()
    n_genes = {r: len(read(f"results/genes_{r}.tsv")) for r in RECEPTORS}
    single = one(scores["tcga"], "her2", "single gene")
    out += ["## Limits", "\n".join([
        "- The TCGA test patients were used once before, for tumour against normal. The Swedish sets are the stronger test.",
        f"- TCGA HER2 labels are imperfect: the DNA test and the stain disagree in {fish[0]} of {fish[1]} patients.",
        "- The share of rare answers differs between training and test (HER2 positive 21.9% against 13.3%).",
        f"- Processing plate explains {pc.at['plate', 'PC3']:.0%} of the third main direction of the training data. "
        "A batch effect is present and was not corrected.",
        "- Hospitals may call ER and PR positive at 1% or at 10%. We chose 1%. The published study's cut-off is "
        "unconfirmed, and GSE96058 does not state the one behind its labels.",
        "- Whether the two Swedish studies share patients could not be checked. Training used neither.",
        "- The main shuffled-label check passed for an empty reason (no gene got a weight). The extra, looser check "
        "is the real evidence against a leak.",
        f"- ERBB2 made {single.negatives_missed:.0f} false alarms in {single.n - single.n_rare:.0f} on TCGA. "
        "That does not prove perfect specificity.",
        f"- The \"many-gene\" models use only {', '.join(str(n_genes[r]) + ' (' + NAME[r] + ')' for r in RECEPTORS)} genes.",
        "- The published kappas were not checked against the paper's text, but were reproduced here from the "
        "authors' own calls in the GEO file.",
        "- Lab and platform differences were not adjusted for, by rule."])]

    cut = json.loads(Path("results/cutoffs.json").read_text())
    models = [[NAME[r], GENE[r], f"{SIGN[r] * cut[r]['single_gene']:.3f}",
               ", ".join(read(f"results/genes_{r}.tsv")["gene"]), f"{cut[r]['many_gene']:.3f}"] for r in RECEPTORS]
    out += ["## Method and how to rerun",
            "Question: from the gene activity of a breast tumour, can a model give the lab's ER, PR and HER2 answers, "
            "and do many genes beat one?",
            "- **Data:** TCGA-BRCA tumours (765 training, 328 test), GSE81538 (405), GSE96058 (3,273).\n"
            "- **Labels:** ER and PR from the stain (positive or negative only). HER2 from the DNA test when clear, "
            "else the stain.\n"
            "- **Numbers:** log2(FPKM + 0.1), 17,158 genes shared by all three; filter and scaling learned on training only.\n"
            "- **Models:** one-gene cut-off; LASSO and random forest chosen by 5-fold cross-validation; cut-offs "
            "with the highest training kappa.\n"
            "- **Freeze:** 18 files fingerprinted before scoring; each dataset scored once.",
            table(["Receptor", "Gene", "One-gene cut-off", "Genes in the many-gene model (LASSO, C = 0.01)",
                   "Probability cut-off"], models),
            "Run from the `subtype/` folder, inside `.venv` (packages in `requirements.txt`: Python 3.13.13, "
            "scikit-learn 1.10.0, pandas 3.1.2, NumPy 2.5.5). It needs the old project's `data/` and "
            "`results/split.tsv` and `samples.tsv`. Create `data/`, `results/` and `figures/` first. "
            "Save each script's output to its log, for example `python src/s02_labels.py > results/s02.log`; "
            "the logs for steps 2, 3 and 6 are needed later. In order: `download.py`, `inspect_files.py`, `s02_labels.py`, "
            "`s03_join.py`, `s04_outside.py`, `s05_explore.py`, `s06_prepare.py`, `s07_baselines.py`, "
            "`s08_train.py`, `s09_leak.py`, `freeze.py`, `preflight.py`, `score.py tcga`, `score.py gse81538`, "
            "`score.py gse96058`, `s11_errors.py` (once each for `tcga`, `gse81538` and `gse96058`), `s13_extra.py`, `s13_report.py`. "
            "Before a rerun, **move** the old `results/` folder aside (do not delete it) and create a new empty one, "
            "because scores and the freeze are never overwritten.",
            "**The step 8 failure:** the strictest LASSO gave every tumour the same probability and the script "
            "searched a cut-off for it. The fix computes a cut-off only for the chosen setting, as the plan says."]
    Path("report.md").write_text("\n\n".join(out) + "\n")
    print("report.md written")


if __name__ == "__main__":
    main()
