from __future__ import annotations

import hashlib
from pathlib import Path

import pandas as pd
from scipy.stats import wilcoxon


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "source_data"
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)


def load(name: str) -> pd.DataFrame:
    path = SOURCE / name
    if not path.exists():
        raise FileNotFoundError(path)
    return pd.read_csv(path)


checks: list[dict[str, object]] = []


def record(name: str, observed: object, expected: object, passed: bool) -> None:
    checks.append({"check": name, "observed": observed, "expected": expected, "passed": passed})
    if not passed:
        raise AssertionError(f"{name}: observed={observed!r}, expected={expected!r}")


qc = load("FigureS1_sample_QC.csv")
record("QC final-cell arithmetic", True, True, bool((qc["cells_final"] == qc["cells_after_qc"] - qc["predicted_doublets"]).all()))
totals = qc.groupby("cohort")["cells_final"].sum().to_dict()
record("GSE135337 retained cells", totals.get("GSE135337"), 40788, totals.get("GSE135337") == 40788)
record("GSE222315 retained cells", totals.get("GSE222315"), 69951, totals.get("GSE222315") == 69951)

edge = load("Figure3A_GSE135337_pseudobulk_edgeR.csv")
record("Discovery edgeR rows", len(edge), 3348, len(edge) == 3348)
up = int(((edge.FDR < 0.05) & (edge.logFC > 0)).sum())
down = int(((edge.FDR < 0.05) & (edge.logFC < 0)).sum())
record("Discovery upregulated genes at FDR<0.05", up, 306, up == 306)
record("Discovery downregulated genes at FDR<0.05", down, 316, down == 316)

rep = load("Figure4B_GSE222315_patient_paired_signature.csv").pivot(index="patient_id", columns="state", values="signature_score")
deltas = rep["Macrophage"] - rep["Other myeloid"]
rep_test = wilcoxon(
    rep["Macrophage"], rep["Other myeloid"], alternative="two-sided",
    method="approx", correction=True
)
record("Replication eligible patients", len(rep), 9, len(rep) == 9)
record("Replication all paired differences positive", int((deltas > 0).sum()), 9, bool((deltas > 0).all()))
record("Replication Wilcoxon P", round(float(rep_test.pvalue), 6), 0.0092, abs(float(rep_test.pvalue) - 0.0092) < 0.002)

internal = load("FigureS6A_internal_programme_patient_pairs.csv")
for cohort, expected_n in (("GSE135337", 5), ("GSE222315", 9)):
    wide = internal[internal.cohort == cohort].pivot(index="patient_id", columns="axis_group", values="programme_score")
    delta = wide["Axis-high"] - wide["Axis-low"]
    record(f"{cohort} internal-axis eligible patients", len(wide), expected_n, len(wide) == expected_n)
    record(f"{cohort} internal-axis positive differences", int((delta > 0).sum()), expected_n, bool((delta > 0).all()))

lineages = load('FigureS7A_patient_lineage_CD44_summary.csv')
record('CD44 tissue column retained', 'tissue' in lineages, True, 'tissue' in lineages)
tumour = lineages[lineages.tissue.eq('Tumor')]
for cohort, total, epi, macro in [('GSE135337',35044,34306,269),('GSE222315',69951,28329,3301)]:
    sub = tumour[tumour.dataset.eq(cohort)]
    record(f'{cohort} tumour-only cells', int(sub.n_cells.sum()), total, int(sub.n_cells.sum()) == total)
    for lin, n in [('Epithelial',epi),('Macrophage',macro)]:
        value = int(sub[sub.lineage.eq(lin)].n_cells.sum())
        record(f'{cohort} {lin} cells', value, n, value == n)
p4 = tumour[tumour.dataset.eq('GSE135337') & tumour.patient_id.eq('P4')]
value = int(p4[p4.lineage.eq('Macrophage')].n_cells.iloc[0])
record('P4 tumour macrophages', value, 2, value == 2)

manifest = []
for path in sorted(SOURCE.glob("*.csv")):
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    frame = pd.read_csv(path)
    manifest.append({"file": path.name, "sha256": digest, "rows": len(frame), "columns": len(frame.columns)})
pd.DataFrame(manifest).to_csv(ROOT / "MANIFEST.csv", index=False)
pd.DataFrame(checks).to_csv(RESULTS / "source_data_verification.tsv", sep="\t", index=False)
print(f"PASS: {len(checks)} checks; {len(manifest)} Source Data files indexed")
