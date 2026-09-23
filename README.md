# Single-cell RNA sequencing

Maintainable scaffold for cell/sample metadata validation, QC summaries, filtering, normalization/integration planning, and marker export. The portable reference runner is dependency-free and operates on synthetic data; the original Seurat workflow is preserved under `src/legacy/`.

## Quick start

```bash
python workflow.py --input examples/input.csv --config config/workflow.json --output output
python -m unittest discover -s tests -v
```

For real studies, retain raw counts, report every QC threshold, distinguish biological samples from cells, model donors/replicates appropriately, validate annotations, and record reference and package versions.
