# Step-by-step guide: Single-cell RNA-seq

## Before execution

- Approve the analysis population, endpoint/contrast, units, missing-data rule, multiplicity strategy, and random seed.
- Validate identifiers before joins and confirm the independent experimental unit.
- Record input, configuration, reference, and code checksums.

## 1. Validate matrix and cell metadata

**Inputs:** verified artifacts from the previous step, with schema and checksum recorded.
**Action:** perform only this stage using frozen configuration and a clean run directory.
**Output:** a machine-readable table/object plus log entries sufficient to trace row/sample attrition.
**Acceptance:** command succeeds; required columns and counts are present; warnings and exclusions are reviewed.
## 2. Calculate pre-filter QC metrics

**Inputs:** verified artifacts from the previous step, with schema and checksum recorded.
**Action:** perform only this stage using frozen configuration and a clean run directory.
**Output:** a machine-readable table/object plus log entries sufficient to trace row/sample attrition.
**Acceptance:** command succeeds; required columns and counts are present; warnings and exclusions are reviewed.
## 3. Filter with recorded thresholds

**Inputs:** verified artifacts from the previous step, with schema and checksum recorded.
**Action:** perform only this stage using frozen configuration and a clean run directory.
**Output:** a machine-readable table/object plus log entries sufficient to trace row/sample attrition.
**Acceptance:** command succeeds; required columns and counts are present; warnings and exclusions are reviewed.
## 4. Normalize/integrate and reduce dimensions

**Inputs:** verified artifacts from the previous step, with schema and checksum recorded.
**Action:** perform only this stage using frozen configuration and a clean run directory.
**Output:** a machine-readable table/object plus log entries sufficient to trace row/sample attrition.
**Acceptance:** command succeeds; required columns and counts are present; warnings and exclusions are reviewed.
## 5. Annotate clusters and export markers

**Inputs:** verified artifacts from the previous step, with schema and checksum recorded.
**Action:** perform only this stage using frozen configuration and a clean run directory.
**Output:** a machine-readable table/object plus log entries sufficient to trace row/sample attrition.
**Acceptance:** command succeeds; required columns and counts are present; warnings and exclusions are reviewed.

## Final review

Perform structural, numerical, and scientific review. Archive the run manifest, environment/session information, logs, tables, figure source data, and reviewer disposition together.
