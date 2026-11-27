"""Load the approved configuration and expose it as the single source of every threshold.

No scientific constant is written in Python anywhere in this package: every number comes from
config/decision_contract.yaml or config/liability_tiers.yaml through this module. The loader
also verifies that the two rule files still match the hashes pinned in the frozen
config/benchmarks.yaml, so a silent edit to a rule file cannot pass unnoticed into a result.

Vocabulary (config/decision_contract.yaml is authoritative):
  expression_state      unmeasured | no_qualified_units | undetected |
                        detected_below_threshold | above_threshold
  compartment_evidence  positive | negative_adequate | negative_inadequate |
                        unmeasured | no_qualified_units
  gate decision         flagged | insufficient_evidence | eligible_for_exploratory_ranking
"""
from __future__ import annotations

import hashlib
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[2]
CONFIG = REPO / "config"

# --- state vocabularies (names only; every threshold and mapping comes from the YAML) -------
UNMEASURED = "unmeasured"
NO_QUALIFIED_UNITS = "no_qualified_units"
UNDETECTED = "undetected"
DETECTED_BELOW_THRESHOLD = "detected_below_threshold"
ABOVE_THRESHOLD = "above_threshold"
EXPRESSION_STATES = (UNMEASURED, NO_QUALIFIED_UNITS, UNDETECTED,
                     DETECTED_BELOW_THRESHOLD, ABOVE_THRESHOLD)

POSITIVE = "positive"
NEGATIVE_ADEQUATE = "negative_adequate"
NEGATIVE_INADEQUATE = "negative_inadequate"
COMPARTMENT_STATES = (POSITIVE, NEGATIVE_ADEQUATE, NEGATIVE_INADEQUATE,
                      UNMEASURED, NO_QUALIFIED_UNITS)

FLAGGED = "flagged"
INSUFFICIENT_EVIDENCE = "insufficient_evidence"
ELIGIBLE = "eligible_for_exploratory_ranking"
GATE_STATES = (FLAGGED, INSUFFICIENT_EVIDENCE, ELIGIBLE)

# disqualification reasons (units.unit_disqualification)
TOO_FEW_CELLS = "too_few_cells"
GENE_UNMEASURED = "gene_unmeasured"
QC_FAILED = "qc_failed"
NO_ACCEPTED_ASSAY = "no_accepted_assay"

# assay keys: liability_tiers accepted_assays -> decision_contract detection_fraction keys
ASSAY_THRESHOLD_KEY = {"cell": "scRNA", "nucleus": "snRNA", "cite_seq_rna": "cite_seq_rna"}


def sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


@dataclass(frozen=True)
class Contract:
    """The approved rules, loaded once. Attribute access is read-only by convention."""
    decision: dict
    tiers: dict
    benchmarks: dict
    hashes: dict

    # ---- thresholds -------------------------------------------------------------------
    @property
    def min_cells_per_person(self) -> int:
        n = self.decision["units"]["min_cells_per_person"]
        assert n == self.tiers["floors"]["min_cells_per_person"], "min_cells_per_person disagrees"
        return int(n)

    def detection_threshold(self, assay: str, *, sensitivity: float | None = None) -> float:
        """tau for an accepted assay ('cell'/'nucleus'/'cite_seq_rna') or a threshold key."""
        key = ASSAY_THRESHOLD_KEY.get(assay, assay)
        spec = self.decision["thresholds"]["detection_fraction"][key]
        if sensitivity is not None:
            if sensitivity not in spec["sensitivity"]:
                raise ValueError(f"{sensitivity} not a prespecified sensitivity for {key}: "
                                 f"{spec['sensitivity']}")
            return float(sensitivity)
        return float(spec["primary"])

    def detection_sensitivity_grid(self, assay: str) -> list[float]:
        key = ASSAY_THRESHOLD_KEY.get(assay, assay)
        return [float(x) for x in
                self.decision["thresholds"]["detection_fraction"][key]["sensitivity"]]

    @property
    def tumor(self) -> dict:
        return self.decision["thresholds"]["tumor"]

    @property
    def tumor_detect_fraction(self) -> float:
        # thresholds.tumor.patient_detected states 0.10 in prose; the machine-readable source is
        # the scRNA detection fraction, which the contract says it mirrors deliberately.
        return self.detection_threshold("cell")

    @property
    def enrichment_ratio(self) -> float:
        return float(self.tumor["enrichment_ratio"]["primary"])

    @property
    def high_malignant_median(self) -> float:
        return float(self.tumor["high_malignant_median"])

    @property
    def bulk_expressed_tpm(self) -> float:
        return float(self.decision["thresholds"]["bulk_normal"]["expressed"]["primary"])

    @property
    def bulk_sensitivity_grid(self) -> list[float]:
        return [float(x) for x in
                self.decision["thresholds"]["bulk_normal"]["expressed"]["sensitivity"]]

    @property
    def bulk_min_donors_for_clearance(self) -> int:
        return int(self.decision["thresholds"]["bulk_normal"]["min_donors_for_clearance"])

    # ---- floors -----------------------------------------------------------------------
    @property
    def pilot_min_persons(self) -> int:
        return int(self.tiers["floors"]["pilot_min_persons"])

    def floor_for(self, compartment_id: str) -> int:
        """The donor floor that applies to a compartment, honouring pilot_floor_override."""
        c = self.compartment(compartment_id)
        ov = c.get("pilot_floor_override")
        return int(ov["value"]) if ov else self.pilot_min_persons

    def floor_default_for(self, compartment_id: str) -> int:
        """The default floor, reported alongside any override (liability_tiers floors)."""
        return self.pilot_min_persons

    def floor_status_for(self, compartment_id: str) -> str | None:
        ov = self.compartment(compartment_id).get("pilot_floor_override")
        return ov["status"] if ov else None

    # ---- compartments -----------------------------------------------------------------
    @property
    def compartments(self) -> list[dict]:
        return self.tiers["compartments"]

    def compartment(self, compartment_id: str) -> dict:
        for c in self.compartments:
            if c["id"] == compartment_id:
                return c
        raise KeyError(f"unknown compartment: {compartment_id}")

    def compartment_ids(self, *, tier: str | None = None, role: str | None = None) -> list[str]:
        return [c["id"] for c in self.compartments
                if (tier is None or c["tier"] == tier) and (role is None or c["role"] == role)]

    # ---- organ bulk -------------------------------------------------------------------
    @property
    def organ_bulk(self) -> dict:
        return self.tiers["organ_bulk"]["organs"]

    @property
    def no_bulk_organs(self) -> set[str]:
        return set(self.decision["bulk_normal"]["no_bulk_organs"])

    def gtex_tissues(self, organ: str) -> list[dict]:
        return self.organ_bulk[organ]["tissues"]

    # ---- gate tables ------------------------------------------------------------------
    def gate_table(self, kind: str) -> dict:
        """kind: 'required_compartment' | 'supporting_compartment' | 'organ_bulk'."""
        return self.decision["gate"][kind]

    @property
    def hsc(self) -> dict:
        return self.decision["hsc"]


@lru_cache(maxsize=1)
def load(verify_hashes: bool = True) -> Contract:
    """Load the approved configuration. Raises if a rule file no longer matches its pin."""
    dec = yaml.safe_load((CONFIG / "decision_contract.yaml").read_text())
    tie = yaml.safe_load((CONFIG / "liability_tiers.yaml").read_text())
    ben = yaml.safe_load((CONFIG / "benchmarks.yaml").read_text())
    hashes = {name: sha256(CONFIG / f"{name}.yaml")
              for name in ("decision_contract", "liability_tiers", "benchmarks")}
    if verify_hashes and ben.get("status") == "frozen":
        for name, spec in ben["rule_files"].items():
            pinned = spec["sha256_at_freeze"]
            if pinned and pinned != hashes[name]:
                raise RuntimeError(
                    f"{spec['path']} does not match the hash pinned in the frozen "
                    f"benchmarks.yaml ({pinned[:16]} != {hashes[name][:16]}). The rule file was "
                    f"edited after the freeze; re-freeze deliberately or restore it.")
    for s in dec["expression_state"]:
        if s not in EXPRESSION_STATES and s not in ("below_threshold", "unassessable_pair"):
            raise RuntimeError(f"unknown expression_state in config: {s}")
    return Contract(decision=dec, tiers=tie, benchmarks=ben, hashes=hashes)
