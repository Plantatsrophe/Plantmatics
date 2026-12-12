"""Universal ecological data intake, spatial/tabular sniffing, and canonical 5-layer IR (`Plantmatics 2.0`)."""

from plantmatics.ecology.intake.canonical_eco_bundle import (
    CLIMATE_SCENARIO_PRESETS,
    GLOBAL_ECO_LAYER_DOMAINS,
    EcologicalDatasetBundle,
    EcologicalDatasetProfile,
    build_ecological_bundle,
    inspect_ecological_inputs,
    stage_ecological_bundle,
)
from plantmatics.ecology.intake.eco_format_sniffer import (
    DetectedEcologicalFile,
    scan_ecological_inputs,
    sniff_ecological_file,
)

__all__ = [
    "CLIMATE_SCENARIO_PRESETS",
    "DetectedEcologicalFile",
    "EcologicalDatasetBundle",
    "EcologicalDatasetProfile",
    "GLOBAL_ECO_LAYER_DOMAINS",
    "build_ecological_bundle",
    "inspect_ecological_inputs",
    "scan_ecological_inputs",
    "sniff_ecological_file",
    "stage_ecological_bundle",
]
