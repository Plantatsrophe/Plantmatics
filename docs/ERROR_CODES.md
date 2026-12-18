# Plantmatics Error Code Reference (`PM-<DOMAIN>-<NNN>`)

I maintain this single-source error reference from `plantmatics/core/errors/error_catalog.py`. Every Studio UI check, FastAPI route, WebSocket DAG job, and CLI command emits one of these deterministic codes alongside a plain-English reason and remediation step.

## Number Band Convention

| Band | Category | Meaning |
| :--- | :--- | :--- |
| `001-099` | Input & Parameter Validation | Missing, malformed, or out-of-range user input |
| `100-199` | Workflow Prerequisite Order | Operation requested before a required upstream inspection or training step |
| `200-299` | Scientific & Archival Guardrails | Non-negotiable anti-leakage, 300-DPI PNG, 4-Gate, or SHA-256 integrity policy block |
| `400-499` | Auth, Permissions, & Resources | Invalid Bearer token, blocked path access, or missing study/voucher/file |
| `500-599` | Runtime, Subprocess, & Network | Backend unreachable, air-gapped block, SQLite lock, LeafMachine3 ONNX, or Warm-R error |

## Subsystem Prefixes

| Prefix | Subsystem | Scope |
| :--- | :--- | :--- |
| `PM-NET` | Network & Backend Transport | Local/SSH backend reachability, external portals, and air-gapped network locks |
| `PM-AUTH` | Authentication & Authority | Bearer tokens, portal API keys, IUCN vault passphrases, and specialist rosters |
| `PM-SCOPE` | Study Scope & Planning | Taxonomic genus scope, bauplan profiles, evolutionary modes, and study projects |
| `PM-GUARD` | Scientific Policy Guardrails | Anti-leakage OOF CV locks, 300-DPI PNG policy, and 4-Gate sidecar firewalls |
| `PM-HARV` | Step 01 Voucher Harvester | Global portal intake, custom herbarium endpoints, JSTOR/IIIF drop-ins, and BYO tables |
| `PM-VIS` | Step 02 Vision & Sidecars | LeafMachine3 ONNX segmentation, custom trait training, and scale calibration |
| `PM-MORPH` | Steps 03-04 Morphometrics | EFA/ECT outlines, landmark geometry, MFA trait blocks, and GMM-CDA |
| `PM-ECO` | Step 05 Ecology & SDMs | Coordinate hygiene, rhizosphere layers, niche overlap, and SDM projections |
| `PM-GENO` | Step 06 Genomics & Cytology | VCF/sequence intake, Sample Map links, ploidy inference, and phylogenomics |
| `PM-SYN` | Step 07 Synthesis & Figures | Integrative triage, novel taxa consensus, recruitment, and adaptive plates |
| `PM-PUB` | Curation, Keys & Archives | Curatorial ledger, Darwin Core write-back, annotation slips, .pmplugin, and RO-Crate |
| `PM-SYS` | Compute, SQLite & Runtime | Hardware presets, storage paths, SQLite WAL I/O, Warm-R workers, updates, and jobs |

## Complete Error Code Table

| Code | HTTP | Reason | Remediation |
| :--- | :---: | :--- | :--- |
| `PM-NET-501` | `503` | Backend Server Unreachable | Verify the local Plantmatics backend is running or check your SSH tunnel URL in Settings -> Compute & HPC. |
| `PM-NET-502` | `502` | External Portal Lookup Failed | Check internet connectivity or switch to offline mode in Settings. |
| `PM-NET-503` | `503` | Air-Gapped Network Block | This build is running in air-gapped offline mode; use pre-bundled assets or disable air-gapped mode. |
| `PM-NET-504` | `504` | Request Timed Out | Retry the operation or check remote portal latency and backend load. |
| `PM-AUTH-001` | `422` | Invalid Credential or Authority Input | Check the submitted API key fields or target genus before retrying. |
| `PM-AUTH-401` | `401` | Unauthorized Bearer Token | Enter the matching API Bearer token in Settings -> Compute & HPC. |
| `PM-AUTH-402` | `401` | Researcher Sign-In Required | Sign in to your local researcher profile to access studies and tools. |
| `PM-AUTH-403` | `403` | Access or Path Permission Denied | Select a path inside your active study or workspace directory with read/write permissions. |
| `PM-AUTH-404` | `404` | Credential or Authority Entry Not Found | Refresh the portal credential list and verify the service identifier. |
| `PM-SCOPE-001` | `422` | Invalid Taxonomic Scope | Enter a valid Latin vascular-plant genus name (letters only) with a supported bauplan and evolutionary mode. |
| `PM-SCOPE-002` | `400` | Invalid Study Request Payload | Check required study title, file path, and column-mapping fields. |
| `PM-SCOPE-404` | `404` | Study or Voucher Not Found | Refresh the study list or verify that the requested catalog number exists in the active SQLite database. |
| `PM-GUARD-201` | `422` | Anti-Leakage Guardrail Lock | Out-of-fold spatial block cross-validation cannot be disabled; keep OOF-CV enabled for valid delimitation. |
| `PM-GUARD-202` | `422` | Publication Figure Format Policy | PDF figure exports are disabled by policy; choose 300-DPI PNG, SVG, or 300-DPI TIFF. |
| `PM-GUARD-203` | `422` | Sidecar 4-Gate Validity Rejection | Inspect the failing gate metrics and retrain with cleaner multi-herbarium labels before packaging. |
| `PM-HARV-001` | `422` | Invalid Herbarium Portal Configuration | Enter both a portal name and a valid https:// base URL. |
| `PM-HARV-002` | `422` | Missing Drop-In Manifest or Reference | Provide at least one IIIF manifest URL or JSTOR Global Plants reference before importing. |
| `PM-HARV-404` | `404` | Custom Portal Not Found | Reload the portal list to sync stored custom endpoints. |
| `PM-HARV-501` | `500` | Voucher Harvest Execution Failed | Verify selected portals, geographic filters, and network access, then retry. |
| `PM-VIS-001` | `422` | Invalid Vision or Sidecar Parameters | Provide a valid trait schema, image path, or .onnx checkpoint path. |
| `PM-VIS-102` | `422` | Training Prerequisite Incomplete | Complete Tier 1 training and 4-Gate validation before packaging or activating a custom model. |
| `PM-VIS-404` | `404` | Vision Session or Checkpoint Not Found | Initialize a training session or verify that the .onnx file exists on disk. |
| `PM-VIS-501` | `500` | LeafMachine3 ONNX Runtime Failure | Check LeafMachine3/.venv weights, GPU/CPU provider settings, and input image readability. |
| `PM-MORPH-001` | `422` | Invalid Morphometric Input or Plan | Provide at least one supported morphometric file and valid analysis selections. |
| `PM-MORPH-101` | `400` | Morphometric Inspection Required | Inspect or load morphometric input files before editing bauplan routing or saving a plan. |
| `PM-MORPH-501` | `500` | Morphometrics Stage Failed | Inspect contour masks, scale calibrations, and R Momocs/mclust logs in Technical Details. |
| `PM-ECO-001` | `422` | Invalid Ecological Input or Plan | Provide valid occurrence tables or raster paths and supported analysis options. |
| `PM-ECO-101` | `400` | Ecological Inspection Required | Inspect or load ecological inputs before adjusting coordinate hygiene or saving a plan. |
| `PM-ECO-501` | `500` | Ecology Stage Failed | Verify environmental rasters in data/environmental/ and check clean georeferenced coordinates. |
| `PM-GENO-001` | `422` | Invalid Genetic or Cytology Input | Provide at least one valid sequence/VCF file or positive integer base chromosome number x. |
| `PM-GENO-101` | `400` | Genomics Inspection Required | Inspect or load genetic files before editing the Sample Map or saving an analysis plan. |
| `PM-GENO-501` | `500` | Genomics Stage Failed | Verify bioinformatics binaries via 'python main.py check-env' and check input VCF/FASTA formatting. |
| `PM-SYN-001` | `422` | Invalid Synthesis or Figure Request | Check the selected figure plate, export format (png/svg/tiff), and synthesis parameters. |
| `PM-SYN-404` | `404` | Synthesis Run Output Not Found | Run the analysis pipeline first so Step 07 synthesis tables and manifests exist. |
| `PM-SYN-501` | `500` | Synthesis Stage Failed | Review upstream modality outputs and Technical Details for the failing Step 07 script. |
| `PM-PUB-001` | `422` | Invalid Curation or Export Request | Verify curator identity, output path, and requested export portal format. |
| `PM-PUB-010` | `422` | Missing Herbarium Institution Code (ICN Art. 40.7) | Specify the conserving herbarium institution code (for example, NCU, GH, US) before saving a type designation. |
| `PM-PUB-011` | `422` | Ambiguous Multi-Ramet Type Mount (ICN Art. 8.2) | Select the specific plant individual (ramet) on this multi-specimen herbarium sheet before designating it as a type. |
| `PM-PUB-012` | `422` | Invalid ICN Type Category or Missing Epitype Reference | Choose a type category permitted for this taxon's publication status, and cite the interpreted primary type when designating an Epitype (ICN Art. 9.9). |
| `PM-PUB-013` | `422` | Unvouchered or Missing Physical Type Specimen | Select a verified physical herbarium voucher from the study database; citizen-science observations cannot serve as nomenclatural types. |
| `PM-PUB-203` | `422` | Archive Integrity Verification Failed | The .pmplugin or RO-Crate SHA-256 checksum does not match; re-export or re-download the bundle. |
| `PM-PUB-404` | `404` | Archive or Bundle File Not Found | Confirm the .pmplugin or .plantmatics archive path exists on disk. |
| `PM-SYS-001` | `422` | Invalid Compute or Update Setting | Verify storage directory paths, worker counts, and update feed URLs. |
| `PM-SYS-002` | `422` | Malformed Request Schema | One or more request parameters failed schema validation; check field values and types. |
| `PM-SYS-404` | `404` | Job, Tutorial, or Asset Not Found | Refresh the view or verify that the requested job, tutorial, or download ID still exists. |
| `PM-SYS-500` | `500` | Unexpected Internal Error | Copy the error details or use Report a Bug in the Help dialog to capture diagnostics. |
| `PM-SYS-502` | `500` | SQLite Database Error | Verify disk space, file permissions, and WAL integrity on the active plantmatics.sqlite file. |
| `PM-SYS-504` | `500` | Warm-R or Subprocess Execution Error | Run 'python main.py check-env' to confirm R packages and external binaries are available. |
