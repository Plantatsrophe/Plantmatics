# Security and Sensitive-Locality Policy

## Supported Versions

Security fixes and cryptographic verification updates apply to the active `1.x` release line on `v2-dev` and tagged `1.x` desktop releases (currently `1.4.2`).

| Version | Supported |
| :--- | :---: |
| `1.4.x` (`v2-dev` / Desktop Releases) | Yes |
| `1.0-packera-monograph` (`v1.0-packera-monograph` frozen archive) | Archival Only |

---

## Reporting a Security Vulnerability

Please **do not** open public GitHub issues for security vulnerabilities, code-signing concerns, or accidental disclosure of sensitive conservation coordinates.

1. Use GitHub's private **Security Advisories** feature under the **Security** tab of `https://github.com/Plantatsrophe/Plantmatics/security/advisories/new`.
2. Include a clear description of the issue, affected component (desktop app, FastAPI server, updater, RO-Crate packager, or pipeline stage), minimal reproduction steps, and any suggested mitigation.
3. Maintainers will acknowledge reports within `5` business days and coordinate a patched release before public disclosure.

---

## Conservation Sensitive-Locality Disclosure

Plantmatics processes herbarium voucher coordinates for rare, threatened, and endangered vascular plants (including `IUCN CR` and `EN` taxa plus NatureServe `G1`/`S1` records).

* Never commit unredacted sensitive locality tables, SERNEC restricted Darwin Core archives (`data/local_private/`), or unencrypted coordinate vaults (`*.vault.json`) to pull requests or issue attachments.
* If you discover a flaw in our IUCN coordinate redaction engine ([`iucn_redlist_redaction.py`](plantmatics/publication/monograph/iucn_redlist_redaction.py)), AES-256-GCM encrypted locality vault, or `.plantmatics` RO-Crate public export sanitizer, treat it as a high-severity security vulnerability and report it privately via GitHub Security Advisories.

---

## Local Researcher Isolation, Project Images, and Redacted Bug Reports

* **Offline Researcher Profiles (`scrypt`):** Local workstation profiles ([`user_profiles.py`](plantmatics/core/security/user_profiles.py)) hash passwords offline with `scrypt` and enforce fail-closed `401 PM-AUTH-402` session gates across HTTP and WebSocket routes once profiles are configured. Each researcher receives an isolated `users/<user_id>/{studies,vault,inbox,profile.json}` directory with its own AES-256-GCM API key vault while read-only vision models and environmental data packs stay shared across the workstation.
* **Portable `.pmproj` Project Images Exclude Secrets:** Exporting a study via [`pmproj_packager.py`](plantmatics/core/runtime/pmproj_packager.py) bundles a consistent SQLite snapshot and staged project inputs under a SHA-256 manifest while strictly excluding private API vaults and researcher passwords alongside session tokens.
* **PII-Redacted Diagnostic Bundles:** Built-in bug reports exported from **Help** ([`bug_report_bundle.py`](plantmatics/core/errors/bug_report_bundle.py)) strip bearer tokens and API keys alongside user home paths and sensitive coordinates before creating the local diagnostic `.zip`.

---

## Supply-Chain and Installer Integrity

Every official Plantmatics desktop release and ONNX vision checkpoint carries SHA-256 checksums (`SHA256SUMS.txt` and [`packaging/manifests/plantmatics_assets_v2.json`](packaging/manifests/plantmatics_assets_v2.json)). In-app updates verify SHA-256 archive digests before staging tarballs or native `.deb`/`.rpm` shell packages, whereas Tauri native delta feeds verify Ed25519 signatures. Always verify archive digests before deploying installers on institutional or air-gapped herbarium workstations.
