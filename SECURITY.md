# Security and Sensitive-Locality Policy

## Supported Versions

Security fixes and cryptographic verification updates apply to the active `2.0` release line on `v2-dev` and tagged `2.x` desktop releases.

| Version | Supported |
| :--- | :---: |
| `2.0.x` (`v2-dev` / Desktop Releases) | Yes |
| `1.0` (`v1.0-packera-monograph` frozen archive) | Archival Only |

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

## Supply-Chain and Installer Integrity

Every official Plantmatics desktop release and ONNX vision checkpoint carries SHA-256 checksums (`SHA256SUMS.txt` and [`packaging/manifests/plantmatics_assets_v2.json`](packaging/manifests/plantmatics_assets_v2.json)). Always verify archive digests before deploying installers on institutional or air-gapped herbarium workstations.
