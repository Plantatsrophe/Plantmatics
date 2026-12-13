# Plantmatics 2.0.0 Packaging and Cluster Release Guide

**Scope:** Dual-Flavor Cross-OS Desktop Installers (`Core` and `Air-Gapped Offline`) alongside `12` Flagship `.pmplugin` Packs and `SLURM`/PBS HPC Containers | **License:** `MIT`

I structured the Plantmatics `2.0.0` distribution pipeline so every release ships self-contained runtimes that never collide with a researcher's existing Python or R installation. One canonical asset manifest drives the first-launch GUI Install Wizard and the air-gapped offline packager alongside the GitHub Actions release matrix.

## 1. Relocatable Runtime (`pixi.toml` and `rattler-build`)

The cross-platform runtime manifest in [`pixi.toml`](../pixi.toml) isolates Python `3.12` and R `4.5` (all `45` validated statistical and geospatial packages) alongside `GDAL`/`PROJ`/`GEOS` and the POSIX bioinformatics toolchain across `linux-64` and `linux-aarch64` alongside `osx-arm64` and `osx-64` plus `win-64`. Platform GPU features (`cuda` and `directml` alongside `cpu`) resolve cleanly to `CUDAExecutionProvider` on Linux and Windows NVIDIA hardware, `DmlExecutionProvider` on Windows DirectML GPUs, and `CoreMLExecutionProvider` on Apple Silicon Macs. The companion `rattler-build` recipe in [`packaging/rattler/recipe.yaml`](../packaging/rattler/recipe.yaml) packages the core scripts and manifest for relocatable conda-forge distribution.

## 2. Dual-Flavor Installers and Resumable Asset Delivery

Every release produces two desktop flavors per operating system from [`packaging/manifests/plantmatics_assets_v2.json`](../packaging/manifests/plantmatics_assets_v2.json):

| Flavor | Target Size | Behavior on First Launch |
| :--- | :--- | :--- |
| **Flavor A: Fast Core (`core`)** | `~450 MB` | Bundles the Tauri desktop app and relocatable Python + R + GDAL runtime alongside `3` offline real-voucher tutorials. Opens the **Install Wizard** with **Full Complete Install** pre-selected to fetch all `8` ONNX vision models and global data packs over resumable HTTP `Range` downloads with SHA-256 verification. |
| **Flavor B: Complete Air-Gapped Offline (`offline`)** | `~2.5 GB` | Embeds all `8` SHA-256 verified ONNX vision checkpoints alongside bauplan sidecars and global reference packs inside `resources/offline_assets/`. The Tauri launcher sets `PLANTMATICS_OFFLINE_BUNDLE_DIR` automatically so cold boot runs with zero outbound network access. |

Local packaging and air-gapped verification commands:

```bash
# Stage Flavor A (Core) bundle plus Linux .deb package and SHA256SUMS:
.venv/bin/python plantmatics/packaging_tools/bundle_packager.py --flavor core --output-dir dist/installers --build-deb

# Stage Flavor B (Air-Gapped Offline) bundle from pre-downloaded verified weights:
.venv/bin/python plantmatics/packaging_tools/bundle_packager.py --flavor offline --assets-source-dir dist/offline_assets --output-dir dist/installers --build-deb

# Execute the scrubbed-environment cold-boot smoke check:
.venv/bin/python plantmatics/packaging_tools/cold_boot_smoke.py --flavor offline --airgapped --offline-bundle-dir dist/offline_assets
```

## 3. Code Signing alongside Package Managers

The multi-OS release workflow in [`.github/workflows/release_installers.yml`](../.github/workflows/release_installers.yml) builds both flavors while verifying cold-boot smoke tests on clean Windows 11 and macOS 14 alongside Ubuntu 24.04 VMs, then signs artifacts using repository secrets:

* **Windows (`x86_64` `.msi` / `.exe`):** Authenticode signing via `WIN_CSC_LINK` and `WIN_CSC_KEY_PASSWORD` (SignPath OSS or UNC certificate) with DigiCert RFC 3161 timestamping plus `winget` distribution via [`packaging/winget/UNC.Plantmatics.yaml`](../packaging/winget/UNC.Plantmatics.yaml).
* **macOS (`arm64` and `x86_64` `.dmg`):** Apple Developer ID signing and Hardened Runtime notarization (`APPLE_CERTIFICATE`, `APPLE_CERTIFICATE_PASSWORD`, `APPLE_SIGNING_IDENTITY`, `APPLE_ID`, `APPLE_APP_SPECIFIC_PASSWORD`, `APPLE_TEAM_ID`) with entitlements in [`packaging/macos/entitlements.plist`](../packaging/macos/entitlements.plist) plus Homebrew Cask distribution in [`packaging/homebrew/plantmatics.rb`](../packaging/homebrew/plantmatics.rb).
* **Linux (`x86_64` and `aarch64` `.AppImage` / `.deb` / `.rpm`):** Detached GPG release checksum signatures (`LINUX_GPG_PRIVATE_KEY`, `LINUX_GPG_PASSPHRASE`) plus Flatpak packaging in [`packaging/linux/edu.unc.herbarium.plantmatics.yml`](../packaging/linux/edu.unc.herbarium.plantmatics.yml).
* **Delta Auto-Updates:** Signed Tauri v2 `latest.json` feeds backed by `TAURI_SIGNING_PRIVATE_KEY` and `TAURI_SIGNING_PRIVATE_KEY_PASSWORD`.

## 4. Pushing New Versions and In-App Auto-Updates

When I prepare a new desktop release, [`plantmatics/packaging_tools/release_publisher.py`](../plantmatics/packaging_tools/release_publisher.py) synchronizes the semantic version across all `10` Python, Tauri, `pixi`, Homebrew, `winget`, and container manifests in one atomic step and tags the repository so GitHub Actions builds, signs, smoke-tests, merges `latest.json`, and publishes the live update feed automatically:

```bash
# Preview the release plan without modifying files:
.venv/bin/python plantmatics/packaging_tools/release_publisher.py publish --version 2.1.0 --channel stable --notes "Release summary" --dry-run

# Bump all 10 version manifests, commit, create annotated tag v2.1.0, and push to trigger CI release publication:
.venv/bin/python plantmatics/packaging_tools/release_publisher.py publish --version 2.1.0 --channel stable --notes "Release summary" --push
```

Installed desktop apps check the published `latest.json` (or `latest-beta.json` on the Beta channel) from **Settings -> Updates**. The updater downloads packages over resumable HTTP `Range` requests with strict SHA-256 verification and stages verified installers for restart, whereas air-gapped installations disable outbound update checks automatically.

## 5. HPC Cluster Batch Scripts and Containers (`SLURM` and `PBS` alongside Docker and Apptainer)

University clusters can run Plantmatics `2.0.0` either via ready-to-submit `SLURM` (`.sbatch`) and `PBS/Torque` (`.pbs`) batch scripts exported directly from **Settings -> Compute & HPC** ([`hpc_script_exporter.py`](../plantmatics/core/runtime/hpc_script_exporter.py)), or inside an Apptainer or Docker container over an SSH tunnel without root privileges:

```bash
# Build Apptainer image on an HPC login node:
apptainer build plantmatics.sif packaging/containers/plantmatics.def

# Launch GPU-enabled remote Studio backend over SSH port forwarding (-L 8765:127.0.0.1:8765):
apptainer run --nv --bind "$PWD/workspace:/workspace" plantmatics.sif \
  serve-gui --host 127.0.0.1 --port 8765 --db /workspace/plantmatics.sqlite

# Verify the Tracheophyta-12 benchmark and build all 12 flagship .pmplugin and .plantmatics RO-Crate bundles:
.venv/bin/python -m plantmatics.synthesis.adaptive.tracheophyta12_benchmark \
  --output-dir dist/tracheophyta12_release --export-artifacts
```
