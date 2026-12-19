# Plantmatics Packaging and Cluster Release Guide

**Scope:** Dual-Flavor Cross-OS Desktop Installers (`Core` and `Air-Gapped Offline`) alongside `12` Flagship `.pmplugin` Packs and `SLURM`/PBS HPC Containers | **License:** `AGPL-3.0-only`

I structured the **Plantmatics** distribution pipeline so every release ships self-contained runtimes that never collide with a researcher's existing Python or R installation. One canonical asset manifest drives the first-launch GUI Install Wizard and the air-gapped offline packager alongside the GitHub Actions release matrix.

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

The multi-OS release workflow in [`.github/workflows/release_installers.yml`](../.github/workflows/release_installers.yml) builds both flavors while running scrubbed cold-boot smoke tests on clean Windows 11 and Ubuntu 24.04 alongside pinned `macos-15` (`macos-15` ARM64 and `macos-15-intel` x86_64 so jobs avoid `macos-latest` queue timeouts), then signs artifacts using repository secrets:

* **Windows (`x86_64` `.msi` / `.exe`):** Authenticode signing via `WIN_CSC_LINK` and `WIN_CSC_KEY_PASSWORD` (SignPath OSS or UNC certificate) with DigiCert RFC 3161 timestamping plus `winget` distribution via [`packaging/winget/UNC.Plantmatics.yaml`](../packaging/winget/UNC.Plantmatics.yaml). Release versions stay strictly numeric `X.Y.Z` so Windows WiX `.msi` `ProductVersion` checks always pass.
* **macOS (`arm64` and `x86_64` `.dmg`):** Apple Developer ID signing and Hardened Runtime notarization (`APPLE_CERTIFICATE` and `APPLE_CERTIFICATE_PASSWORD` alongside `APPLE_SIGNING_IDENTITY`, `APPLE_ID`, `APPLE_APP_SPECIFIC_PASSWORD`, and `APPLE_TEAM_ID`) with entitlements in [`packaging/macos/entitlements.plist`](../packaging/macos/entitlements.plist) plus Homebrew Cask distribution in [`packaging/homebrew/plantmatics.rb`](../packaging/homebrew/plantmatics.rb). When Apple signing secrets are absent, builds fall back cleanly to ad-hoc native `hdiutil` `.dmg` packaging.
* **Linux (`x86_64` and `aarch64` `.AppImage` / `.deb` / `.rpm`):** Detached GPG release checksum signatures (`LINUX_GPG_PRIVATE_KEY` and `LINUX_GPG_PASSPHRASE`) pair with AppStream desktop metadata and Flatpak packaging in [`packaging/linux/edu.unc.herbarium.plantmatics.yml`](../packaging/linux/edu.unc.herbarium.plantmatics.yml), whereas [`native_shell_updater.py`](../plantmatics/gui_backend/native_shell_updater.py) delivers one-click SHA-256 verified `.deb` and `.rpm` shell upgrades.
* **Split Updater Feeds (`updater-feeds` Branch):** CI merges platform artifacts into separate tarball and Ed25519 manifests on the `updater-feeds` branch so SHA-256 app tarballs (`latest.json` and `latest-beta.json`) never collide with Ed25519-signed native Tauri updater bundles (`tauri-latest.json` and `tauri-latest-beta.json`, backed by `TAURI_SIGNING_PRIVATE_KEY` and `TAURI_SIGNING_PRIVATE_KEY_PASSWORD`).

## 4. Pushing New Versions, `MIN_SHELL_VERSION`, and Smart Auto-Updates

When I prepare a new desktop release, [`plantmatics/packaging_tools/release_publisher.py`](../plantmatics/packaging_tools/release_publisher.py) synchronizes the numeric semantic version across all `10` desktop and package manifests (`Python` and `Tauri` alongside `pixi`, `Homebrew`, `winget`, and container definitions) in one atomic step. I use patch bumps (`1.4.1` and `1.4.2`) by default for bug fixes and incremental updates during pre-release testing while I reserve minor bumps (`1.5.0`) for major new user workflows.

[`plantmatics/core/config/version.py`](../plantmatics/core/config/version.py) tracks both `PLANTMATICS_VERSION` (currently `1.4.2`) and `MIN_SHELL_VERSION` (currently `1.2.2`). Routine Python and React app releases leave `MIN_SHELL_VERSION` untouched so installed clients apply fast, single-step, passwordless tarball updates from **Settings -> Updates**. Whenever a release modifies the Rust Tauri desktop shell or embedded pixi runtime, pass `--bump-shell` so `min_shell_version` advances in `latest.json` / `latest-beta.json` and clients route the single primary update button straight to the SHA-256 verified native installer (`.deb` or `.rpm` on Linux alongside `.msi` on Windows and `.dmg` on macOS) with no two-step update prompt:

```bash
# 1. Bump all 10 manifests for a routine app-only release (leaves MIN_SHELL_VERSION unchanged):
.venv/bin/python plantmatics/packaging_tools/release_publisher.py bump --version 1.4.3

# 2. Or bump both app version and MIN_SHELL_VERSION when Rust shell or bundled runtime changed:
.venv/bin/python plantmatics/packaging_tools/release_publisher.py bump --version 1.5.0 --bump-shell

# 3. Preview or push a tagged release directly so GitHub Actions builds, smoke-tests, and updates updater-feeds:
.venv/bin/python plantmatics/packaging_tools/release_publisher.py publish --version 1.4.3 --channel beta --notes "Release summary" --dry-run
```

Installed desktop apps check the published `updater-feeds` manifests (`latest.json` on **Stable** or `latest-beta.json` on **Beta**) from **Settings -> Updates** and fall back to the GitHub Releases API when needed. The updater downloads packages over resumable HTTP `Range` requests with strict SHA-256 verification and stages verified updates for automatic restart, whereas air-gapped installations disable outbound update checks automatically.

## 5. HPC Cluster Batch Scripts and Containers (`SLURM` and `PBS` alongside Docker and Apptainer)

University clusters can run **Plantmatics** either via ready-to-submit `SLURM` (`.sbatch`) and `PBS/Torque` (`.pbs`) batch scripts exported directly from **Settings -> Compute** ([`hpc_script_exporter.py`](../plantmatics/core/runtime/hpc_script_exporter.py)), or inside an Apptainer or Docker container over an SSH tunnel without root privileges:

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
