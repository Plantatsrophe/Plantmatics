# Plantmatics 2.0 Installation Guide (Windows, macOS, Linux, and HPC)

**Affiliation:** UNC-Chapel Hill Herbarium (`NCU`) | **License:** `MIT`

I distribute **Plantmatics Studio** as self-contained desktop installers across Windows and macOS alongside Linux so herbarium curators and systematics researchers never have to configure Python virtual environments or R spatial compilers by hand. Every release ships in two installer flavors:

| Installer Flavor | Download Size | Recommended Use Case |
| :--- | :--- | :--- |
| **Flavor A: Fast Core Installer (Default)** | `~450 MB` | Standard workstations with internet access. Bundles the native desktop app and relocatable Python `3.12` + R `4.5` + `GDAL` runtime plus `3` offline real-voucher tutorials. On first launch, the **Setup & Model Installer** defaults to **Full Complete Install** to download all `8` SHA-256 verified ONNX vision models and global data packs (`~682 MB`) over resumable HTTP connections. |
| **Flavor B: Complete Air-Gapped Offline Bundle** | `~2.5 GB` | Museum digitization benches without outbound internet access or field laptops. Embeds all `8` SHA-256 verified ONNX vision checkpoints alongside bauplan sidecars and global reference packs directly inside the installer so first launch runs with zero network calls. |

---

## 1. Windows 10 / 11 (`x86_64`)

### System Requirements
* Windows 10 (`22H2+`) or Windows 11 (`64-bit`) with `16 GB` RAM (`32 GB` recommended) and `20 GB` free NVMe storage (`60 GB+` for large monographs).
* GPU acceleration activates automatically via `CUDAExecutionProvider` on NVIDIA cards or `DmlExecutionProvider` (`DirectML`) on AMD Radeon and Intel Arc GPUs, with automatic multi-core CPU fallback.
* Native NTFS storage works directly without WSL 2.

### Option A: Signed Graphical Installer (Recommended)
1. Download `Plantmatics.Studio_<version>_x64_en-US.msi` (or the `.exe` NSIS installer for Flavor A, or the `offline` archive for Flavor B) from the [GitHub Releases](https://github.com/Plantatsrophe/Plantmatics/releases) page.
2. Double-click the signed installer and follow the setup prompts. Because release packages carry an Authenticode signature and DigiCert timestamp, Windows SmartScreen clears them without bypass prompts.
3. Open **Plantmatics Studio** from the Start Menu.
4. On first launch (Flavor A), review your detected hardware accelerator in the **Setup & Model Installer** and click **Install Everything** to verify all `8` vision models and global reference packs.

### Option B: Windows Package Manager (`winget`)
```powershell
winget install --id UNC.Plantmatics --exact
```

---

## 2. macOS `14+` Sonoma / Sequoia (`Apple Silicon arm64` and `Intel x86_64`)

### System Requirements
* macOS `14.0` or newer on Apple Silicon (`M1` through `M4`, recommended) or `x86_64` Intel Macs with `16 GB` unified memory (`32 GB+` recommended).
* Apple Silicon machines automatically dispatch ONNX inference through the Apple Core ML Neural Engine (`CoreMLExecutionProvider`).

### Option A: Notarized `.dmg` Disk Image (Recommended)
1. Download `Plantmatics.Studio_<version>_aarch64.dmg` (Apple Silicon) or `Plantmatics.Studio_<version>_x86_64.dmg` (Intel) from [GitHub Releases](https://github.com/Plantatsrophe/Plantmatics/releases).
2. Open the `.dmg` file and drag **Plantmatics Studio.app** into your **Applications** folder.
3. Launch **Plantmatics Studio** from **Applications** or Spotlight. Signed releases pass Apple Developer ID notarization and Hardened Runtime verification automatically.
4. Complete the one-click **Full Complete Install** inside the first-launch wizard (or skip immediately on Flavor B offline installs).

### Option B: Homebrew Cask
```bash
brew install --cask packaging/homebrew/plantmatics.rb
```

---

## 3. Linux (`Ubuntu` / `Debian`, `Fedora` / `RHEL`, `AppImage`, and `Flatpak`)

### System Requirements
* Any modern `64-bit` Linux distribution (`x86_64` or `aarch64`) on X11 or Wayland with `libwebkit2gtk-4.1` and `libgtk-3`.
* NVIDIA GPUs run automatically on `CUDAExecutionProvider` when the NVIDIA driver (`>= 525.60`) is present, and otherwise fall back to multi-core CPU ONNX Runtime.

### Option A: Ubuntu / Debian (`.deb` Package)
```bash
# Download the .deb from GitHub Releases and verify its checksum:
sha256sum -c SHA256SUMS.txt --ignore-missing

# Install Plantmatics Studio (Core or Offline Complete flavor):
sudo apt install ./plantmatics-studio_*.deb
```
Launch **Plantmatics Studio** from your application menu or run `plantmatics-studio` from a terminal.

### Option B: Fedora / RHEL / Rocky Linux (`.rpm` Package)
```bash
sudo dnf install ./plantmatics-studio-*.rpm
```

### Option C: Universal Portable `.AppImage` (No Root Required)
```bash
chmod +x Plantmatics.Studio_*.AppImage
./Plantmatics.Studio_*.AppImage
```

### Option D: Flatpak
```bash
flatpak-builder --user --install --force-clean build-dir packaging/linux/edu.unc.herbarium.plantmatics.yml
flatpak run edu.unc.herbarium.plantmatics
```

---

## 4. Air-Gapped Offline Herbarium Workstations

When deploying on a museum digitization workstation with no internet connection:
1. Transfer the **Flavor B (`offline`)** installer and `SHA256SUMS.txt` over encrypted removable media.
2. Verify the archive digest before installation (`certutil -hashfile <file> SHA256` on Windows, `shasum -a 256 -c SHA256SUMS.txt` on macOS, or `sha256sum -c SHA256SUMS.txt` on Linux).
3. Install normally. The native desktop launcher detects `resources/offline_assets/` automatically and enables offline mode so all `8` vision models and global data packs load with zero outbound network requests.
4. Optional continental environmental bundles (such as the `19 GB` `CONUS` edaphic pack) can be copied onto local storage and registered in **Settings -> Project & Authority**.

---

## 5. University `SLURM` HPC Clusters (Apptainer / Docker + Remote GUI Attach)

For multi-thousand-sheet monographs on university GPU nodes, run the compute backend inside an HPC container and attach your laptop's desktop **Plantmatics Studio** GUI over an SSH tunnel.

### Apptainer / Singularity (No Root Required on `SLURM`)
```bash
# Pull or build the GPU-enabled Apptainer image on a login or build node:
apptainer build plantmatics.sif packaging/containers/plantmatics.def

# Start the remote backend on a GPU node (with Bearer token protection):
export PLANTMATICS_API_TOKEN="$(openssl rand -hex 24)"
apptainer run --nv --bind "$PWD/workspace:/workspace" plantmatics.sif \
  serve-gui --host 127.0.0.1 --port 8765 --db /workspace/plantmatics.sqlite --api-token "$PLANTMATICS_API_TOKEN"
```

### Docker / OCI Container
```bash
docker run --rm -p 127.0.0.1:8765:8765 -v "$PWD/workspace:/workspace" \
  ghcr.io/plantatsrophe/plantmatics:latest \
  serve-gui --host 0.0.0.0 --port 8765 --db /workspace/plantmatics.sqlite
```

### Connecting Your Local Desktop App Over SSH
1. Forward the remote HPC port to your laptop:
   ```bash
   ssh -N -L 8765:127.0.0.1:8765 <user>@<hpc-node>
   ```
2. Open **Plantmatics Studio** on Windows or macOS alongside Linux, click the Gear (`⚙`) icon, open **Compute & HPC**, paste `http://127.0.0.1:8765` plus your session Bearer token, and click **Verify Compute Connection**.

---

## 6. Keeping Plantmatics Updated

Open the Gear (`⚙`) icon in **Plantmatics Studio** and select **Updates**:
* Click **Check for Updates** at any time to query signed release feeds.
* Choose between **Stable (Recommended)** and **Beta / Early Access** release channels, or toggle automatic launch checks and background SHA-256 staging.
* Institutional labs running an internal mirror can point the **Custom Update Feed URL** directly to their mirrored `latest.json`.
* Air-gapped offline installations disable outbound update checks automatically.

---

## 7. Building the Native Desktop App From Source (Developers)

If you want to compile the native desktop installer locally from a git checkout:

1. **Install System Build Prerequisites:**
   * **Ubuntu / Debian:**
     ```bash
     sudo apt-get update && sudo apt-get install -y \
       libwebkit2gtk-4.1-dev libgtk-3-dev librsvg2-dev \
       libayatana-appindicator3-dev libssl-dev patchelf build-essential
     ```
   * **macOS:** Install Xcode Command Line Tools (`xcode-select --install`).
   * **Windows:** Install Visual Studio Build Tools (`Desktop development with C++`) and Microsoft Edge WebView2.
2. **Install Rust (`rustup`), Node.js `22+`, and Python `3.12` (or `pixi`):**
   ```bash
   curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y
   ```
3. **Compile and Launch the Native Desktop App:**
   ```bash
   cd gui
   npm ci
   npx tauri build --config '{"bundle":{"createUpdaterArtifacts":false}}'
   ```
   Built native installers land inside `gui/src-tauri/target/release/bundle/`. For the full CLI and dual-virtualenv scientific environment setup, see [`README.md`](../README.md#installation-and-dual-environment-setup) and [`PACKAGING_AND_RELEASE.md`](PACKAGING_AND_RELEASE.md).
