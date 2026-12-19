# Plantmatics Studio Installation Guide

**No coding or command-line setup required, as Python and R ship inside the app.**

I packaged **Plantmatics Studio** (`1.4.2`) as a standard desktop application for Windows and macOS alongside Linux so herbarium curators and botanists can install it just like any other app. Everything needed to run analyses ships inside the installer.

---

## Step 1: Pick the Right Download

Open the **[Plantmatics Releases Page](https://github.com/Plantatsrophe/Plantmatics/releases)** in your web browser and scroll down to the **Assets** list on release **`v1.4.2`** (or the latest release at the top of the page). Each operating system offers two installer flavors:

| Version | Size | Which One Should You Pick? |
| :--- | :---: | :--- |
| **Standard Installer** *(Recommended for most users)* | `~450 MB` | Pick this when your computer has normal internet access. The app installs quickly, then downloads the plant-vision models and world map data inside the app with one click. |
| **Offline Complete Installer** *(Filename includes `offline`)* | `~2.5 GB` | Pick this when installing on an air-gapped museum digitization workstation or a field laptop. Every vision model and global reference pack is already embedded inside the bundle. |

---

## Step 2: Install on Your Computer

Locate your operating system below and follow the numbered steps.

### Windows (`Windows 10` or `Windows 11`)

*Requires at least `8 GB` of RAM (`32 GB` recommended for large revisions) and `20 GB` of free storage.*

1. Go to the **[Plantmatics Releases Page](https://github.com/Plantatsrophe/Plantmatics/releases)** and click **`Plantmatics.Studio_1.4.2_x64_en-US.msi`** (or the `.exe` installer).
2. Wait for the download to finish, then open your **Downloads** folder and double-click the installer file.
3. Click **Next** and accept the license, then click **Install**. If Windows asks whether to allow changes on your device, click **Yes**.
4. Click **Finish** once setup completes.
5. Open your Windows **Start** menu and type **Plantmatics Studio**, then click the app icon to launch.

---

### Mac (`macOS 14 Sonoma` or newer)

*Requires at least `8 GB` of RAM (`32 GB` recommended for large revisions) and `20 GB` of free storage.*

1. **Check which chip your Mac uses:** Click the **Apple logo (``)** in the top-left corner and choose **About This Mac**.
   * Choose **`aarch64.dmg`** when you see **Apple M1 to M4** silicon.
   * Choose **`x86_64.dmg`** when you see **Intel**.
2. Go to the **[Plantmatics Releases Page](https://github.com/Plantatsrophe/Plantmatics/releases)** and click your matching **`.dmg`** file.
3. Open your **Downloads** folder and double-click the `.dmg` file so the installer window opens.
4. Drag the **Plantmatics Studio** icon onto the **Applications** folder icon and release.
5. Open your **Applications** folder (or press `Command + Space` and type **Plantmatics Studio**) to launch the app.

---

### Linux (`Ubuntu`, `Linux Mint`, `Pop!_OS`, `Fedora`)

*Works on any modern `64-bit` Linux desktop with at least `8 GB` of RAM and `20 GB` of free storage.*

#### Option 1: Software Installer (Ubuntu and Linux Mint alongside Pop!_OS)
1. Go to the **[Plantmatics Releases Page](https://github.com/Plantatsrophe/Plantmatics/releases)** and download the **`.deb`** file (`Plantmatics Studio_1.4.2_amd64.deb`).
2. Open your **Downloads** folder and double-click the `.deb` file.
3. Click **Install** inside your system App Center or Software Install window and enter your password when prompted.
4. Launch **Plantmatics Studio** from your Applications menu.

#### Option 2: Portable App File (Any Linux Distribution Without System Install)
1. Go to the **[Plantmatics Releases Page](https://github.com/Plantatsrophe/Plantmatics/releases)** and download the **`.AppImage`** file.
2. Open your **Downloads** folder and right-click the `.AppImage` file to open **Properties**.
3. Open the **Permissions** tab and check **Allow executing file as program**, then close Properties.
4. Double-click the `.AppImage` file to open **Plantmatics Studio**.

*(On Fedora, double-click the `.rpm` file in your Downloads folder and click **Install** inside Software.)*

---

## Step 3: First-Time Setup Inside the App

The very first time you open **Plantmatics Studio** from the Standard Installer, the **Setup & Model Installer** opens automatically:

![Plantmatics Setup and Model Installer showing Full Complete Install pre-selected](readme_assets/gui_install_wizard.png)

1. Your computer's CPU and graphics capabilities appear automatically in the top-right badge (Plantmatics supports dedicated GPUs and unified memory GPUs alongside CPU-only laptops automatically).
2. **Full Complete Install** is pre-selected by default. It fetches all `8` plant-vision models and global reference packs (`~683 MB`).
3. Click **Install Everything** and wait while the progress bars verify each file to `100%`. If your internet drops partway through, click **Install Everything** again so downloads resume without losing progress.
4. Once every pack shows **Installed**, click **Enter Plantmatics Studio**.
5. **Explore the 11-Chapter Interactive Tutorial or Load Your Own Vouchers:** On **Home**, open **Tutorial** and click **Start Tutorial** on any of the three real-voucher herbarium cohorts (*Packera* or *Quercus* or *Asplenium*) to walk through clickable callout pins and run a live Steps 02 to 07 mini-run on authentic museum scans. You can also click **New Study** to harvest globally or drop your own `.csv`/`.tsv`/`.xlsx` voucher spreadsheet plus local scan folder into the interactive column-mapper. Whenever you want an on-demand explanation of any screen during a live study, click **Tour Screen** in the top bar (or press `Ctrl+K`).

*(Offline Complete installers finish Step 3 automatically with zero internet access.)*

---

## Step 4: Installing on an Offline Museum Computer

When your herbarium digitization computer has no internet connection:

1. On an internet-connected computer, download the **Offline Complete Installer** (`offline` in the filename) from the **[Plantmatics Releases Page](https://github.com/Plantatsrophe/Plantmatics/releases)**.
2. Copy that single installer onto a USB flash drive.
3. Plug the USB drive into the offline museum workstation and copy the installer to the desktop, then follow the matching **Step 2** instructions above.
4. When you launch **Plantmatics Studio**, it detects the embedded offline models automatically and operates with zero outbound network requests.

---

## Shared Workstations, Researcher Profiles, and `.pmproj` Project Images

### Offline Researcher Profiles (Shared Museum or Lab Computers)

When multiple botanists share one herbarium digitization computer, each researcher can create a local password-protected profile directly inside the app with zero internet access or external accounts:

![Plantmatics Studio offline scrypt Researcher Sign In gate for shared workstations](readme_assets/gui_researcher_profiles.png)

1. Open **Plantmatics Studio** and create your local profile with a display name and optional ORCID/institution alongside a local password hashed offline with `scrypt`.
2. Each researcher gets an isolated personal workspace under `users/<user_id>/` holding their own studies and API key vault alongside private job history, whereas heavy ONNX vision models and environmental data packs stay shared read-only across the workstation so disk space is never duplicated.
3. On a personal laptop, check **Stay signed in** to skip the sign-in screen on relaunch. On a shared workstation, leave it unchecked and click your profile badge in the top-right header to select **Lock / Switch Researcher** whenever another colleague steps up to the computer.
4. You can change your password or delete your local profile anytime under **Settings (`⚙`) -> Curator**.

### Saving and Reopening Portable `.pmproj` Project Images

Plantmatics auto-saves your active study configuration (`project_state.json`) as you work, and pressing `Ctrl+S` (or clicking **Save** in the header study switcher) writes an immediate checkpoint of every stage toggle and lab session plan alongside taxon color overrides and synced figure captions. When you switch studies inside the header study switcher, the study opens ready to run with zero manual re-setup.

To move a study to another computer or archive a snapshot alongside your lab notes:

1. Open the header study switcher and click **Save Project (.pmproj)** to export a single SHA-256 verified project image containing a consistent SQLite database snapshot and staged inputs alongside lab plans and workspace state. Private API key vaults and researcher passwords are strictly excluded.
2. On another workstation (or later under a different project copy), click **Open Project (.pmproj)** in the study switcher or **Home** to verify checksums and unpack the ready-to-run study directly into your active researcher workspace.
3. Use **`.pmproj`** files for active working project snapshots, and continue using **`.plantmatics` RO-Crate `1.1`** bundles inside **Publication** for IUCN-redacted peer-review archival submission.

---

## Keeping Plantmatics Up to Date

You never need to hunt for manual installers when a new release ships:

1. Open **Plantmatics Studio** and click the **Gear icon (`⚙`)** to open **Settings**.
2. Click **Updates** in the left panel and choose **Stable** or **Beta (Pre-release)**.
3. Click **Check for Updates**.
4. **App-only updates** install in one passwordless step inside the app and restart automatically. When a release upgrades the underlying desktop shell or runtime (`min_shell_version`), the primary update button routes directly to the single SHA-256 verified native installer (`.deb` or `.rpm` on Linux alongside `.msi` on Windows and `.dmg` on macOS) so shell and app update together in one pass.

---

## Frequently Asked Questions

| Question | Simple Answer |
| :--- | :--- |
| **Do I need to install Python, R, or Git first?** | **No.** The desktop installer ships its own isolated Python, R, and geospatial runtime so it never modifies system software on your computer. |
| **Will Plantmatics run on a laptop without a dedicated GPU?** | **Yes.** Plantmatics autodetects hardware on startup and adapts to `8 GB` CPU-only laptops cleanly. You can pick **Eco**, **Balanced**, **Max Speed**, or **Custom** presets and switch GPU/CPU inference anytime under **Settings -> Compute**. |
| **Can multiple researchers share one lab workstation privately?** | **Yes.** Create offline local researcher profiles at sign-in so each researcher has isolated studies, vaults, and job histories while sharing read-only models and rasters. Switch users with one click from the top-right profile menu. |
| **How do I move a study or switch between projects without reconfiguring settings?** | Every study auto-saves its stage settings and lab plans to `project_state.json` (plus `Ctrl+S`). To move a project between computers, click **Save Project (.pmproj)** in the header study switcher and open it on the target machine with **Open Project (.pmproj)**. |
| **Can I import my own Excel or CSV voucher spreadsheet and local scans?** | **Yes.** Click **New Study**, choose **Local Scans Only** or **Hybrid Intake**, drop your `.csv`, `.tsv`, or `.xlsx` file into the interactive column-mapper, and optionally point to your local scan folder. |
| **Can I train a custom vision model for a trait unique to my plant group?** | **Yes.** Open **Custom Models**, launch the built-in 5-step training wizard, type your own trait name and states, annotate specimens, and run the real-pixel 4-Gate Firewall before exporting a `.pmplugin` bundle. |
| **Can I use Plantmatics in languages other than English?** | **Yes.** Open **Settings (`⚙`) -> Appearance** and select **English (EN)**, **Español (ES)**, **Português (PT)**, **Français (FR)**, or **中文 (ZH)**. |
| **Can I export batch scripts for a university HPC cluster?** | **Yes.** Open **Settings (`⚙`) -> Compute**, set your requested CPUs, RAM, GPUs, and walltime, and click **Export HPC Batch Scripts** to generate ready-to-submit **SLURM** (`.sbatch`) and **PBS/Torque** (`.pbs`) scripts alongside a study manifest. |
| **Where do my studies, exported keys, and bug reports live?** | Every study lives privately inside your researcher workspace (`users/<user_id>/studies/`). Click **Reveal Exports Folder** inside **Publication** to open Word, TaxPub XML, LaTeX, and RO-Crate files, or open **Help** to generate a PII-redacted diagnostic `.zip` bug report for any `PM-*` error code. |

---

## Optional: Package Managers, University HPC Attach, & Building From Source

Most desktop users can stop here. Expand the drawers below only if you prefer command-line package managers or want to connect your desktop GUI to an HPC node or build from source.

<details>
<summary><b>Optional: Package Managers (winget, Homebrew, apt, dnf, Flatpak)</b></summary>

* **Windows (`winget`):**
  ```powershell
  winget install --id UNC.Plantmatics --exact
  ```
* **macOS (Homebrew Cask):**
  ```bash
  brew install --cask packaging/homebrew/plantmatics.rb
  ```
* **Ubuntu / Debian (`.deb` via `apt`):**
  ```bash
  sha256sum -c SHA256SUMS.txt --ignore-missing
  sudo apt install "./Plantmatics Studio_1.4.2_amd64.deb"
  ```
* **Fedora / RHEL (`.rpm` via `dnf`):**
  ```bash
  sudo dnf install ./plantmatics-studio-*.rpm
  ```
* **Linux Flatpak:**
  ```bash
  flatpak-builder --user --install --force-clean build-dir packaging/linux/edu.unc.herbarium.plantmatics.yml
  flatpak run edu.unc.herbarium.plantmatics
  ```

</details>

<details>
<summary><b>Optional: Connecting Your Desktop App to a University SLURM or PBS HPC Cluster</b></summary>

For genus-wide monographs with `10,000+` sheets or raw FASTQ sequencing runs, you can either export ready-to-submit `submit_plantmatics.sbatch` / `submit_plantmatics.pbs` scripts directly from **Settings -> Compute** or attach your desktop GUI to a live HPC GPU container over an encrypted SSH tunnel.

**1. Start the compute backend on your HPC GPU node (Apptainer / Singularity, zero root required):**
```bash
apptainer build plantmatics.sif packaging/containers/plantmatics.def
export PLANTMATICS_API_TOKEN="$(openssl rand -hex 24)"
apptainer run --nv --bind "$PWD/workspace:/workspace" plantmatics.sif \
  serve-gui --host 127.0.0.1 --port 8765 --db /workspace/plantmatics.sqlite --api-token "$PLANTMATICS_API_TOKEN"
```

*(Docker alternative: `docker run --rm -p 127.0.0.1:8765:8765 -v "$PWD/workspace:/workspace" ghcr.io/plantatsrophe/plantmatics:1.4.2 serve-gui --host 0.0.0.0 --port 8765 --db /workspace/plantmatics.sqlite`)*

**2. Forward the port to your laptop:**
```bash
ssh -N -L 8765:127.0.0.1:8765 <user>@<hpc-node>
```

**3. Connect inside Plantmatics Studio:**
Open **Plantmatics Studio**, click **Settings (`⚙`) -> Compute**, expand **Remote HPC Cluster (SSH Tunnel)**, paste `http://127.0.0.1:8765` and your bearer token, and click **Verify Compute Connection**.

</details>

<details>
<summary><b>Optional: Building the Desktop App From Source (Developers)</b></summary>

1. **System Build Libraries:**
   * **Ubuntu / Debian:**
     ```bash
     sudo apt-get update && sudo apt-get install -y \
       libwebkit2gtk-4.1-dev libgtk-3-dev librsvg2-dev \
       libayatana-appindicator3-dev libssl-dev patchelf build-essential
     ```
   * **macOS:** Install Xcode Command Line Tools (`xcode-select --install`).
   * **Windows:** Install Visual Studio Build Tools (`Desktop development with C++`) and Microsoft Edge WebView2.
2. **Install Rust (`rustup`) and Node.js `22+` alongside Python `3.12` (or `pixi`):**
   ```bash
   curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y
   ```
3. **Compile Native Installers:**
   ```bash
   cd gui
   npm ci
   npx tauri build --config '{"bundle":{"createUpdaterArtifacts":false}}'
   ```
   Compiled installers land inside `gui/src-tauri/target/release/bundle/`. For maintainer code signing and release automation, see [`PACKAGING_AND_RELEASE.md`](PACKAGING_AND_RELEASE.md).

</details>
