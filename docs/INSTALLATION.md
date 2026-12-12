# Plantmatics Studio Installation Guide

**No coding, no command line, and no Python or R setup required.**

I packaged **Plantmatics Studio** as a regular desktop application for Windows and macOS alongside Linux so herbarium curators and botanists can install it by clicking just like any other app. Everything needed to run analyses comes bundled inside the installer.

---

## Step 1: Pick the Right Download

Open the **[Plantmatics Releases Page](https://github.com/Plantatsrophe/Plantmatics/releases)** in your web browser and scroll down to the **Assets** list on the newest release. You will see two versions for each computer type:

| Version | Size | Which One Should You Pick? |
| :--- | :---: | :--- |
| **Standard Installer** *(Recommended for almost everyone)* | `~450 MB` | Pick this if your computer has normal internet access. The app installs quickly, then downloads the AI plant-vision models and world map data inside the app with one click. |
| **Offline Complete Installer** *(Names include `offline`)* | `~2.5 GB` | Pick this if you are installing on a museum digitization computer with **no internet access** or a field laptop. Every AI model and global data pack is already built in. |

---

## Step 2: Install on Your Computer

Click your computer type below and follow the numbered steps.

### Windows (`Windows 10` or `Windows 11`)

*Need at least `8 GB` of memory (`32 GB` recommended for large studies) and `20 GB` of free disk space.*

1. Go to the **[Plantmatics Releases Page](https://github.com/Plantatsrophe/Plantmatics/releases)** and click **`Plantmatics.Studio_..._x64_en-US.msi`** (or the `.exe` installer).
2. Wait for the download to finish, then open your **Downloads** folder and **double-click** the file you just downloaded.
3. Click **Next**, accept the license, and click **Install**. If Windows asks *"Do you want to allow this app to make changes to your device?"*, click **Yes**.
4. When the setup finishes, click **Finish**.
5. Click your Windows **Start** button, type **Plantmatics Studio**, and click the app icon to open it.

---

### Mac (`macOS 14 Sonoma` or newer)

*Need at least `8 GB` of memory (`32 GB` recommended for large studies) and `20 GB` of free disk space.*

1. **Check which chip your Mac uses:** Click the **Apple logo (``)** in the top-left corner of your screen and click **About This Mac**.
   * If you see **Apple M1, M2, M3, or M4**, choose the **`aarch64.dmg`** (Apple Silicon) download.
   * If you see **Intel**, choose the **`x86_64.dmg`** download.
2. Go to the **[Plantmatics Releases Page](https://github.com/Plantatsrophe/Plantmatics/releases)** and click your matching **`.dmg`** file to download it.
3. Open your **Downloads** folder and **double-click** the `.dmg` file. A new window will open showing the **Plantmatics Studio** icon next to an **Applications** folder icon.
4. **Click and drag** the **Plantmatics Studio** icon onto the **Applications** folder icon and let go.
5. Open your **Applications** folder (or press `Command + Space`, type **Plantmatics Studio**, and press **Return**) to launch the app.

---

### Linux (`Ubuntu`, `Linux Mint`, `Pop!_OS`, `Fedora`)

*Works on any modern `64-bit` Linux desktop with at least `8 GB` of memory and `20 GB` of free disk space.*

#### Option 1: Software Installer (Easiest for Ubuntu / Linux Mint / Pop!_OS)
1. Go to the **[Plantmatics Releases Page](https://github.com/Plantatsrophe/Plantmatics/releases)** and click the **`.deb`** file (`plantmatics-studio_..._amd64.deb`).
2. Open your **Downloads** folder and **double-click** the `.deb` file.
3. Your system's **App Center** or **Software Install** window will open. Click the green **Install** button and enter your computer password when asked.
4. Open **Plantmatics Studio** from your Applications menu.

#### Option 2: Portable App File (Works on Any Linux Distribution Without Installing)
1. Go to the **[Plantmatics Releases Page](https://github.com/Plantatsrophe/Plantmatics/releases)** and click the **`.AppImage`** file.
2. Open your **Downloads** folder and **right-click** the `.AppImage` file, then click **Properties**.
3. Open the **Permissions** tab and check the box labeled **Allow executing file as program** (or **Executable as Program**), then close Properties.
4. **Double-click** the `.AppImage` file to open **Plantmatics Studio**.

*(On Fedora, double-click the `.rpm` file in your Downloads folder and click **Install** inside GNOME Software.)*

---

## Step 3: First-Time Setup Inside the App (1 Click)

The very first time you open **Plantmatics Studio** (using the Standard Installer), the **Setup & Model Installer** pops up automatically:

![Plantmatics 2.0 Setup and Model Installer showing Full Complete Install pre-selected](readme_assets/gui_install_wizard.png)

1. Notice your computer's graphics card or processor is detected automatically in the top-right badge (Plantmatics runs on dedicated or unified GPUs as well as standard CPUs automatically).
2. **Full Complete Install** is already selected for you by default. It includes all `8` plant-vision models, organ sidecars, and global map/soil packs (`~683 MB`).
3. Click the green **Install Everything** button and watch the progress bars fill to `100%`. If your internet cuts out halfway through, just click **Install Everything** again and it will pick up right where it left off.
4. When you see the green **"All Vision Models & Data Packs Installed"** screen, click **Enter Plantmatics Studio**.
5. **Try a 3-Minute Guided Tour:** On the Welcome Hub, click **Launch 3-Min Tour** on any of the three built-in real herbarium tutorials (*Packera*, *Quercus*, or *Asplenium*) to test the entire workspace offline with zero extra downloads.

*(If you installed the **Offline Complete Installer**, Step 3 finishes automatically with zero internet connection needed.)*

---

## Step 4: Installing on an Offline Museum Computer

If your herbarium digitization computer is disconnected from the internet:

1. On a computer that has internet, download the **Offline Complete Installer** (`offline` in the filename) from the **[Plantmatics Releases Page](https://github.com/Plantatsrophe/Plantmatics/releases)**.
2. Copy that single installer file onto a USB flash drive.
3. Plug the USB drive into your offline museum computer, copy the installer onto the desktop, and follow the normal **Step 2** double-click instructions above.
4. When you open **Plantmatics Studio**, it recognizes the built-in offline bundle automatically and runs with zero internet requests.

---

## Keeping Plantmatics Up to Date (Zero Re-Downloading)

You never need to manually hunt for new installers when a new version comes out:

1. Open **Plantmatics Studio** and click the **Gear icon (`⚙`)** in the top-right or bottom-left corner to open **Settings**.
2. Click **Updates** in the left menu.
3. Click **Check for Updates**. If a newer version is ready, click **Download Update**, wait for the progress bar to verify the download automatically, and click **Apply & Restart**.

---

## Frequently Asked Questions (No Terminal Needed)

| Question | Simple Answer |
| :--- | :--- |
| **Do I need to install Python, R, or Git first?** | **No.** The desktop installer includes its own private Python, R, and mapping engine so it never touches or breaks anything else on your computer. |
| **Will Plantmatics work on a regular laptop without a fancy graphics card?** | **Yes.** Plantmatics detects your hardware automatically and adapts to `8 GB` laptops or CPU-only machines in Low-RAM mode. You can switch between **Eco**, **Balanced**, **Max Speed**, or **Custom** presets anytime under **Settings -> Compute & Performance**. |
| **What if my internet drops while downloading the AI vision models?** | **No problem.** Downloads are resumable and checksum-verified. Re-open **Downloads** from the left sidebar (or click **Model Installer** on the Welcome Hub) and resume without losing progress. |
| **Where do my studies, annotations, and exported keys get saved?** | Everything stays privately on your own computer inside your chosen study folder. You can open your exported files anytime by clicking **Reveal Exports Folder** inside **Publication & Reader**. |
| **Can I use Plantmatics in Spanish, Portuguese, or French?** | **Yes.** Click the **Gear icon (`⚙`)** -> **Appearance** -> choose English, Español, Português, or Français from the **Language** menu. |

---

## Optional: Power-User, Package Manager, & University HPC Installs

Most users can stop here. Expand the drawers below only if you prefer command-line package managers, want to connect your desktop app to a university `SLURM` supercomputer, or want to build from source code.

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
  sudo apt install ./plantmatics-studio_*.deb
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
<summary><b>Optional: Connecting Your Desktop App to a University SLURM HPC Cluster</b></summary>

For massive multi-thousand-sheet monographs on university GPU nodes, run the Plantmatics compute engine inside an Apptainer or Docker container on your HPC cluster and attach your laptop's **Plantmatics Studio** GUI over an encrypted SSH tunnel.

**1. Start the compute backend on your HPC GPU node (Apptainer / Singularity, no root needed):**
```bash
apptainer build plantmatics.sif packaging/containers/plantmatics.def
export PLANTMATICS_API_TOKEN="$(openssl rand -hex 24)"
apptainer run --nv --bind "$PWD/workspace:/workspace" plantmatics.sif \
  serve-gui --host 127.0.0.1 --port 8765 --db /workspace/plantmatics.sqlite --api-token "$PLANTMATICS_API_TOKEN"
```

*(Docker alternative: `docker run --rm -p 127.0.0.1:8765:8765 -v "$PWD/workspace:/workspace" ghcr.io/plantatsrophe/plantmatics:latest serve-gui --host 0.0.0.0 --port 8765 --db /workspace/plantmatics.sqlite`)*

**2. Forward the port to your laptop:**
```bash
ssh -N -L 8765:127.0.0.1:8765 <user>@<hpc-node>
```

**3. Connect inside Plantmatics Studio:**
Open **Plantmatics Studio** on your laptop -> click the **Gear icon (`⚙`)** -> click **Compute & HPC** -> paste `http://127.0.0.1:8765` and your token -> click **Verify Compute Connection**.

</details>

<details>
<summary><b>Optional: Building the Desktop App From Source (Developers)</b></summary>

1. **System Build Tools:**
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
3. **Compile Native Installers:**
   ```bash
   cd gui
   npm ci
   npx tauri build --config '{"bundle":{"createUpdaterArtifacts":false}}'
   ```
   Built installers land inside `gui/src-tauri/target/release/bundle/`. For maintainer code signing and release publication, see [`PACKAGING_AND_RELEASE.md`](PACKAGING_AND_RELEASE.md).

</details>
