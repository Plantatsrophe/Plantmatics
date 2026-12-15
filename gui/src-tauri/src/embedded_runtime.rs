use flate2::read::GzDecoder;
use std::fs::{self, File};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use tar::Archive;

#[cfg(windows)]
use std::os::windows::process::CommandExt;

#[cfg(windows)]
pub const CREATE_NO_WINDOW: u32 = 0x0800_0000;

pub fn runtime_python_path(runtime_root: &Path) -> PathBuf {
    if cfg!(windows) {
        runtime_root.join("python.exe")
    } else {
        runtime_root.join("bin").join("python")
    }
}

pub fn build_runtime_path_env(runtime_root: &Path) -> String {
    let mut entries: Vec<PathBuf> = Vec::new();
    if cfg!(windows) {
        entries.push(runtime_root.to_path_buf());
        entries.push(runtime_root.join("Library").join("mingw-w64").join("bin"));
        entries.push(runtime_root.join("Library").join("usr").join("bin"));
        entries.push(runtime_root.join("Library").join("bin"));
        entries.push(runtime_root.join("Scripts"));
        entries.push(runtime_root.join("bin"));
    } else {
        entries.push(runtime_root.join("bin"));
    }
    let sep = if cfg!(windows) { ";" } else { ":" };
    let prefix = entries
        .into_iter()
        .map(|p| p.to_string_lossy().to_string())
        .collect::<Vec<_>>()
        .join(sep);
    match std::env::var("PATH") {
        Ok(existing) if !existing.is_empty() => format!("{prefix}{sep}{existing}"),
        _ => prefix,
    }
}

pub fn apply_runtime_env(cmd: &mut Command, runtime_root: &Path) {
    cmd.env("PATH", build_runtime_path_env(runtime_root));
    cmd.env("CONDA_PREFIX", runtime_root);
    cmd.env("PYTHONNOUSERSITE", "1");
    cmd.env("PYTHONUTF8", "1");
    let r_home = runtime_root.join("lib").join("R");
    if r_home.is_dir() {
        cmd.env("R_HOME", &r_home);
    }
    let gdal_dir = if cfg!(windows) {
        runtime_root.join("Library").join("share").join("gdal")
    } else {
        runtime_root.join("share").join("gdal")
    };
    if gdal_dir.is_dir() {
        cmd.env("GDAL_DATA", &gdal_dir);
    }
    let proj_dir = if cfg!(windows) {
        runtime_root.join("Library").join("share").join("proj")
    } else {
        runtime_root.join("share").join("proj")
    };
    if proj_dir.is_dir() {
        cmd.env("PROJ_DATA", &proj_dir);
        cmd.env("PROJ_LIB", &proj_dir);
    }

    // Relocated conda-pack OpenSSL binaries retain the CI runner's compiled-in OPENSSLDIR;
    // point TLS libraries (Python ssl/urllib/requests/httpx, curl, R) at the bundled CA store
    // unless the host explicitly provides an existing SSL_CERT_FILE (e.g., corporate proxy CA).
    let host_ca_ok = std::env::var_os("SSL_CERT_FILE")
        .map(PathBuf::from)
        .map(|p| p.is_file())
        .unwrap_or(false);
    if !host_ca_ok {
        let ca_candidates: Vec<PathBuf> = if cfg!(windows) {
            vec![
                runtime_root.join("Library").join("ssl").join("cacert.pem"),
                runtime_root.join("Library").join("ssl").join("cert.pem"),
                runtime_root.join("ssl").join("cacert.pem"),
                runtime_root.join("Lib").join("site-packages").join("certifi").join("cacert.pem"),
            ]
        } else {
            vec![
                runtime_root.join("ssl").join("cacert.pem"),
                runtime_root.join("ssl").join("cert.pem"),
                runtime_root.join("lib").join("python3.12").join("site-packages").join("certifi").join("cacert.pem"),
            ]
        };
        if let Some(ca_file) = ca_candidates.into_iter().find(|p| p.is_file()) {
            cmd.env("SSL_CERT_FILE", &ca_file);
            cmd.env("REQUESTS_CA_BUNDLE", &ca_file);
            cmd.env("CURL_CA_BUNDLE", &ca_file);
        }
    }
    let host_ca_dir_ok = std::env::var_os("SSL_CERT_DIR")
        .map(PathBuf::from)
        .map(|p| p.is_dir())
        .unwrap_or(false);
    if !host_ca_dir_ok {
        let certs_dir = if cfg!(windows) {
            runtime_root.join("Library").join("ssl").join("certs")
        } else {
            runtime_root.join("ssl").join("certs")
        };
        if certs_dir.is_dir() {
            cmd.env("SSL_CERT_DIR", &certs_dir);
        }
    }
}

fn extract_tar_gz(archive_path: &Path, dest_dir: &Path) -> Result<(), String> {
    fs::create_dir_all(dest_dir)
        .map_err(|e| format!("Failed to create extraction directory {}: {e}", dest_dir.display()))?;
    let file = File::open(archive_path)
        .map_err(|e| format!("Failed to open archive {}: {e}", archive_path.display()))?;
    let gz = GzDecoder::new(file);
    let mut archive = Archive::new(gz);
    archive.set_preserve_permissions(true);
    archive.set_unpack_xattrs(false);
    archive
        .unpack(dest_dir)
        .map_err(|e| format!("Failed to unpack {}: {e}", archive_path.display()))?;
    Ok(())
}

fn run_conda_unpack(runtime_root: &Path) -> Result<(), String> {
    let py_exe = runtime_python_path(runtime_root);
    let path_env = build_runtime_path_env(runtime_root);

    let mut cmd_opt: Option<Command> = None;
    if cfg!(windows) {
        let unpack_exe = runtime_root.join("Scripts").join("conda-unpack.exe");
        let unpack_py = runtime_root.join("Scripts").join("conda-unpack-script.py");
        if unpack_exe.is_file() {
            cmd_opt = Some(Command::new(&unpack_exe));
        } else if unpack_py.is_file() && py_exe.is_file() {
            let mut c = Command::new(&py_exe);
            c.arg(&unpack_py);
            cmd_opt = Some(c);
        }
    } else {
        let unpack_script = runtime_root.join("bin").join("conda-unpack");
        if unpack_script.is_file() && py_exe.is_file() {
            let mut c = Command::new(&py_exe);
            c.arg(&unpack_script);
            cmd_opt = Some(c);
        }
    }

    let Some(mut cmd) = cmd_opt else {
        return Ok(());
    };
    cmd.current_dir(runtime_root)
        .env("PATH", &path_env)
        .env("CONDA_PREFIX", runtime_root)
        .env("PYTHONNOUSERSITE", "1")
        .stdout(Stdio::null())
        .stderr(Stdio::piped());
    #[cfg(windows)]
    cmd.creation_flags(CREATE_NO_WINDOW);

    let out = cmd
        .output()
        .map_err(|e| format!("Failed to run conda-unpack: {e}"))?;
    if !out.status.success() {
        let err_msg = String::from_utf8_lossy(&out.stderr).trim().to_string();
        return Err(format!("conda-unpack exited with {}: {}", out.status, err_msg));
    }
    Ok(())
}

pub fn prepare_bundled_archives(
    res_dir: &Path,
    data_dir: &Path,
    app_version: &str,
    on_phase: &dyn Fn(&str),
) -> Result<Option<(Option<PathBuf>, Option<PathBuf>)>, String> {
    let rt_arc = res_dir.join("runtime_bundle.tar.gz");
    let app_arc = res_dir.join("app_bundle.tar.gz");
    let has_rt = rt_arc.is_file();
    let has_app = app_arc.is_file();
    if !has_rt && !has_app {
        return Ok(None);
    }

    let rt_len = if has_rt { fs::metadata(&rt_arc).map(|m| m.len()).unwrap_or(0) } else { 0 };
    let app_len = if has_app { fs::metadata(&app_arc).map(|m| m.len()).unwrap_or(0) } else { 0 };
    let expected_sig = format!("v={app_version};rt={rt_len};app={app_len}");

    let target_root = data_dir.join("rt").join(app_version);
    let stamp_path = target_root.join(".ready");
    let already_ready = fs::read_to_string(&stamp_path)
        .map(|s| s.trim() == expected_sig)
        .unwrap_or(false);

    if !already_ready {
        let staging_root = data_dir.join("rt").join(format!("{app_version}.staging"));
        if staging_root.exists() {
            let _ = fs::remove_dir_all(&staging_root);
        }
        fs::create_dir_all(&staging_root)
            .map_err(|e| format!("Failed to create staging dir: {e}"))?;

        if has_rt {
            on_phase("Extracting embedded Python & R runtime (one-time first launch)...");
            extract_tar_gz(&rt_arc, &staging_root.join("runtime"))?;
        }
        if has_app {
            on_phase("Extracting Plantmatics application bundle...");
            extract_tar_gz(&app_arc, &staging_root.join("app"))?;
        }

        if target_root.exists() {
            let _ = fs::remove_dir_all(&target_root);
        }
        fs::rename(&staging_root, &target_root)
            .map_err(|e| format!("Failed to finalize runtime directory: {e}"))?;

        if has_rt {
            on_phase("Configuring embedded runtime paths...");
            run_conda_unpack(&target_root.join("runtime"))?;
        }
        fs::write(&stamp_path, format!("{expected_sig}\n"))
            .map_err(|e| format!("Failed to write runtime ready stamp: {e}"))?;
    }

    let rt_dir = if has_rt { Some(target_root.join("runtime")) } else { None };
    let app_dir = if has_app { Some(target_root.join("app")) } else { None };
    Ok(Some((rt_dir, app_dir)))
}
