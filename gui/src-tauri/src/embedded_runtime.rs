use flate2::read::GzDecoder;
use serde::Deserialize;
use sha2::{Digest, Sha256};
use std::fs::{self, File};
use std::io::Read;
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
        clear_webview_http_cache(data_dir);
    }

    prune_superseded_runtimes(data_dir, app_version);

    let rt_dir = if has_rt { Some(target_root.join("runtime")) } else { None };
    let app_dir = if has_app { Some(target_root.join("app")) } else { None };
    Ok(Some((rt_dir, app_dir)))
}

fn parse_semver_tuple(raw: &str) -> (u64, u64, u64) {
    let core = raw.trim().trim_start_matches(['v', 'V']).split('-').next().unwrap_or("");
    let mut parts = core.split('.');
    let major = parts.next().and_then(|s| s.parse::<u64>().ok()).unwrap_or(0);
    let minor = parts.next().and_then(|s| s.parse::<u64>().ok()).unwrap_or(0);
    let patch = parts.next().and_then(|s| s.parse::<u64>().ok()).unwrap_or(0);
    (major, minor, patch)
}

fn compute_sha256_hex(path: &Path) -> Result<String, String> {
    let mut file = File::open(path).map_err(|e| format!("Failed to open {}: {e}", path.display()))?;
    let mut hasher = Sha256::new();
    let mut buf = [0u8; 65_536];
    loop {
        let n = file.read(&mut buf).map_err(|e| format!("Failed reading {}: {e}", path.display()))?;
        if n == 0 {
            break;
        }
        hasher.update(&buf[..n]);
    }
    let digest = hasher.finalize();
    Ok(digest.iter().map(|b| format!("{b:02x}")).collect())
}

pub fn prune_superseded_runtimes(data_dir: &Path, current_version: &str) {
    let rt_parent = data_dir.join("rt");
    let Ok(entries) = fs::read_dir(&rt_parent) else {
        return;
    };
    for entry in entries.flatten() {
        let name = entry.file_name().to_string_lossy().to_string();
        if name == current_version || name == "override_app" || name == "active_app_override.json" {
            continue;
        }
        let path = entry.path();
        if path.is_dir() {
            let _ = fs::remove_dir_all(&path);
        }
    }
}

#[derive(Deserialize)]
struct PendingUpdateHandoff {
    to_version: String,
    staged_installer_path: String,
    sha256: Option<String>,
}

#[derive(Deserialize)]
struct ActiveAppOverride {
    version: String,
}

fn find_extracted_app_dir(extract_root: &Path) -> Option<PathBuf> {
    if extract_root.join("main.py").is_file() {
        return Some(extract_root.to_path_buf());
    }
    if extract_root.join("app").join("main.py").is_file() {
        return Some(extract_root.join("app"));
    }
    if let Ok(entries) = fs::read_dir(extract_root) {
        for entry in entries.flatten() {
            let p = entry.path();
            if p.is_dir() {
                if p.join("app").join("main.py").is_file() {
                    return Some(p.join("app"));
                }
                if p.join("main.py").is_file() {
                    return Some(p);
                }
            }
        }
    }
    None
}

pub fn find_frontend_override_dir(app_dir: &Path) -> Option<PathBuf> {
    let cand = app_dir.join("gui_dist");
    if cand.join("index.html").is_file() {
        Some(cand)
    } else {
        None
    }
}

pub fn clear_webview_http_cache(data_dir: &Path) {
    // Prune stale WebView HTTP cache blobs across app/shell upgrades so outdated index.html
    // manifests never point to removed Vite lazy chunks. Leaves localstorage, studies, and vaults intact.
    for rel in ["WebKitCache", "EBWebView/Default/Cache"] {
        let p = data_dir.join(rel);
        if p.is_dir() {
            let _ = fs::remove_dir_all(&p);
        }
    }
}

pub fn resolve_or_apply_app_override(
    data_dir: &Path,
    base_version: &str,
    on_phase: &dyn Fn(&str),
) -> Result<Option<(PathBuf, String)>, String> {
    let rt_parent = data_dir.join("rt");
    let override_base = rt_parent.join("override_app");
    let active_json = rt_parent.join("active_app_override.json");
    let handoff_path = data_dir.join("updates").join("pending_update_apply.json");

    if handoff_path.is_file() {
        if let Ok(raw) = fs::read_to_string(&handoff_path) {
            if let Ok(handoff) = serde_json::from_str::<PendingUpdateHandoff>(&raw) {
                let archive = PathBuf::from(&handoff.staged_installer_path);
                if archive.is_file() {
                    on_phase(&format!("Applying verified Plantmatics v{} update...", handoff.to_version));
                    if let Some(exp) = handoff.sha256.as_deref().filter(|s| !s.trim().is_empty()) {
                        let actual = compute_sha256_hex(&archive)?;
                        if actual.to_lowercase() != exp.trim().to_lowercase() {
                            let _ = fs::remove_file(&handoff_path);
                            return Err(format!("Staged update SHA-256 mismatch: expected {exp}, got {actual}"));
                        }
                    }
                    let stage_dir = override_base.join(format!("{}.staging", handoff.to_version));
                    if stage_dir.exists() {
                        let _ = fs::remove_dir_all(&stage_dir);
                    }
                    extract_tar_gz(&archive, &stage_dir)?;
                    if let Some(app_src) = find_extracted_app_dir(&stage_dir) {
                        let final_dir = override_base.join(&handoff.to_version);
                        if final_dir.exists() {
                            let _ = fs::remove_dir_all(&final_dir);
                        }
                        fs::create_dir_all(&override_base)
                            .map_err(|e| format!("Failed creating override dir: {e}"))?;
                        fs::rename(&app_src, &final_dir)
                            .map_err(|e| format!("Failed finalizing updated app bundle: {e}"))?;
                        let _ = fs::remove_dir_all(&stage_dir);
                        let _ = fs::write(
                            &active_json,
                            format!("{{\"version\":\"{}\"}}\n", handoff.to_version),
                        );
                        clear_webview_http_cache(data_dir);
                        if let Ok(entries) = fs::read_dir(&override_base) {
                            for e in entries.flatten() {
                                if e.file_name().to_string_lossy() != handoff.to_version && e.path().is_dir() {
                                    let _ = fs::remove_dir_all(e.path());
                                }
                            }
                        }
                    } else {
                        let _ = fs::remove_dir_all(&stage_dir);
                    }
                }
            }
        }
        let _ = fs::remove_file(&handoff_path);
    }

    if active_json.is_file() {
        if let Ok(raw) = fs::read_to_string(&active_json) {
            if let Ok(active) = serde_json::from_str::<ActiveAppOverride>(&raw) {
                if parse_semver_tuple(&active.version) > parse_semver_tuple(base_version) {
                    let cand = override_base.join(&active.version);
                    if cand.join("main.py").is_file() {
                        return Ok(Some((cand, active.version)));
                    }
                } else {
                    let _ = fs::remove_file(&active_json);
                    let _ = fs::remove_dir_all(&override_base);
                    clear_webview_http_cache(data_dir);
                }
            }
        }
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::write::GzEncoder;
    use flate2::Compression;

    #[test]
    fn test_prune_and_staged_update_handoff() {
        let tmp = std::env::temp_dir().join(format!("pm_rt_test_{}", std::process::id()));
        let _ = fs::remove_dir_all(&tmp);
        fs::create_dir_all(tmp.join("rt").join("1.0.0")).unwrap();
        fs::create_dir_all(tmp.join("rt").join("1.0.2")).unwrap();
        prune_superseded_runtimes(&tmp, "1.0.2");
        assert!(!tmp.join("rt").join("1.0.0").exists());
        assert!(tmp.join("rt").join("1.0.2").is_dir());

        let arc_path = tmp.join("updates").join("v1.0.3").join("plantmatics-1.0.3-core.tar.gz");
        fs::create_dir_all(arc_path.parent().unwrap()).unwrap();
        {
            let f = File::create(&arc_path).unwrap();
            let enc = GzEncoder::new(f, Compression::default());
            let mut tar = tar::Builder::new(enc);
            let payload = b"print('v1.0.3')\n";
            let mut hdr = tar::Header::new_gnu();
            hdr.set_size(payload.len() as u64);
            hdr.set_mode(0o644);
            hdr.set_cksum();
            tar.append_data(&mut hdr, "plantmatics-1.0.3/app/main.py", &payload[..]).unwrap();
            let ui_html = b"<!doctype html><html><body>Plantmatics v1.0.3 UI</body></html>\n";
            let mut ui_hdr = tar::Header::new_gnu();
            ui_hdr.set_size(ui_html.len() as u64);
            ui_hdr.set_mode(0o644);
            ui_hdr.set_cksum();
            tar.append_data(&mut ui_hdr, "plantmatics-1.0.3/app/gui_dist/index.html", &ui_html[..]).unwrap();
            tar.finish().unwrap();
        }
        let sha = compute_sha256_hex(&arc_path).unwrap();
        let handoff = tmp.join("updates").join("pending_update_apply.json");
        fs::write(
            &handoff,
            serde_json::json!({
                "to_version": "1.0.3",
                "staged_installer_path": arc_path.to_string_lossy(),
                "sha256": sha,
            })
            .to_string(),
        )
        .unwrap();

        let stale_cache_blob = tmp.join("WebKitCache").join("Version 17").join("Blobs").join("old_index");
        let keep_ls = tmp.join("localstorage").join("keep.sqlite3");
        fs::create_dir_all(stale_cache_blob.parent().unwrap()).unwrap();
        fs::create_dir_all(keep_ls.parent().unwrap()).unwrap();
        fs::write(&stale_cache_blob, b"stale_v141").unwrap();
        fs::write(&keep_ls, b"user_prefs").unwrap();

        let applied = resolve_or_apply_app_override(&tmp, "1.0.2", &|_| {}).unwrap();
        let (app_dir, app_ver) = applied.expect("override app dir");
        assert_eq!(app_ver, "1.0.3");
        assert!(app_dir.join("main.py").is_file());
        assert!(!tmp.join("WebKitCache").exists());
        assert!(keep_ls.is_file());
        let fe_dir = find_frontend_override_dir(&app_dir).expect("frontend gui_dist override dir");
        assert!(fe_dir.join("index.html").is_file());
        assert!(!handoff.exists());
        // Once base binary catches up to 1.0.3, override is cleared automatically
        let after_upgrade = resolve_or_apply_app_override(&tmp, "1.0.3", &|_| {}).unwrap();
        assert!(after_upgrade.is_none());
        let _ = fs::remove_dir_all(&tmp);
    }
}
