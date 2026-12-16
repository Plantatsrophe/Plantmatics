mod embedded_runtime;

use embedded_runtime::{
    apply_runtime_env, find_frontend_override_dir, prepare_bundled_archives,
    resolve_or_apply_app_override, runtime_python_path,
};
use serde::{Deserialize, Serialize};
use std::fs;
use std::net::TcpStream;
use std::path::{Path, PathBuf};
use std::process::{Child, Command};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};
use tauri::{Emitter, Manager, State};
use tauri_plugin_updater::UpdaterExt;

#[cfg(windows)]
use std::os::windows::process::CommandExt;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BackendConfig {
    pub base_url: String,
    pub mode: String,
    pub api_token: Option<String>,
    pub app_flavor: String,
    pub embedded_runtime: bool,
    pub frontend_override_active: bool,
    pub native_updater_configured: bool,
    pub startup_phase: String,
    pub startup_error: Option<String>,
}

struct BackendState {
    config: Mutex<BackendConfig>,
    sidecar: Arc<Mutex<Option<Child>>>,
    active_work_guard: Arc<Mutex<bool>>,
}

#[tauri::command]
fn set_active_work_guard(state: State<'_, BackendState>, active: bool) {
    if let Ok(mut g) = state.active_work_guard.lock() {
        *g = active;
    }
}

#[tauri::command]
fn get_backend_config(state: State<'_, BackendState>) -> BackendConfig {
    state.config.lock().expect("backend config mutex").clone()
}

#[tauri::command]
fn set_window_theme(window: tauri::WebviewWindow, theme: String) -> Result<(), String> {
    let target = if theme == "light-archival" {
        Some(tauri::Theme::Light)
    } else {
        Some(tauri::Theme::Dark)
    };
    window.set_theme(target).map_err(|e| e.to_string())
}

#[tauri::command]
fn set_remote_ssh_backend(
    state: State<'_, BackendState>,
    base_url: String,
    api_token: Option<String>,
) -> Result<BackendConfig, String> {
    if !base_url.starts_with("http://127.0.0.1:") && !base_url.starts_with("https://") {
        return Err("Remote attach URL must use localhost SSH tunnel (http://127.0.0.1:PORT) or https://.".into());
    }
    let mut guard = state.config.lock().map_err(|e| e.to_string())?;
    let updated = BackendConfig {
        base_url: base_url.trim_end_matches('/').to_string(),
        mode: "remote_ssh_hpc".to_string(),
        api_token,
        app_flavor: guard.app_flavor.clone(),
        embedded_runtime: guard.embedded_runtime,
        frontend_override_active: guard.frontend_override_active,
        native_updater_configured: guard.native_updater_configured,
        startup_phase: "ready".to_string(),
        startup_error: None,
    };
    *guard = updated.clone();
    Ok(updated)
}

fn has_valid_updater_pubkey(app: &tauri::App) -> bool {
    app.config()
        .plugins
        .0
        .get("updater")
        .and_then(|v| v.get("pubkey"))
        .and_then(|v| v.as_str())
        .map(|s| {
            let trimmed = s.trim();
            !trimmed.is_empty() && !trimmed.contains("PLACEHOLDER")
        })
        .unwrap_or(false)
}

const TAURI_BETA_FEED_URL: &str =
    "https://raw.githubusercontent.com/Plantatsrophe/Plantmatics/updater-feeds/tauri-latest-beta.json";

#[tauri::command]
async fn check_and_install_native_update(
    app: tauri::AppHandle,
    state: State<'_, BackendState>,
    channel: Option<String>,
) -> Result<String, String> {
    let enabled = state
        .config
        .lock()
        .map(|g| g.native_updater_configured)
        .unwrap_or(false);
    if !enabled {
        return Ok("FALLBACK_TARBALL".to_string());
    }
    let updater = if channel.as_deref() == Some("beta") {
        let beta_url = tauri::Url::parse(TAURI_BETA_FEED_URL).map_err(|e| e.to_string())?;
        app.updater_builder()
            .endpoints(vec![beta_url])
            .map_err(|e| e.to_string())?
            .build()
            .map_err(|e| e.to_string())?
    } else {
        app.updater().map_err(|e| e.to_string())?
    };
    let Some(update) = updater.check().await.map_err(|e| e.to_string())? else {
        return Ok("UP_TO_DATE".to_string());
    };
    let _ver = update.version.clone();
    let app_for_dl = app.clone();
    let mut downloaded: u64 = 0;
    update
        .download_and_install(
            move |chunk_len, content_len| {
                downloaded = downloaded.saturating_add(chunk_len as u64);
                let _ = app_for_dl.emit("native-update-progress", serde_json::json!({ "downloaded": downloaded, "total": content_len }));
            },
            || {},
        )
        .await
        .map_err(|e| e.to_string())?;
    if let Ok(mut guard) = state.sidecar.lock() {
        if let Some(mut proc_h) = guard.take() {
            let _ = proc_h.kill();
            let _ = proc_h.wait();
        }
    }
    app.restart();
    #[allow(unreachable_code)]
    Ok(format!("INSTALLED:{_ver}"))
}

#[tauri::command]
fn restart_application(app: tauri::AppHandle, state: State<'_, BackendState>) {
    if let Ok(mut guard) = state.sidecar.lock() {
        if let Some(mut proc_h) = guard.take() {
            let _ = proc_h.kill();
            let _ = proc_h.wait();
        }
    }
    app.restart();
}

fn find_dev_workspace_root() -> Option<PathBuf> {
    let mut candidates: Vec<PathBuf> = Vec::new();
    if let Ok(cwd) = std::env::current_dir() {
        candidates.push(cwd.clone());
        if let Some(p) = cwd.parent() {
            candidates.push(p.to_path_buf());
        }
    }
    if let Ok(exe) = std::env::current_exe() {
        let mut cur = exe.parent();
        for _ in 0..6 {
            if let Some(dir) = cur {
                candidates.push(dir.to_path_buf());
                cur = dir.parent();
            }
        }
    }
    for cand in candidates {
        if cand.join("main.py").is_file()
            && (cand.join("plantmatics").join("gui_backend").is_dir()
                || cand.join("scripts").join("gui_backend").is_dir())
        {
            return Some(cand);
        }
    }
    None
}

fn resolve_embedded_paths(resource_dir: Option<&Path>) -> (String, String, Option<PathBuf>, bool) {
    if let Some(res_dir) = resource_dir {
        let py_rel = runtime_python_path(&res_dir.join("runtime"));
        let main_rel = res_dir.join("app").join("main.py");
        let offline_dir = res_dir.join("offline_assets");
        let opt_offline = if offline_dir.is_dir() { Some(offline_dir) } else { None };
        if py_rel.is_file() && main_rel.is_file() {
            return (
                py_rel.to_string_lossy().to_string(),
                main_rel.to_string_lossy().to_string(),
                opt_offline,
                true,
            );
        }
        if opt_offline.is_some() {
            let (py, script) = resolve_fallback_python_and_main();
            return (py, script, opt_offline, false);
        }
    }
    let (py, script) = resolve_fallback_python_and_main();
    let env_offline = std::env::var("PLANTMATICS_OFFLINE_BUNDLE_DIR").ok().map(PathBuf::from);
    (py, script, env_offline, false)
}

fn resolve_fallback_python_and_main() -> (String, String) {
    if let (Ok(py), Ok(script)) = (std::env::var("PLANTMATICS_PYTHON"), std::env::var("PLANTMATICS_MAIN_PY")) {
        return (py, script);
    }
    if let Some(ws) = find_dev_workspace_root() {
        let venv_py = if cfg!(windows) {
            ws.join(".venv").join("Scripts").join("python.exe")
        } else {
            ws.join(".venv").join("bin").join("python")
        };
        let py = if venv_py.is_file() {
            venv_py.to_string_lossy().to_string()
        } else if cfg!(windows) {
            "python".to_string()
        } else {
            "python3".to_string()
        };
        return (py, ws.join("main.py").to_string_lossy().to_string());
    }
    (
        std::env::var("PLANTMATICS_PYTHON")
            .unwrap_or_else(|_| if cfg!(windows) { "python".to_string() } else { "python3".to_string() }),
        std::env::var("PLANTMATICS_MAIN_PY").unwrap_or_else(|_| "../main.py".to_string()),
    )
}

fn port_is_listening(port: u16) -> bool {
    TcpStream::connect_timeout(&([127, 0, 0, 1], port).into(), Duration::from_millis(120)).is_ok()
}

fn try_spawn_local_backend(
    port: u16,
    py_exe: &str,
    main_script: &str,
    runtime_root: Option<&Path>,
    res_dir: Option<&Path>,
    offline_dir: Option<&Path>,
    app_flavor: &str,
    app_data_dir: Option<&Path>,
    frontend_override_dir: Option<&Path>,
) -> Result<Option<Child>, String> {
    if port_is_listening(port) {
        return Ok(None);
    }
    let mut cmd = Command::new(py_exe);
    cmd.args(["-u", main_script, "serve-gui", "--host", "127.0.0.1", "--port", &port.to_string()]);
    if let Some(script_parent) = Path::new(main_script).parent() {
        if script_parent.is_dir() {
            cmd.current_dir(script_parent);
        }
    }
    if let Some(rt) = runtime_root {
        apply_runtime_env(&mut cmd, rt);
    }
    if let Some(data_dir) = app_data_dir {
        let _ = fs::create_dir_all(data_dir);
        cmd.env("PLANTMATICS_WORKSPACE_ROOT", data_dir);
        cmd.env("PLANTMATICS_ASSET_DEST_DIR", data_dir);
        cmd.args(["--db", &data_dir.join("plantmatics.sqlite").to_string_lossy()]);
    }
    if let Some(r_dir) = res_dir {
        let tut_dir = r_dir.join("tutorial_assets");
        if tut_dir.is_dir() {
            cmd.env("PLANTMATICS_TUTORIAL_ASSETS_DIR", &tut_dir);
        }
    }
    cmd.env("PLANTMATICS_APP_FLAVOR", app_flavor);
    if let Some(off) = offline_dir {
        cmd.env("PLANTMATICS_OFFLINE_BUNDLE_DIR", off);
    }
    if let Some(fe_dir) = frontend_override_dir {
        cmd.env("PLANTMATICS_FRONTEND_OVERRIDE_DIR", fe_dir);
    }
    #[cfg(windows)]
    cmd.creation_flags(embedded_runtime::CREATE_NO_WINDOW);

    let child = cmd
        .spawn()
        .map_err(|e| format!("Failed to spawn Python backend ({py_exe} {main_script}): {e}"))?;
    Ok(Some(child))
}

#[cfg_attr(mobile, tauri::mobile_entry_point)]
pub fn run() {
    let port: u16 = std::env::var("PLANTMATICS_GUI_PORT")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(8765);
    let autostart = std::env::var("PLANTMATICS_NO_AUTOSTART").is_err();

    tauri::Builder::default()
        .plugin(tauri_plugin_dialog::init())
        .plugin(tauri_plugin_shell::init())
        .setup(move |app| {
            let native_updater_ok = has_valid_updater_pubkey(app);
            if native_updater_ok {
                let _ = app.handle().plugin(tauri_plugin_updater::Builder::new().build());
            }
            let res_dir = app.path().resource_dir().ok();
            let data_dir = app.path().app_data_dir().ok();
            let app_version = app.package_info().version.to_string();
            let (fallback_py, fallback_main, fallback_offline, direct_embedded) =
                resolve_embedded_paths(res_dir.as_deref());
            let has_bundled_rt = res_dir
                .as_ref()
                .map(|r| r.join("runtime_bundle.tar.gz").is_file())
                .unwrap_or(false);
            let flavor = if fallback_offline.is_some() { "offline" } else { "core" }.to_string();
            let sidecar_slot: Arc<Mutex<Option<Child>>> = Arc::new(Mutex::new(None));
            let initial = BackendConfig {
                base_url: format!("http://127.0.0.1:{}", port),
                mode: "local_desktop".to_string(),
                api_token: std::env::var("PLANTMATICS_API_TOKEN").ok(),
                app_flavor: flavor.clone(),
                embedded_runtime: direct_embedded || has_bundled_rt,
                frontend_override_active: false,
                native_updater_configured: native_updater_ok,
                startup_phase: if has_bundled_rt {
                    "Preparing embedded Plantmatics runtime...".to_string()
                } else {
                    "Starting local compute backend...".to_string()
                },
                startup_error: None,
            };
            app.manage(BackendState {
                config: Mutex::new(initial),
                sidecar: Arc::clone(&sidecar_slot),
                active_work_guard: Arc::new(Mutex::new(false)),
            });

            if autostart {
                let app_handle = app.handle().clone();
                std::thread::spawn(move || {
                    let update_phase = |phase: &str, err: Option<String>| {
                        if let Some(st) = app_handle.try_state::<BackendState>() {
                            if let Ok(mut g) = st.config.lock() {
                                g.startup_phase = phase.to_string();
                                g.startup_error = err.clone();
                            }
                        }
                        let _ = app_handle.emit("backend-startup-status", phase.to_string());
                    };

                    let mut eff_py = fallback_py;
                    let mut eff_main = fallback_main;
                    let mut eff_rt_root: Option<PathBuf> = if direct_embedded {
                        res_dir.as_ref().map(|r| r.join("runtime"))
                    } else {
                        None
                    };
                    let mut eff_fe_override: Option<PathBuf> = None;

                    if !direct_embedded {
                        if let (Some(r_dir), Some(d_dir)) = (res_dir.as_deref(), data_dir.as_deref()) {
                            match prepare_bundled_archives(r_dir, d_dir, &app_version, &|msg| {
                                update_phase(msg, None);
                            }) {
                                Ok(Some((rt_opt, app_opt))) => {
                                    if let Some(rt_dir) = rt_opt {
                                        let cand_py = runtime_python_path(&rt_dir);
                                        if cand_py.is_file() {
                                            eff_py = cand_py.to_string_lossy().to_string();
                                            eff_rt_root = Some(rt_dir);
                                        }
                                    }
                                    if let Some(app_dir) = app_opt {
                                        let cand_main = app_dir.join("main.py");
                                        if cand_main.is_file() {
                                            eff_main = cand_main.to_string_lossy().to_string();
                                        }
                                    }
                                }
                                Ok(None) => {}
                                Err(err_msg) => {
                                    update_phase("error", Some(err_msg));
                                    return;
                                }
                            }
                            if let Ok(Some(override_app)) = resolve_or_apply_app_override(d_dir, &app_version, &|msg| {
                                update_phase(msg, None);
                            }) {
                                let cand_main = override_app.join("main.py");
                                if cand_main.is_file() {
                                    eff_main = cand_main.to_string_lossy().to_string();
                                }
                                eff_fe_override = find_frontend_override_dir(&override_app);
                            }
                        }
                    }

                    if eff_fe_override.is_some() {
                        if let Some(st) = app_handle.try_state::<BackendState>() {
                            if let Ok(mut g) = st.config.lock() {
                                g.frontend_override_active = true;
                            }
                        }
                    }

                    update_phase("Starting Plantmatics compute backend...", None);
                    match try_spawn_local_backend(
                        port,
                        &eff_py,
                        &eff_main,
                        eff_rt_root.as_deref(),
                        res_dir.as_deref(),
                        fallback_offline.as_deref(),
                        &flavor,
                        data_dir.as_deref(),
                        eff_fe_override.as_deref(),
                    ) {
                        Ok(spawned) => {
                            if let Ok(mut guard) = sidecar_slot.lock() {
                                *guard = spawned;
                            }
                        }
                        Err(err_msg) => {
                            update_phase("error", Some(err_msg));
                            return;
                        }
                    }

                    let deadline = Instant::now() + Duration::from_secs(120);
                    while Instant::now() < deadline {
                        if port_is_listening(port) {
                            update_phase("ready", None);
                            let _ = app_handle.emit("backend-ready", port);
                            if eff_fe_override.is_some() {
                                if let Some(win) = app_handle.get_webview_window("main") {
                                    if let Ok(url) = tauri::Url::parse(&format!("http://127.0.0.1:{port}/")) {
                                        let _ = win.navigate(url);
                                    }
                                }
                            }
                            return;
                        }
                        std::thread::sleep(Duration::from_millis(120));
                    }
                    update_phase(
                        "error",
                        Some(format!("Local backend did not respond on port {port} within 120s.")),
                    );
                });
            }
            Ok(())
        })
        .invoke_handler(tauri::generate_handler![
            get_backend_config,
            set_window_theme,
            set_remote_ssh_backend,
            set_active_work_guard,
            restart_application,
            check_and_install_native_update
        ])
        .on_window_event(|window, event| match event {
            tauri::WindowEvent::CloseRequested { api, .. } => {
                let busy = window
                    .try_state::<BackendState>()
                    .and_then(|s| s.active_work_guard.lock().ok().map(|g| *g))
                    .unwrap_or(false);
                if busy {
                    api.prevent_close();
                    let _ = window.emit("window-close-requested-busy", true);
                }
            }
            tauri::WindowEvent::Destroyed => {
                if let Some(state) = window.try_state::<BackendState>() {
                    if let Ok(mut guard) = state.sidecar.lock() {
                        if let Some(mut proc_h) = guard.take() {
                            let _ = proc_h.kill();
                        }
                    }
                }
            }
            _ => {}
        })
        .run(tauri::generate_context!())
        .expect("error running Plantmatics Studio");
}
