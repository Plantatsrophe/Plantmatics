use serde::{Deserialize, Serialize};
use std::net::TcpStream;
use std::path::{Path, PathBuf};
use std::process::{Child, Command};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};
use tauri::{Emitter, Manager, State};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BackendConfig {
    pub base_url: String,
    pub mode: String,
    pub api_token: Option<String>,
    pub app_flavor: String,
    pub embedded_runtime: bool,
}

struct BackendState {
    config: Mutex<BackendConfig>,
    sidecar: Arc<Mutex<Option<Child>>>,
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
    };
    *guard = updated.clone();
    Ok(updated)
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
        let py_rel = if cfg!(windows) {
            res_dir.join("runtime").join("python.exe")
        } else {
            res_dir.join("runtime").join("bin").join("python")
        };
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
        } else {
            "python3".to_string()
        };
        return (py, ws.join("main.py").to_string_lossy().to_string());
    }
    (
        std::env::var("PLANTMATICS_PYTHON").unwrap_or_else(|_| "python3".to_string()),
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
    offline_dir: Option<&Path>,
    app_flavor: &str,
    app_data_dir: Option<&Path>,
) -> Option<Child> {
    if port_is_listening(port) {
        return None;
    }
    let mut cmd = Command::new(py_exe);
    cmd.args(["-u", main_script, "serve-gui", "--host", "127.0.0.1", "--port", &port.to_string()]);
    if let Some(data_dir) = app_data_dir {
        let _ = std::fs::create_dir_all(data_dir);
        cmd.env("PLANTMATICS_WORKSPACE_ROOT", data_dir);
        cmd.args(["--db", &data_dir.join("plantmatics.sqlite").to_string_lossy()]);
    }
    cmd.env("PLANTMATICS_APP_FLAVOR", app_flavor);
    if let Some(off) = offline_dir {
        cmd.env("PLANTMATICS_OFFLINE_BUNDLE_DIR", off);
    }
    let child = cmd.spawn().ok()?;
    Some(child)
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
            let res_dir = app.path().resource_dir().ok();
            let data_dir = app.path().app_data_dir().ok();
            let (py_exe, main_script, offline_dir, embedded) = resolve_embedded_paths(res_dir.as_deref());
            let flavor = if offline_dir.is_some() { "offline" } else { "core" }.to_string();
            let sidecar_slot: Arc<Mutex<Option<Child>>> = Arc::new(Mutex::new(None));
            let initial = BackendConfig {
                base_url: format!("http://127.0.0.1:{}", port),
                mode: "local_desktop".to_string(),
                api_token: std::env::var("PLANTMATICS_API_TOKEN").ok(),
                app_flavor: flavor.clone(),
                embedded_runtime: embedded,
            };
            app.manage(BackendState {
                config: Mutex::new(initial),
                sidecar: Arc::clone(&sidecar_slot),
            });

            if autostart {
                let app_handle = app.handle().clone();
                std::thread::spawn(move || {
                    let spawned = try_spawn_local_backend(
                        port,
                        &py_exe,
                        &main_script,
                        offline_dir.as_deref(),
                        &flavor,
                        data_dir.as_deref(),
                    );
                    if let Ok(mut guard) = sidecar_slot.lock() {
                        *guard = spawned;
                    }
                    let deadline = Instant::now() + Duration::from_secs(10);
                    while Instant::now() < deadline {
                        if port_is_listening(port) {
                            let _ = app_handle.emit("backend-ready", port);
                            break;
                        }
                        std::thread::sleep(Duration::from_millis(80));
                    }
                });
            }
            Ok(())
        })
        .invoke_handler(tauri::generate_handler![get_backend_config, set_window_theme, set_remote_ssh_backend])
        .on_window_event(|window, event| {
            if let tauri::WindowEvent::Destroyed = event {
                if let Some(state) = window.try_state::<BackendState>() {
                    if let Ok(mut guard) = state.sidecar.lock() {
                        if let Some(mut proc_h) = guard.take() {
                            let _ = proc_h.kill();
                        }
                    }
                }
            }
        })
        .run(tauri::generate_context!())
        .expect("error running Plantmatics Studio");
}
