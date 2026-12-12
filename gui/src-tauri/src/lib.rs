use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};
use std::process::{Child, Command};
use std::sync::Mutex;
use tauri::{Manager, State};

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
    sidecar: Mutex<Option<Child>>,
}

#[tauri::command]
fn get_backend_config(state: State<'_, BackendState>) -> BackendConfig {
    state.config.lock().expect("backend config mutex").clone()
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
            let py = std::env::var("PLANTMATICS_PYTHON").unwrap_or_else(|_| "python3".to_string());
            let script = std::env::var("PLANTMATICS_MAIN_PY").unwrap_or_else(|_| "../main.py".to_string());
            return (py, script, opt_offline, false);
        }
    }
    let py = std::env::var("PLANTMATICS_PYTHON").unwrap_or_else(|_| "python3".to_string());
    let script = std::env::var("PLANTMATICS_MAIN_PY").unwrap_or_else(|_| "../main.py".to_string());
    let env_offline = std::env::var("PLANTMATICS_OFFLINE_BUNDLE_DIR").ok().map(PathBuf::from);
    (py, script, env_offline, false)
}

fn try_spawn_local_backend(
    port: u16,
    py_exe: &str,
    main_script: &str,
    offline_dir: Option<&Path>,
    app_flavor: &str,
) -> Option<Child> {
    let mut cmd = Command::new(py_exe);
    cmd.args(["-u", main_script, "serve-gui", "--host", "127.0.0.1", "--port", &port.to_string()]);
    cmd.env("PLANTMATICS_APP_FLAVOR", app_flavor);
    if let Some(off) = offline_dir {
        cmd.env("PLANTMATICS_OFFLINE_BUNDLE_DIR", off);
    }
    cmd.spawn().ok()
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
        .plugin(tauri_plugin_updater::Builder::new().build())
        .setup(move |app| {
            let res_dir = app.path().resource_dir().ok();
            let (py_exe, main_script, offline_dir, embedded) = resolve_embedded_paths(res_dir.as_deref());
            let flavor = if offline_dir.is_some() { "offline" } else { "core" }.to_string();
            let child = if autostart {
                try_spawn_local_backend(port, &py_exe, &main_script, offline_dir.as_deref(), &flavor)
            } else {
                None
            };
            let initial = BackendConfig {
                base_url: format!("http://127.0.0.1:{}", port),
                mode: "local_desktop".to_string(),
                api_token: std::env::var("PLANTMATICS_API_TOKEN").ok(),
                app_flavor: flavor,
                embedded_runtime: embedded,
            };
            app.manage(BackendState {
                config: Mutex::new(initial),
                sidecar: Mutex::new(child),
            });
            Ok(())
        })
        .invoke_handler(tauri::generate_handler![get_backend_config, set_remote_ssh_backend])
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
        .expect("error running Plantmatics 2.0 Studio");
}
