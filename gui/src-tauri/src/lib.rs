use serde::{Deserialize, Serialize};
use std::process::{Child, Command};
use std::sync::Mutex;
use tauri::{Manager, State};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BackendConfig {
    pub base_url: String,
    pub mode: String,
    pub api_token: Option<String>,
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
    let updated = BackendConfig {
        base_url: base_url.trim_end_matches('/').to_string(),
        mode: "remote_ssh_hpc".to_string(),
        api_token,
    };
    *state.config.lock().map_err(|e| e.to_string())? = updated.clone();
    Ok(updated)
}

fn try_spawn_local_backend(port: u16) -> Option<Child> {
    let py = std::env::var("PLANTMATICS_PYTHON").unwrap_or_else(|_| "python3".to_string());
    let script = std::env::var("PLANTMATICS_MAIN_PY").unwrap_or_else(|_| "../main.py".to_string());
    Command::new(py)
        .args(["-u", &script, "serve-gui", "--host", "127.0.0.1", "--port", &port.to_string()])
        .spawn()
        .ok()
}

#[cfg_attr(mobile, tauri::mobile_entry_point)]
pub fn run() {
    let port: u16 = std::env::var("PLANTMATICS_GUI_PORT")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(8765);
    let autostart = std::env::var("PLANTMATICS_NO_AUTOSTART").is_err();
    let child = if autostart { try_spawn_local_backend(port) } else { None };
    let initial = BackendConfig {
        base_url: format!("http://127.0.0.1:{}", port),
        mode: "local_desktop".to_string(),
        api_token: std::env::var("PLANTMATICS_API_TOKEN").ok(),
    };

    tauri::Builder::default()
        .plugin(tauri_plugin_dialog::init())
        .plugin(tauri_plugin_shell::init())
        .manage(BackendState {
            config: Mutex::new(initial),
            sidecar: Mutex::new(child),
        })
        .invoke_handler(tauri::generate_handler![get_backend_config, set_remote_ssh_backend])
        .on_window_event(|window, event| {
            if let tauri::WindowEvent::Destroyed = event {
                let state = window.state::<BackendState>();
                if let Ok(mut guard) = state.sidecar.lock() {
                    if let Some(mut proc_h) = guard.take() {
                        let _ = proc_h.kill();
                    }
                }
            }
        })
        .run(tauri::generate_context!())
        .expect("error running Plantmatics 2.0 Studio");
}
