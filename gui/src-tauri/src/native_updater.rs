use serde::Serialize;
use std::io::Write;
use std::net::TcpStream;
use std::process::Child;
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};
use tauri::{Emitter, Manager, State};
use tauri_plugin_updater::UpdaterExt;

use crate::BackendState;

const TAURI_BETA_FEED_URL: &str =
    "https://raw.githubusercontent.com/Plantatsrophe/Plantmatics/updater-feeds/tauri-latest-beta.json";

#[derive(Debug, Clone, Default, Serialize)]
pub struct NativeUpdateProgress {
    pub active: bool,
    pub downloaded: u64,
    pub total: u64,
}

struct InFlightGuard(Arc<Mutex<NativeUpdateProgress>>);

impl Drop for InFlightGuard {
    fn drop(&mut self) {
        if let Ok(mut g) = self.0.lock() {
            g.active = false;
        }
    }
}

pub fn detect_package_format() -> &'static str {
    #[cfg(target_os = "linux")]
    {
        if std::env::var_os("APPIMAGE").is_some() {
            "appimage"
        } else {
            "deb_rpm"
        }
    }
    #[cfg(target_os = "macos")]
    {
        "macos_app"
    }
    #[cfg(target_os = "windows")]
    {
        "windows_installer"
    }
    #[cfg(not(any(target_os = "linux", target_os = "macos", target_os = "windows")))]
    {
        "desktop"
    }
}

pub fn port_is_listening(port: u16) -> bool {
    TcpStream::connect_timeout(&([127, 0, 0, 1], port).into(), Duration::from_millis(120)).is_ok()
}

pub fn has_valid_updater_pubkey(app: &tauri::App) -> bool {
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

#[tauri::command]
pub fn get_native_update_progress(state: State<'_, BackendState>) -> NativeUpdateProgress {
    state
        .native_update_progress
        .lock()
        .map(|g| g.clone())
        .unwrap_or_default()
}

#[tauri::command]
pub async fn check_and_install_native_update(
    app: tauri::AppHandle,
    state: State<'_, BackendState>,
    channel: Option<String>,
) -> Result<String, String> {
    // On Linux, tauri-plugin-updater can only self-replace an AppImage ($APPIMAGE set).
    // .deb / .rpm installs must immediately fall back to the fast 12 MB UI+Backend tarball
    // instead of wasting ~1 GB downloading an un-installable AppImage into RAM.
    #[cfg(target_os = "linux")]
    if std::env::var_os("APPIMAGE").is_none() {
        return Ok("FALLBACK_TARBALL".to_string());
    }

    let enabled = state
        .config
        .lock()
        .map(|g| g.native_updater_configured)
        .unwrap_or(false);
    if !enabled {
        return Ok("FALLBACK_TARBALL".to_string());
    }

    {
        let mut prog = state.native_update_progress.lock().map_err(|e| e.to_string())?;
        if prog.active {
            return Ok("IN_PROGRESS".to_string());
        }
        *prog = NativeUpdateProgress {
            active: true,
            downloaded: 0,
            total: 0,
        };
    }
    let _reset_guard = InFlightGuard(Arc::clone(&state.native_update_progress));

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
    let ver = update.version.clone();
    let app_for_dl = app.clone();
    let prog_arc = Arc::clone(&state.native_update_progress);
    let mut downloaded: u64 = 0;
    update
        .download_and_install(
            move |chunk_len, content_len| {
                downloaded = downloaded.saturating_add(chunk_len as u64);
                let tot = content_len.unwrap_or(0);
                if let Ok(mut g) = prog_arc.lock() {
                    g.downloaded = downloaded;
                    if tot > 0 {
                        g.total = tot;
                    }
                }
                let _ = app_for_dl.emit(
                    "native-update-progress",
                    serde_json::json!({ "downloaded": downloaded, "total": content_len }),
                );
            },
            || {},
        )
        .await
        .map_err(|e| e.to_string())?;

    let token = state.config.lock().ok().and_then(|g| g.api_token.clone());
    schedule_clean_restart(
        app,
        Arc::clone(&state.sidecar),
        Arc::clone(&state.active_work_guard),
        state.port,
        token,
    );
    Ok(format!("INSTALLED:{ver}"))
}

pub fn stop_sidecar(sidecar: &Arc<Mutex<Option<Child>>>) -> bool {
    if let Ok(mut guard) = sidecar.lock() {
        if let Some(mut proc_h) = guard.take() {
            let _ = proc_h.kill();
            let _ = proc_h.wait();
            return true;
        }
    }
    false
}

fn request_orphan_backend_shutdown(port: u16, api_token: Option<&str>) {
    if let Ok(mut stream) =
        TcpStream::connect_timeout(&([127, 0, 0, 1], port).into(), Duration::from_millis(250))
    {
        let _ = stream.set_write_timeout(Some(Duration::from_millis(250)));
        let auth_hdr = api_token
            .filter(|t| !t.trim().is_empty())
            .map(|t| format!("Authorization: Bearer {}\r\n", t.trim()))
            .unwrap_or_default();
        let req = format!(
            "POST /api/v2/updates/shutdown-for-restart HTTP/1.1\r\nHost: 127.0.0.1:{port}\r\n{auth_hdr}Content-Length: 0\r\nConnection: close\r\n\r\n"
        );
        let _ = stream.write_all(req.as_bytes());
        let _ = stream.flush();
    }
}

pub fn stop_sidecar_and_wait_port(
    sidecar: &Arc<Mutex<Option<Child>>>,
    active_work_guard: &Arc<Mutex<bool>>,
    port: u16,
    api_token: Option<&str>,
    timeout: Duration,
) -> bool {
    if let Ok(mut g) = active_work_guard.lock() {
        *g = false;
    }
    let killed_child = stop_sidecar(sidecar);
    if !killed_child && port_is_listening(port) {
        request_orphan_backend_shutdown(port, api_token);
    }
    let deadline = Instant::now() + timeout;
    while Instant::now() < deadline {
        if !port_is_listening(port) {
            return true;
        }
        std::thread::sleep(Duration::from_millis(50));
    }
    !port_is_listening(port)
}

pub fn schedule_clean_restart(
    app: tauri::AppHandle,
    sidecar: Arc<Mutex<Option<Child>>>,
    active_work_guard: Arc<Mutex<bool>>,
    port: u16,
    api_token: Option<String>,
) {
    if let Ok(mut g) = active_work_guard.lock() {
        *g = false;
    }
    std::thread::spawn(move || {
        // Give the IPC reply a short window to flush back to the WebView cleanly.
        std::thread::sleep(Duration::from_millis(120));
        let _ = stop_sidecar_and_wait_port(
            &sidecar,
            &active_work_guard,
            port,
            api_token.as_deref(),
            Duration::from_millis(3000),
        );
        app.request_restart();
        // Watchdog fallback in case the platform event loop delays RunEvent::Exit.
        std::thread::sleep(Duration::from_millis(1500));
        tauri::process::restart(&app.env());
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::net::TcpListener;

    #[test]
    fn test_stop_sidecar_clears_guard_and_verifies_port_free() {
        let listener = TcpListener::bind(("127.0.0.1", 0)).expect("bind ephemeral port");
        let port = listener.local_addr().unwrap().port();
        assert!(port_is_listening(port));
        drop(listener);

        let sidecar: Arc<Mutex<Option<Child>>> = Arc::new(Mutex::new(None));
        let guard = Arc::new(Mutex::new(true));
        let freed =
            stop_sidecar_and_wait_port(&sidecar, &guard, port, None, Duration::from_millis(500));
        assert!(freed);
        assert!(!*guard.lock().unwrap());
    }
}
