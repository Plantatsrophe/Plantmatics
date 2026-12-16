use serde::Serialize;
use std::process::Child;
use std::sync::{Arc, Mutex};
use tauri::{Emitter, State};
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
    let _ver = update.version.clone();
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

    stop_sidecar(&state.sidecar);
    app.restart();
    #[allow(unreachable_code)]
    Ok(format!("INSTALLED:{_ver}"))
}

pub fn stop_sidecar(sidecar: &Arc<Mutex<Option<Child>>>) {
    if let Ok(mut guard) = sidecar.lock() {
        if let Some(mut proc_h) = guard.take() {
            let _ = proc_h.kill();
            let _ = proc_h.wait();
        }
    }
}
