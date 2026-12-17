use serde::Serialize;
use tauri::Manager;

pub const MIN_WINDOW_WIDTH: f64 = 480.0;
pub const MIN_WINDOW_HEIGHT: f64 = 400.0;

#[derive(Debug, Clone, Serialize)]
pub struct WindowDisplayState {
    pub is_fullscreen: bool,
    pub is_maximized: bool,
}

fn relax_window_constraints(window: &tauri::WebviewWindow) {
    let _ = window.set_resizable(true);
    let _ = window.set_maximizable(true);
    let _ = window.set_minimizable(true);
    let _ = window.set_min_size(Some(tauri::LogicalSize::new(
        MIN_WINDOW_WIDTH,
        MIN_WINDOW_HEIGHT,
    )));
    let _ = window.set_max_size::<tauri::LogicalSize<f64>>(None);
}

pub fn configure_adaptive_window(app: &tauri::App) {
    let Some(win) = app.get_webview_window("main") else {
        return;
    };
    relax_window_constraints(&win);

    let monitor = win
        .current_monitor()
        .ok()
        .flatten()
        .or_else(|| win.primary_monitor().ok().flatten());
    if let Some(mon) = monitor {
        let scale = mon.scale_factor().max(1.0);
        let work = mon.work_area();
        let max_w = (work.size.width as f64 / scale - 24.0).max(MIN_WINDOW_WIDTH);
        let max_h = (work.size.height as f64 / scale - 48.0).max(MIN_WINDOW_HEIGHT);
        if let Ok(cur) = win.inner_size() {
            let cur_w = cur.width as f64 / scale;
            let cur_h = cur.height as f64 / scale;
            if cur_w > max_w || cur_h > max_h {
                let target_w = cur_w.min(max_w).max(MIN_WINDOW_WIDTH);
                let target_h = cur_h.min(max_h).max(MIN_WINDOW_HEIGHT);
                let _ = win.set_size(tauri::LogicalSize::new(target_w, target_h));
            }
        }
    }
}

#[tauri::command]
pub fn get_window_state(window: tauri::WebviewWindow) -> WindowDisplayState {
    WindowDisplayState {
        is_fullscreen: window.is_fullscreen().unwrap_or(false),
        is_maximized: window.is_maximized().unwrap_or(false),
    }
}

#[tauri::command]
pub fn set_window_theme(window: tauri::WebviewWindow, theme: String) -> Result<(), String> {
    let target = if theme == "light-archival" {
        Some(tauri::Theme::Light)
    } else {
        Some(tauri::Theme::Dark)
    };
    window.set_theme(target).map_err(|e| e.to_string())
}

#[tauri::command]
pub fn toggle_window_fullscreen(window: tauri::WebviewWindow) -> Result<bool, String> {
    let currently_fs = window.is_fullscreen().unwrap_or(false);
    if currently_fs {
        window.set_fullscreen(false).map_err(|e| e.to_string())?;
        return Ok(false);
    }

    // Ensure geometry hints never exceed a portrait monitor (e.g. 1080x1920)
    // before asking Mutter/Wayland, macOS, or Windows to fullscreen.
    relax_window_constraints(&window);

    if let Ok(Some(mon)) = window.current_monitor() {
        let pos = mon.position();
        let target = tauri::PhysicalPosition::new(pos.x as f64, pos.y as f64);
        if window.set_fullscreen_on_monitor(target).is_ok() {
            return Ok(true);
        }
    }
    window.set_fullscreen(true).map_err(|e| e.to_string())?;
    Ok(true)
}

#[tauri::command]
pub fn toggle_window_maximize(window: tauri::WebviewWindow) -> Result<bool, String> {
    if window.is_fullscreen().unwrap_or(false) {
        let _ = window.set_fullscreen(false);
    }
    relax_window_constraints(&window);

    if window.is_maximized().unwrap_or(false) {
        window.unmaximize().map_err(|e| e.to_string())?;
        Ok(false)
    } else {
        window.maximize().map_err(|e| e.to_string())?;
        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    use std::collections::HashSet;
    use std::fs;
    use std::path::PathBuf;

    fn manifest_dir() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
    }

    #[test]
    fn test_tauri_conf_supports_portrait_monitors() {
        let conf_str = fs::read_to_string(manifest_dir().join("tauri.conf.json")).unwrap();
        let conf: serde_json::Value = serde_json::from_str(&conf_str).unwrap();
        let win = &conf["app"]["windows"][0];
        let width = win["width"].as_u64().expect("window width");
        let min_w = win["minWidth"].as_u64().expect("window minWidth");
        let min_h = win["minHeight"].as_u64().expect("window minHeight");
        assert!(width <= 1080, "default width ({width}) must fit 1080px portrait monitor");
        assert!(min_w <= 500, "minWidth ({min_w}) must allow narrow portrait monitors");
        assert!(min_h <= 460, "minHeight ({min_h}) must allow compact viewports");
        assert_eq!(win["resizable"].as_bool(), Some(true));
        assert_eq!(win["maximizable"].as_bool(), Some(true));
    }

    #[test]
    fn test_remote_acl_grants_every_registered_command() {
        let build_rs = fs::read_to_string(manifest_dir().join("build.rs")).unwrap();
        let cap_str =
            fs::read_to_string(manifest_dir().join("capabilities").join("default.json")).unwrap();
        let cap: serde_json::Value = serde_json::from_str(&cap_str).unwrap();
        let lib_rs = fs::read_to_string(manifest_dir().join("src").join("lib.rs")).unwrap();

        assert_eq!(cap["local"].as_bool(), Some(true));
        let remote_urls: Vec<&str> = cap["remote"]["urls"]
            .as_array()
            .expect("remote.urls")
            .iter()
            .filter_map(|v| v.as_str())
            .collect();
        assert!(
            remote_urls.contains(&"http://127.0.0.1:*/*"),
            "override_app loopback origin must be allowed in capabilities/default.json"
        );

        let perms: HashSet<&str> = cap["permissions"]
            .as_array()
            .expect("permissions")
            .iter()
            .filter_map(|v| v.as_str())
            .collect();

        // Extract every command listed in lib.rs tauri::generate_handler![...]
        let start = lib_rs
            .find("tauri::generate_handler![")
            .expect("generate_handler! macro");
        let after = &lib_rs[start + "tauri::generate_handler![".len()..];
        let end = after.find(']').expect("closing bracket of generate_handler!");
        let handler_cmds: Vec<String> = after[..end]
            .split(',')
            .map(|s| s.trim().trim_start_matches("window_controls::").to_string())
            .filter(|s| !s.is_empty())
            .collect();
        assert!(!handler_cmds.is_empty());

        for cmd in &handler_cmds {
            let quoted = format!("\"{cmd}\"");
            assert!(
                build_rs.contains(&quoted),
                "command `{cmd}` missing from build.rs AppManifest::commands"
            );
            let allow_id = format!("allow-{}", cmd.replace('_', "-"));
            assert!(
                perms.contains(allow_id.as_str()),
                "permission `{allow_id}` missing from capabilities/default.json"
            );
        }

        // Verify the compiled Tauri RuntimeAuthority actually allows EVERY command on
        // both local (tauri://localhost) and override_app loopback (http://127.0.0.1:8765/)
        // origins, while rejecting arbitrary external origins.
        let mut ctx: tauri::Context<tauri::Wry> = tauri::generate_context!();
        let authority = ctx.runtime_authority_mut();
        let loopback_root = tauri::ipc::Origin::Remote {
            url: "http://127.0.0.1:8765/".parse().unwrap(),
        };
        let loopback_sub = tauri::ipc::Origin::Remote {
            url: "http://127.0.0.1:9123/index.html".parse().unwrap(),
        };
        let untrusted = tauri::ipc::Origin::Remote {
            url: "https://evil.example.com/".parse().unwrap(),
        };
        for cmd in &handler_cmds {
            assert!(
                authority
                    .resolve_access(cmd, "main", "main", &tauri::ipc::Origin::Local)
                    .is_some(),
                "RuntimeAuthority denied `{cmd}` on Origin::Local"
            );
            assert!(
                authority
                    .resolve_access(cmd, "main", "main", &loopback_root)
                    .is_some(),
                "RuntimeAuthority denied `{cmd}` on http://127.0.0.1:8765/"
            );
            assert!(
                authority
                    .resolve_access(cmd, "main", "main", &loopback_sub)
                    .is_some(),
                "RuntimeAuthority denied `{cmd}` on http://127.0.0.1:9123/index.html"
            );
            assert!(
                authority
                    .resolve_access(cmd, "main", "main", &untrusted)
                    .is_none(),
                "RuntimeAuthority must deny `{cmd}` on untrusted remote origin"
            );
        }
    }
}
