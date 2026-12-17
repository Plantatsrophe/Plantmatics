fn main() {
    let app_manifest = tauri_build::AppManifest::new().commands(&[
        "get_backend_config",
        "set_window_theme",
        "get_window_state",
        "toggle_window_fullscreen",
        "toggle_window_maximize",
        "set_remote_ssh_backend",
        "set_active_work_guard",
        "restart_application",
        "get_native_update_progress",
        "check_and_install_native_update",
    ]);
    let attributes = tauri_build::Attributes::new().app_manifest(app_manifest);
    tauri_build::try_build(attributes).expect("failed to run tauri-build");
}
