export interface NativeShellUpdateStatus {
  state: "idle" | "downloading" | "verifying" | "installing" | "relaunching" | "installed" | "cancelled" | "error";
  target_version: string;
  asset_name: string;
  pct: number;
  downloaded_mb: number;
  total_mb: number;
  sha256_verified: boolean;
  message: string;
  error_message: string;
}

export interface AppUpdateStatus {
  current_version: string;
  shell_version?: string;
  min_shell_version?: string;
  package_format?: string;
  shell_outdated?: boolean;
  shell_update_required?: boolean;
  native_shell_supported?: boolean;
  native_shell_update?: NativeShellUpdateStatus;
  native_release_url?: string;
  latest_version: string;
  platform: string;
  app_flavor: "core" | "offline";
  airgapped_mode: boolean;
  state: "idle" | "checking" | "up_to_date" | "update_available" | "downloading" | "verifying" | "ready_to_restart" | "error" | "airgapped";
  update_available: boolean;
  channel: "stable" | "beta";
  auto_check: boolean;
  auto_download: boolean;
  feed_url: string;
  effective_feed_url: string;
  skipped_version: string;
  last_checked_utc: string;
  release_notes: string;
  pub_date: string;
  download_url: string;
  expected_sha256: string;
  download_pct: number;
  downloaded_mb: number;
  total_mb: number;
  speed_mbps: number;
  sha256_verified: boolean;
  staged_installer_path: string;
  pending_restart: boolean;
  error_message: string;
}
