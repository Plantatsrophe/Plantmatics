/** Native Tauri file/folder dialog, window control, and desktop lifecycle wrappers. */

import { studioRuntimeApi } from "../api/studioRuntimeApi";

interface TauriDialogFilter {
  name: string;
  extensions: string[];
}

interface NativeDialogOptions {
  title?: string;
  directory?: boolean;
  multiple?: boolean;
  filters?: TauriDialogFilter[];
}

type TauriInvokeFn = (cmd: string, args?: Record<string, unknown>) => Promise<unknown>;

function getTauriInvoke(): TauriInvokeFn | null {
  if (typeof window === "undefined") return null;
  const w = window as unknown as { __TAURI_INTERNALS__?: { invoke?: TauriInvokeFn } };
  return typeof w.__TAURI_INTERNALS__?.invoke === "function" ? w.__TAURI_INTERNALS__.invoke : null;
}

export function isTauriDesktop(): boolean {
  return getTauriInvoke() !== null;
}

export async function openNativePathDialog(options: NativeDialogOptions): Promise<string[]> {
  const invoke = getTauriInvoke();
  if (!invoke) return [];
  try {
    const res = await invoke("plugin:dialog|open", {
      options: {
        title: options.title,
        directory: Boolean(options.directory),
        multiple: Boolean(options.multiple),
        filters: options.filters,
      },
    });
    if (!res) return [];
    return Array.isArray(res) ? res.map(String).filter(Boolean) : [String(res)];
  } catch {
    return [];
  }
}

export async function saveNativeFileDialog(options: {
  title?: string;
  defaultPath?: string;
  filters?: TauriDialogFilter[];
}): Promise<string | null> {
  const invoke = getTauriInvoke();
  if (!invoke) return null;
  try {
    const res = await invoke("plugin:dialog|save", {
      options: {
        title: options.title,
        defaultPath: options.defaultPath,
        filters: options.filters,
      },
    });
    return res ? String(res) : null;
  } catch {
    return null;
  }
}

export async function streamBrowserFilesToPaths(
  fileList: FileList | File[] | null,
  bucket: "scans" | "morph" | "ecology" | "genomics" | "byo" | "rocrate" | "pmproj",
  studyId?: string,
): Promise<string[]> {
  const files = fileList ? Array.from(fileList) : [];
  if (files.length === 0) return [];
  const res = await studioRuntimeApi.uploadStreamFiles(files, bucket, studyId);
  return res.paths || [];
}

export function syncTauriActiveWorkGuard(active: boolean): void {
  const invoke = getTauriInvoke();
  if (!invoke) return;
  void invoke("set_active_work_guard", { active }).catch(() => undefined);
}

export async function openExternalUrl(url: string): Promise<void> {
  if (!url) return;
  const invoke = getTauriInvoke();
  if (invoke) {
    try {
      await invoke("plugin:shell|open", { path: url });
      return;
    } catch {
      // fall back to window.open below
    }
  }
  window.open(url, "_blank", "noopener,noreferrer");
}

export async function getDesktopWindowState(): Promise<{ is_fullscreen: boolean; is_maximized: boolean }> {
  const invoke = getTauriInvoke();
  if (invoke) {
    try {
      const res = (await invoke("get_window_state")) as { is_fullscreen?: boolean; is_maximized?: boolean } | null;
      return {
        is_fullscreen: Boolean(res?.is_fullscreen),
        is_maximized: Boolean(res?.is_maximized),
      };
    } catch {
      // fall back to browser state
    }
  }
  return {
    is_fullscreen: typeof document !== "undefined" && Boolean(document.fullscreenElement),
    is_maximized: false,
  };
}

export async function toggleDesktopFullscreen(): Promise<boolean> {
  const invoke = getTauriInvoke();
  if (invoke) {
    try {
      const next = await invoke("toggle_window_fullscreen");
      return Boolean(next);
    } catch {
      // Fall back to DOM fullscreen API if running inside an older shell binary
    }
  }
  if (typeof document === "undefined") return false;
  if (document.fullscreenElement) {
    await document.exitFullscreen?.().catch(() => undefined);
    return false;
  }
  await document.documentElement.requestFullscreen?.().catch(() => undefined);
  return Boolean(document.fullscreenElement);
}

export async function restartDesktopApp(): Promise<void> {
  const invoke = getTauriInvoke();
  if (!invoke) {
    throw new Error("NOT_TAURI_DESKTOP");
  }
  await invoke("restart_application");
}
