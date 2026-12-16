/** Native Tauri file/folder dialog wrapper with streamed multipart fallback (zero WebView base64 OOM). */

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

export function isTauriDesktop(): boolean {
  if (typeof window === "undefined") return false;
  const w = window as unknown as { __TAURI_INTERNALS__?: { invoke?: unknown } };
  return typeof w.__TAURI_INTERNALS__?.invoke === "function";
}

export async function openNativePathDialog(options: NativeDialogOptions): Promise<string[]> {
  if (!isTauriDesktop()) return [];
  const w = window as unknown as {
    __TAURI_INTERNALS__?: {
      invoke?: (cmd: string, args?: Record<string, unknown>) => Promise<string | string[] | null>;
    };
  };
  try {
    const res = await w.__TAURI_INTERNALS__?.invoke?.("plugin:dialog|open", {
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

export async function streamBrowserFilesToPaths(
  fileList: FileList | File[] | null,
  bucket: "scans" | "morph" | "ecology" | "genomics" | "byo" | "rocrate",
  studyId?: string,
): Promise<string[]> {
  const files = fileList ? Array.from(fileList) : [];
  if (files.length === 0) return [];
  const res = await studioRuntimeApi.uploadStreamFiles(files, bucket, studyId);
  return res.paths || [];
}

export function syncTauriActiveWorkGuard(active: boolean): void {
  if (!isTauriDesktop()) return;
  const w = window as unknown as {
    __TAURI_INTERNALS__?: { invoke?: (cmd: string, args?: Record<string, unknown>) => Promise<unknown> };
  };
  void w.__TAURI_INTERNALS__?.invoke?.("set_active_work_guard", { active }).catch(() => undefined);
}
