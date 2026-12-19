import { lazy, type ComponentType } from "react";

const CHUNK_RELOAD_KEY = "pm_chunk_reload_at";
const RELOAD_COOLDOWN_MS = 15_000;

export function buildCacheBustedUrl(): string {
  const url = new URL(window.location.href);
  url.searchParams.set("r", String(Date.now()));
  return url.toString();
}

export function isChunkLoadError(err: unknown): boolean {
  const msg = String(err instanceof Error ? `${err.name}: ${err.message}` : err || "").toLowerCase();
  return (
    msg.includes("dynamically imported module") ||
    msg.includes("importing a module script failed") ||
    msg.includes("loading chunk") ||
    msg.includes("chunkloaderror") ||
    msg.includes("failed to fetch") ||
    msg.includes("unable to preload css")
  );
}

export function triggerChunkReloadOnce(): boolean {
  try {
    const prev = Number(window.sessionStorage.getItem(CHUNK_RELOAD_KEY) || "0");
    const now = Date.now();
    if (Number.isFinite(prev) && now - prev < RELOAD_COOLDOWN_MS) {
      return false;
    }
    window.sessionStorage.setItem(CHUNK_RELOAD_KEY, String(now));
    window.location.replace(buildCacheBustedUrl());
    return true;
  } catch {
    return false;
  }
}

export function installVitePreloadErrorRecovery(): void {
  window.addEventListener("vite:preloadError", (event) => {
    event.preventDefault();
    triggerChunkReloadOnce();
  });
}

export function lazyWithChunkRetry<T extends ComponentType<any>>(
  factory: () => Promise<{ default: T }>,
) {
  return lazy(async () => {
    try {
      return await factory();
    } catch (err) {
      if (isChunkLoadError(err) && triggerChunkReloadOnce()) {
        return await new Promise<{ default: T }>(() => {});
      }
      throw err;
    }
  });
}
