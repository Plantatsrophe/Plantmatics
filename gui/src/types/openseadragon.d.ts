declare module "openseadragon" {
  interface OSDViewerOptions {
    element: HTMLElement;
    tileSources?: unknown;
    prefixUrl?: string;
    showNavigationControl?: boolean;
    gestureSettingsMouse?: Record<string, unknown>;
    minZoomImageRatio?: number;
    maxZoomPixelRatio?: number;
  }
  interface OSDViewer {
    open(tileSource: unknown): void;
    destroy(): void;
    viewport: {
      zoomBy(factor: number): void;
      goHome(): void;
      getZoom(): number;
    };
  }
  function OpenSeadragon(options: OSDViewerOptions): OSDViewer;
  export default OpenSeadragon;
}
