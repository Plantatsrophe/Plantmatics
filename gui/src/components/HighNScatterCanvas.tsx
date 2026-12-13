import { useEffect, useMemo, useRef } from "react";

export interface ScatterPointItem {
  catalogNumber: string;
  x: number;
  y: number;
  color: string;
  dimmed: boolean;
  isType: boolean;
  isMisid: boolean;
  selected: boolean;
}

interface HighNScatterCanvasProps {
  points: ScatterPointItem[];
  width?: number;
  height?: number;
  onHover?: (catalogNumber: string) => void;
  onSelect?: (catalogNumber: string) => void;
}

export interface ScatterSpatialGrid {
  cell: number;
  grid: Map<string, ScatterPointItem[]>;
}

export function buildScatterSpatialGrid(points: ScatterPointItem[], cell = 14): ScatterSpatialGrid {
  const grid = new Map<string, ScatterPointItem[]>();
  for (const pt of points) {
    const key = `${Math.floor(pt.x / cell)}_${Math.floor(pt.y / cell)}`;
    const bucket = grid.get(key);
    if (bucket) bucket.push(pt);
    else grid.set(key, [pt]);
  }
  return { cell, grid };
}

export function pickFromScatterGrid(sg: ScatterSpatialGrid, vx: number, vy: number, maxDist = 10): string {
  const gx = Math.floor(vx / sg.cell);
  const gy = Math.floor(vy / sg.cell);
  let bestCat = "";
  let bestD2 = maxDist * maxDist;
  for (let dx = -1; dx <= 1; dx += 1) {
    for (let dy = -1; dy <= 1; dy += 1) {
      const bucket = sg.grid.get(`${gx + dx}_${gy + dy}`);
      if (!bucket) continue;
      for (const pt of bucket) {
        const d2 = (pt.x - vx) ** 2 + (pt.y - vy) ** 2;
        if (d2 < bestD2) {
          bestD2 = d2;
          bestCat = pt.catalogNumber;
        }
      }
    }
  }
  return bestCat;
}

/** HiDPI HTML5 Canvas scatter layer with O(1) spatial-hash picking for > 400 voucher cohorts. */
export function HighNScatterCanvas(props: HighNScatterCanvasProps) {
  const w = props.width ?? 400;
  const h = props.height ?? 245;
  const canvasRef = useRef<HTMLCanvasElement | null>(null);

  const spatialGrid = useMemo(() => buildScatterSpatialGrid(props.points, 14), [props.points]);

  useEffect(() => {
    const canvas = canvasRef.current;
    if (!canvas) return;
    const ctx = canvas.getContext("2d");
    if (!ctx) return;
    const dpr = Math.min(2, window.devicePixelRatio || 1);
    if (canvas.width !== w * dpr || canvas.height !== h * dpr) {
      canvas.width = w * dpr;
      canvas.height = h * dpr;
    }
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, w, h);

    for (const pt of props.points) {
      ctx.save();
      ctx.globalAlpha = pt.dimmed ? 0.18 : 0.92;
      if (pt.selected) {
        ctx.beginPath();
        ctx.arc(pt.x, pt.y, 9.5, 0, Math.PI * 2);
        ctx.strokeStyle = "#ffffff";
        ctx.lineWidth = 2;
        ctx.stroke();
      }
      if (pt.isType) {
        ctx.beginPath();
        ctx.arc(pt.x, pt.y, 7.2, 0, Math.PI * 2);
        ctx.strokeStyle = "#D8A95B";
        ctx.lineWidth = 1.7;
        ctx.stroke();
      }
      ctx.beginPath();
      ctx.arc(pt.x, pt.y, pt.selected ? 5.2 : 3.6, 0, Math.PI * 2);
      if (pt.isMisid) {
        ctx.fillStyle = "#D55E00";
        ctx.fill();
      }
      ctx.strokeStyle = pt.color;
      ctx.lineWidth = 1.6;
      ctx.stroke();
      ctx.restore();
    }
  }, [props.points, w, h]);

  function pickAt(clientX: number, clientY: number): string {
    const canvas = canvasRef.current;
    if (!canvas) return "";
    const rect = canvas.getBoundingClientRect();
    const vx = ((clientX - rect.left) / Math.max(1, rect.width)) * w;
    const vy = ((clientY - rect.top) / Math.max(1, rect.height)) * h;
    return pickFromScatterGrid(spatialGrid, vx, vy, 10);
  }

  return (
    <canvas
      ref={canvasRef}
      data-testid="high-n-scatter-canvas"
      style={{ position: "absolute", inset: 0, width: "100%", height: "100%", pointerEvents: "none" }}
      onMouseMove={(e) => props.onHover?.(pickAt(e.clientX, e.clientY))}
      onClick={(e) => {
        const hit = pickAt(e.clientX, e.clientY);
        if (hit) props.onSelect?.(hit);
      }}
    />
  );
}
