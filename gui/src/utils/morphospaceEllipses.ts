import type { SandboxVoucher } from "../types/plantmatics";

export interface TaxonEllipse {
  tx: string;
  cx: number;
  cy: number;
  rx: number;
  ry: number;
  angleDeg: number;
  color: string;
}

export function hasRealOrdination(vouchers: SandboxVoucher[]): boolean {
  const finite = vouchers.filter((v) => Number.isFinite(v.PC1) && Number.isFinite(v.PC2));
  if (finite.length < 3) return false;
  const xs = finite.map((v) => v.PC1);
  const ys = finite.map((v) => v.PC2);
  const spanX = Math.max(...xs) - Math.min(...xs);
  const spanY = Math.max(...ys) - Math.min(...ys);
  return spanX > 1e-4 || spanY > 1e-4;
}

export function computeTaxonCovarianceEllipses(
  taxa: string[],
  vouchers: SandboxVoucher[],
  sx: (pc1: number) => number,
  sy: (pc2: number) => number,
  colorOf: (tx: string) => string,
): TaxonEllipse[] {
  // Chi-square(df=2, p=0.85) = 3.7942 -> 85% bivariate normal confidence ellipse
  const chi2Scale = Math.sqrt(3.7942);
  const out: TaxonEllipse[] = [];

  for (const tx of taxa) {
    const pts = vouchers
      .filter(
        (v) =>
          v.species_standardized === tx &&
          v.triage_status !== "Likely_Misidentification" &&
          v.triage_status !== "Suspected_Misidentification" &&
          Number.isFinite(v.PC1) &&
          Number.isFinite(v.PC2),
      )
      .map((v) => ({ x: sx(v.PC1), y: sy(v.PC2) }));
    if (pts.length < 3) continue;

    const n = pts.length;
    const cx = pts.reduce((a, p) => a + p.x, 0) / n;
    const cy = pts.reduce((a, p) => a + p.y, 0) / n;
    let sxx = 0;
    let syy = 0;
    let sxy = 0;
    for (const p of pts) {
      const dx = p.x - cx;
      const dy = p.y - cy;
      sxx += dx * dx;
      syy += dy * dy;
      sxy += dx * dy;
    }
    const denom = Math.max(1, n - 1);
    sxx /= denom;
    syy /= denom;
    sxy /= denom;

    const trace = sxx + syy;
    const det = sxx * syy - sxy * sxy;
    const disc = Math.sqrt(Math.max(0, (trace * trace) / 4 - det));
    const l1 = Math.max(1e-4, trace / 2 + disc);
    const l2 = Math.max(1e-4, trace / 2 - disc);
    const rx = Math.max(4, Math.min(130, chi2Scale * Math.sqrt(l1)));
    const ry = Math.max(4, Math.min(95, chi2Scale * Math.sqrt(l2)));
    const angleRad = Math.abs(sxy) < 1e-9 && sxx >= syy ? 0 : 0.5 * Math.atan2(2 * sxy, sxx - syy);
    const angleDeg = (angleRad * 180) / Math.PI;
    out.push({ tx, cx, cy, rx, ry, angleDeg, color: colorOf(tx) });
  }
  return out;
}
