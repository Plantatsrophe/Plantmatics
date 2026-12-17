import { zoneColor, type OrganRegion } from "./LightboxOverlays";

interface LightboxOrganMasksSvgProps {
  organs: OrganRegion[];
  activeBauplanId?: string;
  selectedOrganId: string;
  pointerEventsNone: boolean;
  onSelectOrgan: (organId: string) => void;
}

export function LightboxOrganMasksSvg({
  organs,
  activeBauplanId,
  selectedOrganId,
  pointerEventsNone,
  onSelectOrgan,
}: LightboxOrganMasksSvgProps) {
  return (
    <svg
      viewBox="0 0 100 100"
      preserveAspectRatio="none"
      data-testid="lightbox-real-organ-masks-svg"
      style={{
        position: "absolute",
        inset: 0,
        width: "100%",
        height: "100%",
        pointerEvents: pointerEventsNone ? "none" : "auto",
      }}
    >
      {organs.map((org) => {
        const col = zoneColor(org.zone, activeBauplanId);
        const strokeCol = org.excluded ? "#D55E00" : col;
        const fillCol = org.excluded ? "rgba(213,94,0,0.14)" : `${col}26`;
        const isSel = selectedOrganId === org.id;
        const polyPts =
          org.polygon_pct && org.polygon_pct.length >= 3
            ? org.polygon_pct.map(([px, py]) => `${px},${py}`).join(" ")
            : "";
        return (
          <g
            key={org.id}
            data-testid={`organ-mask-${org.id}`}
            style={{ cursor: "pointer" }}
            onClick={(ev) => {
              ev.stopPropagation();
              onSelectOrgan(org.id);
            }}
          >
            {polyPts ? (
              <polygon
                points={polyPts}
                fill={fillCol}
                stroke={strokeCol}
                strokeWidth={isSel ? "0.95" : "0.6"}
                strokeLinejoin="round"
                strokeDasharray={org.excluded ? "2 1.4" : undefined}
              />
            ) : (
              <rect
                x={org.x}
                y={org.y}
                width={org.w}
                height={org.h}
                rx="1.2"
                fill={fillCol}
                stroke={strokeCol}
                strokeWidth={isSel ? "0.95" : "0.6"}
                strokeDasharray={org.excluded ? "2 1.4" : "2.2 1.1"}
              />
            )}
            <title>{`${org.label} (${org.zone})`}</title>
          </g>
        );
      })}
    </svg>
  );
}
