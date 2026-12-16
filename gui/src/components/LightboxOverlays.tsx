import { EyeOff, Maximize2, RotateCcw, Tag, X } from "lucide-react";
import type { MicroOrganImage } from "../types/plantmatics";
import { resolveMediaUrl } from "../utils/mediaUrl";

export interface OrganRegion {
  id: string;
  label: string;
  zone: string;
  x: number;
  y: number;
  w: number;
  h: number;
  excluded?: boolean;
}

export interface OrganZoneSpec {
  id: string;
  label: string;
  color: string;
}

export interface BauplanOrganConfig {
  bauplanId: string;
  zones: OrganZoneSpec[];
  defaultRegions: OrganRegion[];
  defaultLandmarks: string[];
}

export const DEFAULT_ORGAN_REGIONS: OrganRegion[] = [
  { id: "org_basal_1", label: "Basal Leaf #1", zone: "basal", x: 26, y: 54, w: 22, h: 24 },
  { id: "org_cauline_2", label: "Cauline Leaf #2", zone: "cauline", x: 46, y: 34, w: 20, h: 19 },
  { id: "org_repro_3", label: "Reproductive Organ #3", zone: "reproductive", x: 41, y: 14, w: 22, h: 16 },
];

const _Z = (id: string, label: string, color: string): OrganZoneSpec => ({ id, label, color });

export const BAUPLAN_ORGAN_CONFIGS: Record<string, BauplanOrganConfig> = {
  herb_rosette_cauline: {
    bauplanId: "herb_rosette_cauline",
    zones: [_Z("basal", "basal", "#009E73"), _Z("cauline", "cauline", "#56B4E9"), _Z("reproductive", "reproductive", "#E69F00")],
    defaultRegions: DEFAULT_ORGAN_REGIONS,
    defaultLandmarks: ["Laminal Apex", "Laminal Base", "Left Max Width", "Right Max Width", "Petiole Base"],
  },
  herb_cauline_only: {
    bauplanId: "herb_cauline_only",
    zones: [_Z("lower_cauline", "Lower Cauline", "#009E73"), _Z("upper_cauline", "Upper Cauline", "#56B4E9"), _Z("inflorescence", "Inflorescence", "#E69F00")],
    defaultRegions: [
      { id: "org_lower_1", label: "Lower Cauline #1", zone: "lower_cauline", x: 26, y: 54, w: 22, h: 24 },
      { id: "org_upper_2", label: "Upper Cauline #2", zone: "upper_cauline", x: 46, y: 34, w: 20, h: 19 },
      { id: "org_inflor_3", label: "Inflorescence #3", zone: "inflorescence", x: 41, y: 14, w: 22, h: 16 },
    ],
    defaultLandmarks: ["Leaf Apex", "Leaf Base", "Node Insertion", "Left Margin", "Right Margin"],
  },
  woody_simple_branch: {
    bauplanId: "woody_simple_branch",
    zones: [_Z("sun_leaf", "Sun Leaf", "#009E73"), _Z("twig", "Woody Twig", "#56B4E9"), _Z("fruit_cupule", "Fruit / Cupule", "#E69F00")],
    defaultRegions: [
      { id: "org_sunleaf_1", label: "Sun Leaf #1", zone: "sun_leaf", x: 24, y: 46, w: 24, h: 24 },
      { id: "org_twig_2", label: "Twig Segment #2", zone: "twig", x: 48, y: 32, w: 18, h: 24 },
      { id: "org_cupule_3", label: "Fruit / Cupule #3", zone: "fruit_cupule", x: 38, y: 15, w: 20, h: 16 },
    ],
    defaultLandmarks: ["Apex Tip", "Base Junction", "Left Lobe/Margin", "Right Lobe/Margin", "Petiole Abscission"],
  },
  compound_leaf_eudicot: {
    bauplanId: "compound_leaf_eudicot",
    zones: [_Z("terminal_leaflet", "Terminal Leaflet", "#009E73"), _Z("lateral_leaflet", "Lateral Leaflet", "#56B4E9"), _Z("rachis_stipule", "Rachis / Stipule", "#E69F00")],
    defaultRegions: [
      { id: "org_term_1", label: "Terminal Leaflet #1", zone: "terminal_leaflet", x: 36, y: 18, w: 22, h: 22 },
      { id: "org_lat_2", label: "Lateral Leaflet #2", zone: "lateral_leaflet", x: 24, y: 46, w: 22, h: 20 },
      { id: "org_rachis_3", label: "Rachis / Stipule #3", zone: "rachis_stipule", x: 46, y: 56, w: 18, h: 20 },
    ],
    defaultLandmarks: ["Terminal Apex", "Terminal Base", "Proximal Pinna Insertion", "Distal Pinna Insertion"],
  },
  graminoid_cyperoid_culm: {
    bauplanId: "graminoid_cyperoid_culm",
    zones: [_Z("culm", "Culm", "#009E73"), _Z("sheath", "Leaf Sheath", "#56B4E9"), _Z("spikelet", "Spikelet / Perigynium", "#E69F00")],
    defaultRegions: [
      { id: "org_culm_1", label: "Culm Internode #1", zone: "culm", x: 36, y: 48, w: 16, h: 28 },
      { id: "org_sheath_2", label: "Ligule / Sheath #2", zone: "sheath", x: 28, y: 36, w: 20, h: 18 },
      { id: "org_spike_3", label: "Spikelet #3", zone: "spikelet", x: 42, y: 12, w: 20, h: 20 },
    ],
    defaultLandmarks: ["Callus Base", "Glume Apex", "Beak Base", "Beak Tip"],
  },
  petaloid_geophyte_monocot: {
    bauplanId: "petaloid_geophyte_monocot",
    zones: [_Z("strap_leaf", "Strap Leaf", "#009E73"), _Z("scape_tepal", "Scape / Tepal", "#56B4E9"), _Z("bulb_corm", "Bulb / Corm", "#E69F00")],
    defaultRegions: [
      { id: "org_strap_1", label: "Strap Leaf #1", zone: "strap_leaf", x: 25, y: 44, w: 20, h: 28 },
      { id: "org_tepal_2", label: "Perianth / Tepal #2", zone: "scape_tepal", x: 42, y: 14, w: 22, h: 20 },
      { id: "org_bulb_3", label: "Bulb / Corm #3", zone: "bulb_corm", x: 38, y: 68, w: 22, h: 16 },
    ],
    defaultLandmarks: ["Perianth Base", "Dorsal Tepal Tip", "Labellum Apex", "Spur Tip"],
  },
  lycophyte_monilophyte_frond: {
    bauplanId: "lycophyte_monilophyte_frond",
    zones: [_Z("fertile_frond", "Fertile Frond", "#009E73"), _Z("sterile_frond", "Sterile Frond", "#56B4E9"), _Z("sori", "Sori / Indusia", "#E69F00")],
    defaultRegions: [
      { id: "org_ffrond_1", label: "Fertile Pinna #1", zone: "fertile_frond", x: 26, y: 34, w: 24, h: 24 },
      { id: "org_sfrond_2", label: "Sterile Pinna #2", zone: "sterile_frond", x: 48, y: 48, w: 22, h: 22 },
      { id: "org_sori_3", label: "Sori Cluster #3", zone: "sori", x: 36, y: 18, w: 20, h: 16 },
    ],
    defaultLandmarks: ["Frond Apex", "Basal Pinna Pair", "Stipe-Rachis Junction", "Sorus Center"],
  },
  gymnosperm_shoot_cone: {
    bauplanId: "gymnosperm_shoot_cone",
    zones: [_Z("needle_fascicle", "Needle / Fascicle", "#009E73"), _Z("woody_shoot", "Woody Shoot", "#56B4E9"), _Z("ovulate_cone", "Ovulate Cone", "#E69F00")],
    defaultRegions: [
      { id: "org_needle_1", label: "Needle Fascicle #1", zone: "needle_fascicle", x: 26, y: 44, w: 22, h: 24 },
      { id: "org_shoot_2", label: "Woody Shoot #2", zone: "woody_shoot", x: 46, y: 36, w: 18, h: 24 },
      { id: "org_cone_3", label: "Ovulate Cone #3", zone: "ovulate_cone", x: 40, y: 14, w: 22, h: 18 },
    ],
    defaultLandmarks: ["Cone Base", "Cone Apex", "Ovuliferous Scale Umbo", "Fascicle Sheath Base"],
  },
  succulent_stem_cladode: {
    bauplanId: "succulent_stem_cladode",
    zones: [_Z("cladode_stem", "Cladode / Stem", "#009E73"), _Z("areole_spine", "Areole / Spine", "#56B4E9"), _Z("floral_tube", "Floral Tube", "#E69F00")],
    defaultRegions: [
      { id: "org_cladode_1", label: "Cladode Segment #1", zone: "cladode_stem", x: 28, y: 42, w: 26, h: 28 },
      { id: "org_areole_2", label: "Areole Cluster #2", zone: "areole_spine", x: 50, y: 32, w: 16, h: 16 },
      { id: "org_ftube_3", label: "Floral Tube #3", zone: "floral_tube", x: 40, y: 14, w: 20, h: 16 },
    ],
    defaultLandmarks: ["Cladode Base", "Cladode Apex", "Primary Areole", "Spine Tip"],
  },
  vine_liana_twiner: {
    bauplanId: "vine_liana_twiner",
    zones: [_Z("blade", "Lamina Blade", "#009E73"), _Z("tendril_twiner", "Tendril / Twiner", "#56B4E9"), _Z("fruit_pod", "Fruit / Pod", "#E69F00")],
    defaultRegions: [
      { id: "org_blade_1", label: "Blade #1", zone: "blade", x: 26, y: 46, w: 24, h: 24 },
      { id: "org_tendril_2", label: "Tendril #2", zone: "tendril_twiner", x: 48, y: 30, w: 20, h: 18 },
      { id: "org_pod_3", label: "Fruit / Pod #3", zone: "fruit_pod", x: 38, y: 14, w: 20, h: 16 },
    ],
    defaultLandmarks: ["Blade Apex", "Basal Sinus", "Left Basal Lobe", "Right Basal Lobe"],
  },
  aquatic_macrophyte: {
    bauplanId: "aquatic_macrophyte",
    zones: [_Z("floating_leaf", "Floating Leaf", "#009E73"), _Z("submerged_leaf", "Submerged Leaf", "#56B4E9"), _Z("flower", "Flower / Turion", "#E69F00")],
    defaultRegions: [
      { id: "org_float_1", label: "Floating Leaf #1", zone: "floating_leaf", x: 26, y: 24, w: 24, h: 22 },
      { id: "org_subm_2", label: "Submerged Leaf #2", zone: "submerged_leaf", x: 44, y: 52, w: 24, h: 22 },
      { id: "org_flw_3", label: "Flower / Turion #3", zone: "flower", x: 46, y: 14, w: 18, h: 16 },
    ],
    defaultLandmarks: ["Floating Apex", "Petiolar Sinus", "Submerged Segment Tip", "Node Base"],
  },
  epiphyte_parasite_reduced: {
    bauplanId: "epiphyte_parasite_reduced",
    zones: [_Z("pseudobulb_scale", "Pseudobulb / Scale", "#009E73"), _Z("velamen_root", "Velamen / Haustorium", "#56B4E9"), _Z("floral_column", "Floral Column", "#E69F00")],
    defaultRegions: [
      { id: "org_pbulb_1", label: "Pseudobulb / Scale #1", zone: "pseudobulb_scale", x: 30, y: 44, w: 22, h: 24 },
      { id: "org_vroot_2", label: "Root / Haustorium #2", zone: "velamen_root", x: 32, y: 68, w: 24, h: 16 },
      { id: "org_fcol_3", label: "Floral Column #3", zone: "floral_column", x: 44, y: 16, w: 20, h: 18 },
    ],
    defaultLandmarks: ["Column Base", "Rostellum Apex", "Labellum Tip", "Pseudobulb Base"],
  },
};

export function getBauplanOrganConfig(bauplanId?: string): BauplanOrganConfig {
  const key = (bauplanId || "herb_rosette_cauline").trim();
  return BAUPLAN_ORGAN_CONFIGS[key] || BAUPLAN_ORGAN_CONFIGS.herb_rosette_cauline;
}

export function zoneColor(zone: string, bauplanId?: string): string {
  const cfg = getBauplanOrganConfig(bauplanId);
  const found = cfg.zones.find((z) => z.id === zone);
  if (found) return found.color;
  if (zone === "basal") return "#009E73";
  if (zone === "cauline") return "#56B4E9";
  return "#E69F00";
}

interface OrganQcPopoverProps {
  organ: OrganRegion;
  bauplanId?: string;
  onToggleExclude: (id: string) => void;
  onChangeZone: (id: string, zone: string) => void;
  onClose: () => void;
}

export function OrganQcPopover({ organ, bauplanId, onToggleExclude, onChangeZone, onClose }: OrganQcPopoverProps) {
  const cfg = getBauplanOrganConfig(bauplanId);
  return (
    <div
      className="organ-popover"
      data-testid="organ-qc-popover"
      style={{ left: `${Math.min(62, Math.max(8, organ.x))}%`, top: `${Math.min(68, Math.max(10, organ.y))}%` }}
      onClick={(e) => e.stopPropagation()}
    >
      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", marginBottom: 7 }}>
        <strong style={{ fontSize: 12 }}>{organ.label}</strong>
        <button type="button" className="icon-btn" style={{ width: 22, height: 22 }} aria-label="Close organ editor" onClick={onClose}>
          <X size={12} />
        </button>
      </div>
      <div style={{ display: "flex", gap: 4, marginBottom: 8, flexWrap: "wrap" }}>
        {cfg.zones.map((z) => (
          <button
            key={z.id}
            type="button"
            className={`chip ${organ.zone === z.id ? "active" : ""}`}
            data-testid={`organ-zone-${z.id}`}
            style={{ fontSize: 10.5, padding: "2px 7px", borderColor: organ.zone === z.id ? z.color : undefined }}
            onClick={() => onChangeZone(organ.id, z.id)}
          >
            <Tag size={10} /> {z.label}
          </button>
        ))}
      </div>
      <button
        type="button"
        className={`btn ${organ.excluded ? "btn-primary" : "btn-warn"}`}
        data-testid="organ-toggle-exclude-btn"
        style={{ width: "100%", padding: "5px 10px", fontSize: 11.5 }}
        onClick={() => onToggleExclude(organ.id)}
      >
        {organ.excluded ? <RotateCcw size={12} /> : <EyeOff size={12} />}
        {organ.excluded ? "Restore Organ to MFA" : "Exclude Damaged Organ"}
      </button>
    </div>
  );
}

interface FloatingMicroLoupeProps {
  micro: MicroOrganImage;
  swapped: boolean;
  onSwapMain: () => void;
  onClose: () => void;
}

export function FloatingMicroLoupe({ micro, swapped, onSwapMain, onClose }: FloatingMicroLoupeProps) {
  return (
    <div className="micro-loupe-card" data-testid="micro-loupe-card" onClick={(e) => e.stopPropagation()}>
      <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center", padding: "7px 10px", borderBottom: "1px solid rgba(255,255,255,0.1)" }}>
        <div>
          <div style={{ fontSize: 12, fontWeight: 650, color: "#F7E3B8" }}>{micro.organ}</div>
          <div className="muted" style={{ fontSize: 10.5 }}>{micro.magnification} • Dissecting Scope</div>
        </div>
        <div style={{ display: "flex", gap: 4 }}>
          <button type="button" className="icon-btn" style={{ width: 24, height: 24 }} data-testid="micro-loupe-swap-btn" title={swapped ? "Return to full sheet" : "Inspect on main stage"} onClick={onSwapMain}>
            <Maximize2 size={12} />
          </button>
          <button type="button" className="icon-btn" style={{ width: 24, height: 24 }} aria-label="Close micro loupe" onClick={onClose}>
            <X size={12} />
          </button>
        </div>
      </div>
      <div style={{ height: 148, background: "#090B0E", display: "flex", alignItems: "center", justifyContent: "center", overflow: "hidden" }}>
        <img src={resolveMediaUrl(micro.image_uri)} alt={micro.organ} style={{ width: "100%", height: "100%", objectFit: "cover" }} />
      </div>
    </div>
  );
}

interface NavigatorMinimapProps {
  imageUri: string;
  zoomPct: number;
  panX: number;
  panY: number;
}

export function NavigatorMinimap({ imageUri, zoomPct, panX, panY }: NavigatorMinimapProps) {
  const frac = Math.min(1, 100 / Math.max(100, zoomPct));
  const boxW = Math.max(18, Math.round(frac * 100));
  const boxH = Math.max(18, Math.round(frac * 100));
  const left = Math.max(0, Math.min(100 - boxW, 50 - boxW / 2 - panX / 8));
  const top = Math.max(0, Math.min(100 - boxH, 50 - boxH / 2 - panY / 8));

  return (
    <div className="navigator-minimap" data-testid="lightbox-minimap" aria-hidden="true">
      <img src={resolveMediaUrl(imageUri)} alt="" style={{ width: "100%", height: "100%", objectFit: "cover", opacity: 0.72 }} />
      <div
        style={{
          position: "absolute", left: `${left}%`, top: `${top}%`, width: `${boxW}%`, height: `${boxH}%`,
          border: "1.5px solid #D8A95B", background: "rgba(216, 169, 91, 0.16)", borderRadius: 2,
        }}
      />
    </div>
  );
}
