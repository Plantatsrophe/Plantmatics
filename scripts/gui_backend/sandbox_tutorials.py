"""Offline 3-minute Sandbox Tutorial micro-cohorts (Packera, Quercus, Asplenium) with SVG specimen plates."""

from __future__ import annotations

import base64
from typing import Any, Dict, List, Optional


def _svg_data_uri(svg: str) -> str:
    return "data:image/svg+xml;base64," + base64.b64encode(svg.encode("utf-8")).decode("ascii")


def _render_herbarium_sheet_svg(
    *,
    catalog: str,
    taxon: str,
    herbarium: str,
    locality: str,
    bauplan: str,
    accent: str,
    seed_idx: int,
) -> str:
    dx = (seed_idx % 4) * 14 - 20
    if bauplan == "woody_simple_branch":
        specimen = (
            f'<path d="M400 840 Q{395 + dx} 610 412 240" stroke="#5E4632" stroke-width="11" fill="none" stroke-linecap="round"/>'
            f'<path d="M402 580 Q320 510 265 445" stroke="#5E4632" stroke-width="6" fill="none"/>'
            f'<path d="M408 465 Q495 395 555 340" stroke="#5E4632" stroke-width="6" fill="none"/>'
            f'<path d="M265 445 C205 420 190 345 245 335 C225 280 285 260 310 315 C345 290 365 365 315 395 Z" fill="#4E6E46" stroke="#2F4629" stroke-width="3"/>'
            f'<path d="M555 340 C615 320 630 245 575 235 C595 180 535 160 508 215 C470 195 452 270 505 298 Z" fill="#4A6942" stroke="#2F4629" stroke-width="3"/>'
            f'<ellipse cx="448" cy="545" rx="22" ry="28" fill="#8B633B" stroke="#4D341C" stroke-width="2.5"/>'
            f'<path d="M425 538 Q448 564 471 538 Q448 518 425 538 Z" fill="#6B4C2D"/>'
        )
        mask = (
            '<path d="M265 445 C205 420 190 345 245 335 C225 280 285 260 310 315 C345 290 365 365 315 395 Z" fill="rgba(63,163,122,0.28)" stroke="#009E73" stroke-width="4" stroke-dasharray="8 5"/>'
            '<circle cx="448" cy="545" r="34" fill="rgba(212,163,89,0.22)" stroke="#E69F00" stroke-width="3"/>'
        )
    elif bauplan == "lycophyte_monilophyte_frond":
        pinnae = "".join(
            f'<ellipse cx="{355 + dx // 2}" cy="{230 + i * 54}" rx="{52 - i * 2}" ry="14" transform="rotate(-14 {355 + dx // 2} {230 + i * 54})" fill="#3F6B48" stroke="#23422A" stroke-width="2"/>'
            f'<ellipse cx="{445 + dx // 2}" cy="{238 + i * 54}" rx="{52 - i * 2}" ry="14" transform="rotate(14 {445 + dx // 2} {238 + i * 54})" fill="#467350" stroke="#23422A" stroke-width="2"/>'
            f'<line x1="{338 + dx // 2}" y1="{228 + i * 54}" x2="{368 + dx // 2}" y2="{234 + i * 54}" stroke="#8B4A1F" stroke-width="3"/>'
            for i in range(9)
        )
        specimen = f'<line x1="{400 + dx // 2}" y1="840" x2="{400 + dx // 2}" y2="175" stroke="#362218" stroke-width="6"/>{pinnae}'
        mask = f'<rect x="285" y="170" width="230" height="550" rx="18" fill="rgba(86,180,233,0.16)" stroke="#56B4E9" stroke-width="4" stroke-dasharray="9 6"/>'
    else:
        specimen = (
            f'<path d="M400 800 Q{395 + dx} 540 404 235" stroke="#536E45" stroke-width="7" fill="none"/>'
            f'<path d="M400 770 C310 740 245 785 275 835 C315 865 375 835 400 785 Z" fill="#5A784B" stroke="#304427" stroke-width="3"/>'
            f'<path d="M400 770 C490 735 555 780 525 832 C485 865 425 835 400 785 Z" fill="#607E51" stroke="#304427" stroke-width="3"/>'
            f'<path d="M402 560 C325 520 305 475 348 485 C330 450 375 450 398 498 Z" fill="#688557" stroke="#304427" stroke-width="2.5"/>'
            f'<circle cx="365" cy="220" r="22" fill="#D9A726" stroke="#7A5B0B" stroke-width="3"/>'
            f'<circle cx="404" cy="195" r="25" fill="#E3B32D" stroke="#7A5B0B" stroke-width="3"/>'
            f'<circle cx="442" cy="224" r="22" fill="#D9A726" stroke="#7A5B0B" stroke-width="3"/>'
        )
        mask = (
            '<path d="M400 770 C310 740 245 785 275 835 C315 865 375 835 400 785 Z" fill="rgba(0,158,115,0.28)" stroke="#009E73" stroke-width="4" stroke-dasharray="8 4"/>'
            '<circle cx="404" cy="195" r="34" fill="rgba(230,159,0,0.22)" stroke="#E69F00" stroke-width="3"/>'
        )
    ruler = (
        '<g id="scale-bar" transform="translate(65, 920)">'
        '<rect x="0" y="0" width="240" height="34" fill="#F8F8F8" stroke="#1E1E1E" stroke-width="2"/>'
        '<rect x="0" y="0" width="48" height="17" fill="#1E1E1E"/><rect x="96" y="0" width="48" height="17" fill="#1E1E1E"/>'
        '<rect x="192" y="0" width="48" height="17" fill="#1E1E1E"/><rect x="48" y="17" width="48" height="17" fill="#1E1E1E"/>'
        '<rect x="144" y="17" width="48" height="17" fill="#1E1E1E"/>'
        '<text x="4" y="50" font-family="monospace" font-size="14" fill="#2A2620">0   1   2   3   4   5 cm (24 px/mm)</text></g>'
    )
    svg = (
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 800 1040" width="800" height="1040">'
        '<rect x="12" y="12" width="776" height="1016" rx="6" fill="#EFE8D8" stroke="#C5B99F" stroke-width="4"/>'
        f'<rect x="46" y="42" width="230" height="58" fill="#FAF6EC" stroke="{accent}" stroke-width="2"/>'
        f'<text x="58" y="67" font-family="monospace" font-size="15" font-weight="700" fill="#1C2127">{herbarium} HERBARIUM</text>'
        f'<text x="58" y="88" font-family="monospace" font-size="13" fill="#495460">{catalog}</text>'
        f'{specimen}<g id="mask-overlay">{mask}</g>{ruler}'
        '<rect x="460" y="875" width="295" height="122" fill="#FCF9F2" stroke="#8F836F" stroke-width="2"/>'
        f'<text x="476" y="904" font-family="Georgia,serif" font-style="italic" font-size="18" fill="#1B2025">{taxon}</text>'
        f'<text x="476" y="930" font-family="sans-serif" font-size="13" fill="#444B52">{locality}</text>'
        f'<text x="476" y="955" font-family="monospace" font-size="12" fill="#5D6670">Voucher: {catalog} | {herbarium}</text>'
        '<text x="476" y="978" font-family="monospace" font-size="11" fill="#6F7780">Plantmatics 2.0 Offline Sandbox Sheet</text>'
        '</svg>'
    )
    return _svg_data_uri(svg)


def _build_micro_svg(organ_label: str, accent: str) -> str:
    svg = (
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 320 220" width="320" height="220">'
        '<rect width="320" height="220" fill="#10151A"/>'
        f'<circle cx="160" cy="105" r="64" fill="rgba(63,163,122,0.16)" stroke="{accent}" stroke-width="3"/>'
        '<path d="M115 125 Q160 45 205 125 Q160 155 115 125 Z" fill="#708F5C" stroke="#D4A359" stroke-width="2.5"/>'
        '<line x1="20" y1="196" x2="100" y2="196" stroke="#EDF1F5" stroke-width="3"/>'
        '<text x="20" y="188" font-family="monospace" font-size="11" fill="#EDF1F5">1.0 mm (40x scope)</text>'
        f'<text x="20" y="24" font-family="sans-serif" font-size="13" fill="#EDF1F5">{organ_label}</text></svg>'
    )
    return _svg_data_uri(svg)


def _make_pills(morph: str, niche: str, pheno: str, dna: str, type_s: str, summary: str) -> List[Dict[str, Any]]:
    return [
        {"stream": "Morph", "status": morph, "color": "#009E73" if morph == "pass" else ("#D55E00" if morph == "conflict" else "#E69F00"), "metric_label": "Mahalanobis D2 / MFA", "metric_value": "2.14" if morph == "pass" else "11.84", "cutoff": "chi2 p < 0.01", "explanation": summary, "target_plate": "fig04b_gmm_cda_morphometrics.png"},
        {"stream": "Niche", "status": niche, "color": "#009E73" if niche == "pass" else ("#D55E00" if niche == "conflict" else "#E69F00"), "metric_label": "Schoener D / Soil", "metric_value": "0.18" if niche == "conflict" else "0.74", "cutoff": "Nunes-Pearson p < 0.05", "explanation": "Rhizosphere horizon depth and climate niche envelope evaluated against background null.", "target_plate": "fig05a_ecological_niche_and_rf_importance.png"},
        {"stream": "Pheno", "status": pheno, "color": "#009E73" if pheno == "pass" else ("#E69F00" if pheno == "caution" else "#7F8C99"), "metric_label": "Circular Offset (d)", "metric_value": "4.2 d" if pheno == "pass" else "26.5 d", "cutoff": "Hopkins-adjusted alpha=0.05", "explanation": "Circular reproductive phenophase offset after latitude and elevation adjustment.", "target_plate": "fig05b_hopkins_circular_phenology.png"},
        {"stream": "DNA", "status": dna, "color": "#009E73" if dna == "pass" else ("#56B4E9" if dna == "info" else "#7F8C99"), "metric_label": "Coalescent / Ploidy", "metric_value": "gdi=0.79" if dna == "pass" else "f_b=0.14", "cutoff": "gdi > 0.70 or phylo tier", "explanation": "Target-capture / RAD evolutionary mode diagnostics from Step 06.", "target_plate": "fig06a_phylogenomic_species_tree.png"},
        {"stream": "Type", "status": type_s, "color": "#D4A359" if type_s == "pass" else "#7F8C99", "metric_label": "Type Distance", "metric_value": "Topotype Anchor" if type_s == "pass" else "Reference Sheet", "cutoff": "ICN basionym priority", "explanation": "Comparison against homotypic type and locus classicus reference anchors.", "target_plate": "fig07a_integrative_taxonomic_synthesis.png"},
    ]


def _make_tutorial_vouchers(
    *,
    prefix: str,
    herb: str,
    bauplan: str,
    accent: str,
    micro_label: str,
    specs: List[Dict[str, Any]],
) -> List[Dict[str, Any]]:
    rows: List[Dict[str, Any]] = []
    micro_uri = _build_micro_svg(micro_label, accent)
    for idx, sp in enumerate(specs):
        cat = f"{prefix}{idx + 1:04d}"
        is_misid = bool(sp.get("misid", False))
        is_type = bool(sp.get("is_type", False))
        sheet_uri = _render_herbarium_sheet_svg(
            catalog=cat,
            taxon=sp["species"],
            herbarium=herb,
            locality=sp["locality"],
            bauplan=bauplan,
            accent=accent,
            seed_idx=idx,
        )
        pills = _make_pills(
            "conflict" if is_misid else "pass",
            "conflict" if is_misid else sp.get("niche", "pass"),
            sp.get("pheno", "pass"),
            sp.get("dna", "pass"),
            "pass" if is_type else "neutral",
            sp["rationale"],
        )
        rows.append({
            "catalogNumber": cat,
            "plant_individual_id": 0,
            "institutionCode": herb,
            "species_standardized": sp["species"],
            "recommended_taxon": sp.get("recommended", sp["species"]),
            "triage_status": "Likely_Misidentification" if is_misid else ("Type_Anchor_Confirmed" if is_type else "Confirmed_Concordant"),
            "determiner_tier": "Tier_0_Type_Anchor" if is_type else ("Tier_1_Gold" if idx % 3 == 0 else "Tier_2_Silver"),
            "is_type_specimen": is_type,
            "recordedBy": sp["collector"],
            "recordNumber": str(1000 + idx * 17),
            "eventDate": sp["date"],
            "countryCode": "US",
            "stateProvince": sp["state"],
            "county": sp["county"],
            "locality": sp["locality"],
            "decimalLatitude": sp["lat"],
            "decimalLongitude": sp["lon"],
            "datasetKey": f"ds-sandbox-{prefix.lower()}",
            "PC1": sp["pc1"],
            "PC2": sp["pc2"],
            "blade_length_cm": sp["bl"],
            "blade_width_cm": sp["bw"],
            "lobe_depth_ratio": sp["ld"],
            "vest_density": sp["vd"],
            "capitula_count": sp["rc"],
            "pixels_per_mm": 24.0,
            "sheet_image_uri": sheet_uri,
            "micro_images": [{"organ": micro_label, "magnification": "40x", "image_uri": micro_uri}],
            "pills": pills,
            "pill_states": {p["stream"]: p["status"] for p in pills},
        })
    return rows


def _build_all_tutorials() -> Dict[str, Dict[str, Any]]:
    packera_specs = [
        {"species": "Packera dubia", "locality": "Forty Acre Rock granite flatrock", "collector": "B. Fuller", "date": "2024-04-18", "state": "SC", "county": "Kershaw", "lat": 34.671, "lon": -80.525, "pc1": -2.4, "pc2": 1.1, "bl": 3.4, "bw": 1.6, "ld": 0.50, "vd": 0.14, "rc": 11.0, "is_type": True, "rationale": "Granite flatrock topotype matches Packera dubia basal dissection and early-April peak anthesis."},
        {"species": "Packera dubia", "locality": "Flat Creek granitic outcrop", "collector": "B. Fuller", "date": "2024-04-19", "state": "SC", "county": "Lancaster", "lat": 34.677, "lon": -80.520, "pc1": -2.1, "pc2": 0.9, "bl": 3.7, "bw": 1.7, "ld": 0.52, "vd": 0.15, "rc": 12.0, "rationale": "Concordant across morphometrics, shallow lithic granite niche, and RAD phylogeny."},
        {"species": "Packera dubia", "locality": "Cedar glade gneiss exposure", "collector": "J. Nelson", "date": "2022-04-14", "state": "SC", "county": "Kershaw", "lat": 34.669, "lon": -80.531, "pc1": -2.3, "pc2": 1.3, "bl": 3.5, "bw": 1.6, "ld": 0.49, "vd": 0.13, "rc": 11.5, "rationale": "Matches topotype core contour and shallow outcrop moisture regime."},
        {"species": "Packera dubia", "locality": "Piedmont upland oak ridge", "collector": "A. Weakley", "date": "2021-05-15", "state": "NC", "county": "Orange", "lat": 35.913, "lon": -79.056, "pc1": 2.2, "pc2": -0.8, "bl": 7.7, "bw": 3.3, "ld": 0.15, "vd": 0.64, "rc": 29.0, "misid": True, "recommended": "Packera anonyma", "rationale": "Strong MisID alert: dense arachnoid vestiture, large shallowly toothed blades, and May phenophase match Packera anonyma."},
        {"species": "Packera anonyma", "locality": "Sandy upland pine woods", "collector": "R. Kral", "date": "1998-05-22", "state": "GA", "county": "Clarke", "lat": 33.952, "lon": -83.358, "pc1": 2.4, "pc2": -1.0, "bl": 8.1, "bw": 3.5, "ld": 0.14, "vd": 0.67, "rc": 31.0, "is_type": True, "rationale": "Reference anchor confirming Packera anonyma dense floccose vestiture and tall corymb."},
        {"species": "Packera anonyma", "locality": "Dry piedmont woodland edge", "collector": "M. Fernald", "date": "1941-05-18", "state": "VA", "county": "Sussex", "lat": 36.920, "lon": -77.260, "pc1": 2.1, "pc2": -0.7, "bl": 7.9, "bw": 3.4, "ld": 0.17, "vd": 0.63, "rc": 28.0, "rationale": "Consistent with Packera anonyma across foliar shape and niche."},
        {"species": "Packera anonyma", "locality": "Open sandstone ridge", "collector": "G. Yatskievych", "date": "2010-05-25", "state": "KY", "county": "Rowan", "lat": 38.184, "lon": -83.433, "pc1": 2.6, "pc2": -1.1, "bl": 8.3, "bw": 3.6, "ld": 0.15, "vd": 0.66, "rc": 32.0, "rationale": "Concordant Piedmont/Appalachian dry-woodland Packera anonyma voucher."},
        {"species": "Packera paupercula", "locality": "Calcareous fen seepage", "collector": "R. Naczi", "date": "2019-05-06", "state": "PA", "county": "Centre", "lat": 40.821, "lon": -77.856, "pc1": 0.1, "pc2": 2.3, "bl": 5.2, "bw": 1.9, "ld": 0.30, "vd": 0.25, "rc": 17.0, "rationale": "Oblanceolate basal blades and high-pH fen substrate match Packera paupercula."},
        {"species": "Packera paupercula", "locality": "Dolomite river scour bar", "collector": "D. Trock", "date": "2004-05-09", "state": "WV", "county": "Pendleton", "lat": 38.681, "lon": -79.354, "pc1": 0.3, "pc2": 2.1, "bl": 5.5, "bw": 2.0, "ld": 0.28, "vd": 0.24, "rc": 18.0, "rationale": "Concordant calcareous scour-bar voucher of Packera paupercula."},
        {"species": "Packera paupercula", "locality": "Limestone glade margin", "collector": "E. Bridges", "date": "2016-05-04", "state": "TN", "county": "Rutherford", "lat": 35.845, "lon": -86.391, "pc1": -0.2, "pc2": 2.4, "bl": 5.1, "bw": 1.8, "ld": 0.31, "vd": 0.27, "rc": 16.0, "rationale": "Matches Packera paupercula foliar outline and edaphic profile."},
        {"species": "Packera dubia", "locality": "Granite dome vernal pool rim", "collector": "B. Fuller", "date": "2024-04-16", "state": "GA", "county": "DeKalb", "lat": 33.633, "lon": -84.172, "pc1": -2.0, "pc2": 1.0, "bl": 3.6, "bw": 1.7, "ld": 0.48, "vd": 0.16, "rc": 12.5, "rationale": "Southern granite dome population clustering cleanly with SC Packera dubia topotypes."},
        {"species": "Packera anonyma", "locality": "Clay-loam pine flat", "collector": "A. Radford", "date": "1958-05-19", "state": "NC", "county": "Chatham", "lat": 35.724, "lon": -79.176, "pc1": 2.3, "pc2": -0.9, "bl": 7.8, "bw": 3.3, "ld": 0.16, "vd": 0.65, "rc": 30.0, "rationale": "Classic Piedmont Packera anonyma specimen."},
        {"species": "Packera paupercula", "locality": "Marl meadow stream bank", "collector": "B. Sorrie", "date": "2012-05-08", "state": "VA", "county": "Augusta", "lat": 38.151, "lon": -79.131, "pc1": 0.0, "pc2": 2.2, "bl": 5.3, "bw": 1.9, "ld": 0.29, "vd": 0.26, "rc": 17.5, "rationale": "Calcareous meadow voucher confirming Packera paupercula."},
        {"species": "Packera dubia", "locality": "Kershaw flatrock moss mat", "collector": "C. Horn", "date": "2015-04-15", "state": "SC", "county": "Kershaw", "lat": 34.673, "lon": -80.523, "pc1": -2.2, "pc2": 1.2, "bl": 3.3, "bw": 1.5, "ld": 0.51, "vd": 0.13, "rc": 11.0, "rationale": "Micro-endemic flatrock voucher verifying CR IUCN Criterion B range."},
        {"species": "Packera anonyma", "locality": "Rolling red-clay roadside", "collector": "W. Duncan", "date": "1974-05-20", "state": "GA", "county": "Oconee", "lat": 33.841, "lon": -83.428, "pc1": 2.5, "pc2": -0.8, "bl": 8.0, "bw": 3.4, "ld": 0.15, "vd": 0.64, "rc": 31.0, "rationale": "Matches Packera anonyma across foliar morphospace and ecology."},
    ]

    quercus_specs = [
        {"species": "Quercus alba", "locality": "Mesic piedmont cove forest", "collector": "A. Hipp", "date": "2022-09-14", "state": "NC", "county": "Orange", "lat": 35.901, "lon": -79.044, "pc1": -2.1, "pc2": 0.8, "bl": 14.2, "bw": 8.4, "ld": 0.58, "vd": 0.08, "rc": 4.0, "is_type": True, "dna": "info", "rationale": "Deeply sinuate glabrous leaves and tuberculate acorn cupule anchor Quercus alba in homoploid syngameon mode."},
        {"species": "Quercus alba", "locality": "Appalachian rich slope", "collector": "P. Manos", "date": "2020-09-18", "state": "VA", "county": "Giles", "lat": 37.331, "lon": -80.525, "pc1": -1.9, "pc2": 0.6, "bl": 13.8, "bw": 8.1, "ld": 0.55, "vd": 0.09, "rc": 3.5, "dna": "info", "rationale": "Concordant deep-soil 0-200 cm woody rhizosphere profile."},
        {"species": "Quercus stellata", "locality": "Dry mafic hardpan woodland", "collector": "M. Schafale", "date": "2021-09-22", "state": "NC", "county": "Granville", "lat": 36.224, "lon": -78.662, "pc1": 2.3, "pc2": -0.6, "bl": 11.4, "bw": 9.2, "ld": 0.42, "vd": 0.72, "rc": 5.0, "is_type": True, "dna": "info", "rationale": "Cruciform upper lobes and dense abaxial stellate trichomes anchor Quercus stellata."},
        {"species": "Quercus stellata", "locality": "Xeric clay ridge", "collector": "A. Weakley", "date": "2019-09-20", "state": "SC", "county": "Fairfield", "lat": 34.388, "lon": -81.119, "pc1": 2.1, "pc2": -0.9, "bl": 11.0, "bw": 8.9, "ld": 0.40, "vd": 0.74, "rc": 4.5, "dna": "info", "rationale": "Matches Quercus stellata despite localized neutral introgression (f_b = 0.14)."},
        {"species": "Quercus margaretta", "locality": "Deep Sandhills longleaf pine", "collector": "B. Sorrie", "date": "2023-09-12", "state": "NC", "county": "Moore", "lat": 35.192, "lon": -79.488, "pc1": 0.5, "pc2": 2.2, "bl": 7.4, "bw": 4.9, "ld": 0.34, "vd": 0.45, "rc": 3.0, "dna": "info", "rationale": "Small rounded lobes and xeric coarse-sand 0-200 cm profile distinguish Quercus margaretta."},
        {"species": "Quercus alba", "locality": "Sandhills xeric oak scrub", "collector": "J. Peet", "date": "2021-09-10", "state": "NC", "county": "Hoke", "lat": 35.012, "lon": -79.224, "pc1": 0.4, "pc2": 2.0, "bl": 7.6, "bw": 5.1, "ld": 0.35, "vd": 0.47, "rc": 3.2, "misid": True, "recommended": "Quercus margaretta", "rationale": "MisID flagged: small coriaceous blades and coarse Sandhills substrate align with Quercus margaretta."},
    ] * 2 + [
        {"species": "Quercus margaretta", "locality": "Fall-line sand ridge", "collector": "L. Patrick", "date": "2022-09-15", "state": "GA", "county": "Taylor", "lat": 32.553, "lon": -84.248, "pc1": 0.6, "pc2": 2.3, "bl": 7.2, "bw": 4.8, "ld": 0.33, "vd": 0.46, "rc": 3.0, "dna": "info", "rationale": "Sand-ridge Q. margaretta cohesive outside porous contact zone."},
        {"species": "Quercus alba", "locality": "Rich limestone ravine", "collector": "R. Peet", "date": "2018-09-17", "state": "TN", "county": "Blount", "lat": 35.687, "lon": -83.924, "pc1": -2.2, "pc2": 0.7, "bl": 14.5, "bw": 8.6, "ld": 0.59, "vd": 0.07, "rc": 4.0, "dna": "info", "rationale": "Mesic Q. alba reference sheet."},
        {"species": "Quercus stellata", "locality": "Post-oak flatwoods", "collector": "J. Townsend", "date": "2020-09-25", "state": "VA", "county": "Mecklenburg", "lat": 36.682, "lon": -78.361, "pc1": 2.4, "pc2": -0.7, "bl": 11.6, "bw": 9.3, "ld": 0.41, "vd": 0.71, "rc": 4.8, "dna": "info", "rationale": "Post-oak hardpan anchor."},
    ]

    asplenium_specs = [
        {"species": "Asplenium platyneuron", "locality": "Shaded rocky bank", "collector": "K. Pryer", "date": "2023-07-11", "state": "NC", "county": "Durham", "lat": 36.012, "lon": -78.942, "pc1": -2.5, "pc2": -0.4, "bl": 24.0, "bw": 3.2, "ld": 0.88, "vd": 0.05, "rc": 42.0, "is_type": True, "rationale": "Pinnate dark-rachis diploid progenitor (2n=72) verified by GoFlag 451 + sori arrangement."},
        {"species": "Asplenium rhizophyllum", "locality": "Mossy dolomitic boulder", "collector": "M. Windham", "date": "2023-07-14", "state": "VA", "county": "Giles", "lat": 37.352, "lon": -80.541, "pc1": 2.6, "pc2": -0.3, "bl": 18.5, "bw": 2.4, "ld": 0.04, "vd": 0.02, "rc": 26.0, "is_type": True, "rationale": "Entire long-attenuate walking-fern diploid progenitor (2n=72) on calcareous rock."},
        {"species": "Asplenium × ebenoides", "locality": "Shaded limestone ledge", "collector": "W. Wagner", "date": "2022-07-19", "state": "AL", "county": "Hale", "lat": 32.891, "lon": -87.612, "pc1": 0.1, "pc2": 2.4, "bl": 21.0, "bw": 2.9, "ld": 0.46, "vd": 0.03, "rc": 34.0, "pheno": "caution", "rationale": "Allotetraploid (2n=144) combining subgenomes of A. platyneuron and A. rhizophyllum with intermediate irregularly lobed pinnae."},
        {"species": "Asplenium platyneuron", "locality": "Limestone crevice overhang", "collector": "C. Haufler", "date": "2021-07-22", "state": "TN", "county": "Marion", "lat": 35.124, "lon": -85.622, "pc1": 0.2, "pc2": 2.2, "bl": 20.6, "bw": 2.8, "ld": 0.44, "vd": 0.03, "rc": 33.0, "misid": True, "recommended": "Asplenium × ebenoides", "rationale": "Subgenome phasing and asymmetric basal lobes show allotetraploid Asplenium × ebenoides rather than diploid A. platyneuron."},
        {"species": "Asplenium rhizophyllum", "locality": "Calcareous gorge cliff", "collector": "E. Schuettpelz", "date": "2020-07-15", "state": "NC", "county": "Madison", "lat": 35.894, "lon": -82.825, "pc1": 2.4, "pc2": -0.5, "bl": 19.0, "bw": 2.5, "ld": 0.05, "vd": 0.02, "rc": 27.0, "rationale": "Diploid A. rhizophyllum confirmed by entire blade outline and sori geometry."},
    ] * 3

    return {
        "packera_flatrock": {
            "tutorial_id": "packera_flatrock",
            "title": "Granite Flatrock Delimitation (Packera)",
            "subtitle": "Rosette + cauline herb bauplan, MisID rescue, 2-click caliper, & IUCN CR redaction",
            "target_genus": "Packera",
            "bauplan_id": "herb_rosette_cauline",
            "evolutionary_mode": "bifurcating_sexual_msc",
            "estimated_minutes": 3,
            "vouchers": _make_tutorial_vouchers(
                prefix="NCU", herb="NCU", bauplan="herb_rosette_cauline",
                accent="#3FA37A", micro_label="Capitulum Phyllary & Tomentum", specs=packera_specs,
            ),
            "coach_marks": [
                {"step": 1, "workspace": "composer", "target": "composer-flow", "title": "Inspect Active Modalities & Guardrails", "body": "Toggle Vision, Morphometrics, Ecology, and DNA cards here. Plantmatics computes dynamic denominators automatically while blocking leakage overrides."},
                {"step": 2, "workspace": "specimen_bench_3col", "target": "voucher-filmstrip", "title": "Filter Flagged MisIDs on the Specimen Bench", "body": "Click the 'MisID' filter chip in the left filmstrip to jump straight to NCU0004 (a misfiled Packera anonyma)."},
                {"step": 3, "workspace": "specimen_bench_3col", "target": "caliper-tool-btn", "title": "Run a 2-Click Caliper & Mask QC Check", "body": "Activate the floating 2-Click Caliper tool on the dark-room lightbox to verify pixels-per-mm on the herbarium scale bar."},
                {"step": 4, "workspace": "specimen_bench_3col", "target": "evidence-pills", "title": "Expand 'Why This Verdict?' Evidence Pills", "body": "Click the red Morph or Niche pill on NCU0004 to read plain-English metrics and approve an ORCID-stamped reassignment."},
                {"step": 5, "workspace": "triage_maps", "target": "brushing-plot", "title": "Explore Linked Brushing & 300-DPI Plate", "body": "Click points in morphospace or the map to cross-highlight rows, then toggle the 300-DPI Publication Plate tab."},
                {"step": 6, "workspace": "publication_studio", "target": "export-monograph-btn", "title": "Generate Keys, IUCN Vault & RO-Crate", "body": "Review the warm-paper Hybrid Lightbox key and export a redacted .plantmatics RO-Crate bundle for peer reviewers."},
            ],
        },
        "quercus_syngameon": {
            "tutorial_id": "quercus_syngameon",
            "title": "Woody Syngameon Complex (Quercus)",
            "subtitle": "Cut-branch woody bauplan, 0-200 cm rhizosphere depth, & homoploid introgression",
            "target_genus": "Quercus",
            "bauplan_id": "woody_simple_branch",
            "evolutionary_mode": "homoploid_syngameon",
            "estimated_minutes": 3,
            "vouchers": _make_tutorial_vouchers(
                prefix="MOR", herb="MOR", bauplan="woody_simple_branch",
                accent="#D4A359", micro_label="Acorn Cupule & Stellate Trichomes", specs=quercus_specs,
            ),
            "coach_marks": [
                {"step": 1, "workspace": "composer", "target": "composer-flow", "title": "Auto-Resolved Woody Bauplan & Syngameon Mode", "body": "Quercus automatically activates woody_simple_branch (permitting cut twigs), 0-200 cm SoilGrids horizons, and homoploid_syngameon."},
                {"step": 2, "workspace": "specimen_bench_3col", "target": "voucher-filmstrip", "title": "Inspect Cut-Branch Sheets & Cupule Micrographs", "body": "Select MOR0006 in the filmstrip to compare its lobed foliage and Sandhills substrate against Q. alba and Q. margaretta."},
                {"step": 3, "workspace": "specimen_bench_3col", "target": "evidence-pills", "title": "Distinguish Syngameon Introgression From MisID", "body": "Note how localized f_b > 0 shows as blue Info rather than forcing a taxonomic lump when morphology and soils remain cohesive."},
                {"step": 4, "workspace": "triage_maps", "target": "brushing-plot", "title": "Cross-Filter Sandhills vs. Mesic Cove Oaks", "body": "Brush morphospace clusters to confirm spatial separation across Sandhills, hardpan, and mesic slopes."},
                {"step": 5, "workspace": "sidecar_studio", "target": "sidecar-audit-clean-btn", "title": "Audit a Cupule Sidecar With the 4-Gate Firewall", "body": "Run the 4-Gate Trait Validity Audit in Sidecar Studio to see noisy synthetic sidecars rejected and valid models unlocked."},
                {"step": 6, "workspace": "publication_studio", "target": "export-monograph-btn", "title": "Render an FNA/PhytoKeys Treatment", "body": "Switch key styles inside the Hybrid Lightbox paper sheet and inspect TaxPub XML and Word .docx outputs."},
            ],
        },
        "asplenium_polyploid": {
            "tutorial_id": "asplenium_polyploid",
            "title": "Allopolyploid Fern Complex (Asplenium)",
            "subtitle": "Monilophyte frond bauplan, sori/indusia micrographs, & diploid-tetraploid phasing",
            "target_genus": "Asplenium",
            "bauplan_id": "lycophyte_monilophyte_frond",
            "evolutionary_mode": "allopolyploid_subgenome_reticulation",
            "estimated_minutes": 3,
            "vouchers": _make_tutorial_vouchers(
                prefix="DUKE", herb="DUKE", bauplan="lycophyte_monilophyte_frond",
                accent="#56B4E9", micro_label="Abaxial Sori & Linear Indusia", specs=asplenium_specs,
            ),
            "coach_marks": [
                {"step": 1, "workspace": "composer", "target": "composer-flow", "title": "Pteridophyte Frond Bauplan & GoFlag 451", "body": "Asplenium resolves lycophyte_monilophyte_frond, fern_sori_sporangia phenophase scoring, and allopolyploid subgenome reticulation."},
                {"step": 2, "workspace": "specimen_bench_3col", "target": "voucher-filmstrip", "title": "Inspect Diploid Progenitors vs. Allotetraploid", "body": "Compare pinnate A. platyneuron, entire A. rhizophyllum, and intermediate allotetraploid A. x ebenoides."},
                {"step": 3, "workspace": "specimen_bench_3col", "target": "evidence-pills", "title": "Inspect Subgenome Phasing & Ploidy Barrier", "body": "Expand the DNA and Morph pills on DUKE0004 to review diploid vs. tetraploid cytotype evidence before approving reassignment."},
                {"step": 4, "workspace": "triage_maps", "target": "brushing-plot", "title": "Visualize Reticulate Intermediate Morphospace", "body": "Observe allotetraploid vouchers bridging the diploid parents in PCA space while occupying calcareous ledges."},
                {"step": 5, "workspace": "publication_studio", "target": "export-monograph-btn", "title": "Format ICN Nothospecies Key & TaxPub XML", "body": "Verify flush nothospecies multiplication signs and ICN exclamation marks (!) on GUI-verified sheets."},
                {"step": 6, "workspace": "publication_studio", "target": "reader-inspect-btn", "title": "Validate Zero-Compute Reviewer Reader Mode", "body": "Package and inspect the .plantmatics RO-Crate bundle so reviewers can verify every frond mask without running Python or R."},
            ],
        },
    }


_TUTORIALS_CACHE: Optional[Dict[str, Dict[str, Any]]] = None


def list_sandbox_tutorials() -> List[Dict[str, Any]]:
    """Return compact metadata cards for all 3 offline 3-minute Sandbox Tutorials."""
    global _TUTORIALS_CACHE
    if _TUTORIALS_CACHE is None:
        _TUTORIALS_CACHE = _build_all_tutorials()
    return [
        {
            "tutorial_id": t["tutorial_id"],
            "title": t["title"],
            "subtitle": t["subtitle"],
            "target_genus": t["target_genus"],
            "bauplan_id": t["bauplan_id"],
            "evolutionary_mode": t["evolutionary_mode"],
            "estimated_minutes": t["estimated_minutes"],
            "n_vouchers": len(t["vouchers"]),
            "n_steps": len(t["coach_marks"]),
        }
        for t in _TUTORIALS_CACHE.values()
    ]


def get_sandbox_tutorial(tutorial_id: str) -> Dict[str, Any]:
    """Return full voucher cohort, SVG sheet overlays, and coach marks for one offline tutorial."""
    global _TUTORIALS_CACHE
    if _TUTORIALS_CACHE is None:
        _TUTORIALS_CACHE = _build_all_tutorials()
    key = str(tutorial_id or "").strip().lower()
    if key not in _TUTORIALS_CACHE:
        raise KeyError(f"Unknown sandbox tutorial '{tutorial_id}'; valid IDs: {sorted(_TUTORIALS_CACHE)}")
    return _TUTORIALS_CACHE[key]
