PRAGMA foreign_keys = ON;
CREATE TABLE IF NOT EXISTS specimen (
    specimen_id INTEGER PRIMARY KEY, image_name TEXT NOT NULL, image_stem TEXT NOT NULL,
    original_path TEXT NOT NULL, working_path TEXT NOT NULL, width INTEGER, height INTEGER,
    original_width INTEGER, original_height INTEGER, work_scale REAL NOT NULL DEFAULT 1.0,
    orig_size_bytes INTEGER, orig_mtime REAL, normalized INTEGER NOT NULL DEFAULT 0,
    downsampled INTEGER NOT NULL DEFAULT 0, original_mp REAL, cf_px_per_cm_predicted_by_mp REAL,
    cf_px_per_cm REAL, cf_source TEXT, ruler_unit_type TEXT, ruler_class_type TEXT,
    has_leaves INTEGER, has_flowers INTEGER, has_fruits INTEGER,
    ingested_at TEXT NOT NULL DEFAULT (datetime('now')), UNIQUE (image_stem), UNIQUE (original_path)
);
CREATE TABLE IF NOT EXISTS archival_detection (
    detection_id INTEGER PRIMARY KEY, specimen_id INTEGER NOT NULL REFERENCES specimen(specimen_id) ON DELETE CASCADE,
    cls_id INTEGER NOT NULL, cls_name TEXT NOT NULL, conf REAL NOT NULL,
    x1 REAL, y1 REAL, x2 REAL, y2 REAL, tag TEXT, crop_path TEXT,
    suppressed INTEGER NOT NULL DEFAULT 0, suppressed_by INTEGER, suppress_overlap REAL,
    UNIQUE (specimen_id, cls_id, x1, y1, x2, y2)
);
CREATE TABLE IF NOT EXISTS plant_detection (
    detection_id INTEGER PRIMARY KEY, specimen_id INTEGER NOT NULL REFERENCES specimen(specimen_id) ON DELETE CASCADE,
    cls_id INTEGER NOT NULL, cls_name TEXT NOT NULL, conf REAL NOT NULL,
    x1 REAL, y1 REAL, x2 REAL, y2 REAL, tag TEXT, crop_path TEXT,
    suppressed INTEGER NOT NULL DEFAULT 0, suppressed_by INTEGER, suppress_overlap REAL,
    UNIQUE (specimen_id, cls_id, x1, y1, x2, y2)
);
CREATE TABLE IF NOT EXISTS phenology (
    specimen_id INTEGER PRIMARY KEY REFERENCES specimen(specimen_id) ON DELETE CASCADE,
    has_leaves INTEGER, has_flowers INTEGER, has_fruits INTEGER, n_leaves INTEGER, n_flowers INTEGER, n_fruits INTEGER
);
CREATE TABLE IF NOT EXISTS ruler_classification (
    ruler_class_id INTEGER PRIMARY KEY, specimen_id INTEGER NOT NULL REFERENCES specimen(specimen_id) ON DELETE CASCADE,
    detection_id INTEGER NOT NULL REFERENCES archival_detection(detection_id) ON DELETE CASCADE,
    unit_type TEXT NOT NULL, votes_json TEXT, conf REAL, squarify_path TEXT, UNIQUE (detection_id)
);
CREATE TABLE IF NOT EXISTS leaf_segmentation (
    leaf_id INTEGER PRIMARY KEY, specimen_id INTEGER NOT NULL REFERENCES specimen(specimen_id) ON DELETE CASCADE,
    detection_id INTEGER NOT NULL REFERENCES plant_detection(detection_id) ON DELETE CASCADE,
    instance_index INTEGER NOT NULL, parent_instance_index INTEGER, cls_id INTEGER NOT NULL, cls_name TEXT NOT NULL,
    conf REAL, mask_format TEXT NOT NULL CHECK (mask_format IN ('polygon_xy','coco_rle')), mask_data TEXT NOT NULL,
    frame_width INTEGER NOT NULL, frame_height INTEGER NOT NULL, bbox_x1 REAL, bbox_y1 REAL, bbox_x2 REAL, bbox_y2 REAL,
    num_parts INTEGER NOT NULL DEFAULT 1, area_px REAL, perimeter_px REAL, area_cm2 REAL, perimeter_cm REAL,
    bbox_w_cm REAL, bbox_h_cm REAL, UNIQUE (detection_id, instance_index)
);
CREATE TABLE IF NOT EXISTS leaf_morphology (
    morph_id INTEGER PRIMARY KEY, leaf_id INTEGER NOT NULL REFERENCES leaf_segmentation(leaf_id) ON DELETE CASCADE,
    specimen_id INTEGER NOT NULL REFERENCES specimen(specimen_id) ON DELETE CASCADE,
    detection_id INTEGER NOT NULL REFERENCES plant_detection(detection_id) ON DELETE CASCADE,
    instance_index INTEGER NOT NULL, cls_name TEXT NOT NULL, crop_x1 REAL, crop_y1 REAL, crop_x2 REAL, crop_y2 REAL,
    area_px REAL, perimeter_px REAL, lamina_area_incl_holes_px REAL, lamina_area_excl_holes_px REAL,
    lamina_hole_area_px REAL, n_holes INTEGER, centroid_x REAL, centroid_y REAL, convex_hull_area REAL,
    convexity REAL, concavity REAL, circularity REAL, aspect_ratio REAL, n_vertices INTEGER,
    bbox_x1 REAL, bbox_y1 REAL, bbox_x2 REAL, bbox_y2 REAL, rotate_angle REAL, rotated_bbox_dim_max REAL,
    rotated_bbox_dim_min REAL, rotated_bbox_json TEXT, rotated_bbox_length REAL, rotated_bbox_width REAL,
    circle_cx REAL, circle_cy REAL, circle_radius REAL, oriented_leaf_success INTEGER,
    oriented_leaf_rotation_angle_degreesCW REAL, created_at TEXT NOT NULL DEFAULT (datetime('now')), UNIQUE (leaf_id)
);
CREATE TABLE IF NOT EXISTS landmark_schema (kpt_index INTEGER PRIMARY KEY, name TEXT NOT NULL, grp TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS landmark_skeleton (
    edge_id INTEGER PRIMARY KEY, a_index INTEGER NOT NULL REFERENCES landmark_schema(kpt_index),
    b_index INTEGER NOT NULL REFERENCES landmark_schema(kpt_index), kind TEXT NOT NULL
);
CREATE TABLE IF NOT EXISTS leaf_landmark (
    landmark_id INTEGER PRIMARY KEY, specimen_id INTEGER NOT NULL REFERENCES specimen(specimen_id) ON DELETE CASCADE,
    detection_id INTEGER NOT NULL REFERENCES plant_detection(detection_id) ON DELETE CASCADE,
    instance_index INTEGER NOT NULL, kpt_index INTEGER NOT NULL REFERENCES landmark_schema(kpt_index),
    kpt_name TEXT NOT NULL, x REAL, y REAL, x_crop REAL, y_crop REAL, conf REAL,
    UNIQUE (detection_id, instance_index, kpt_index)
);
CREATE TABLE IF NOT EXISTS leaf_landmark_measurement (
    measure_id INTEGER PRIMARY KEY, specimen_id INTEGER NOT NULL REFERENCES specimen(specimen_id) ON DELETE CASCADE,
    detection_id INTEGER NOT NULL REFERENCES plant_detection(detection_id) ON DELETE CASCADE,
    instance_index INTEGER NOT NULL, lamina_trace_length REAL, lamina_extent REAL, lamina_tip_base_length REAL,
    leaf_width REAL, apex_angle REAL, apex_angle_type TEXT, base_angle REAL, base_angle_type TEXT,
    petiole_trace_length REAL, lamina_curvature REAL, curvature_point INTEGER, lamina_centroid_x REAL,
    lamina_centroid_y REAL, n_present INTEGER, lamina_trace_length_cm REAL, lamina_extent_cm REAL,
    lamina_tip_base_length_cm REAL, leaf_width_cm REAL, petiole_trace_length_cm REAL,
    created_at TEXT NOT NULL DEFAULT (datetime('now')), UNIQUE (detection_id, instance_index)
);
CREATE TABLE IF NOT EXISTS leaf_petiole (
    petiole_id INTEGER PRIMARY KEY, leaf_id INTEGER NOT NULL REFERENCES leaf_segmentation(leaf_id) ON DELETE CASCADE,
    specimen_id INTEGER NOT NULL REFERENCES specimen(specimen_id) ON DELETE CASCADE,
    detection_id INTEGER NOT NULL REFERENCES plant_detection(detection_id) ON DELETE CASCADE,
    instance_index INTEGER NOT NULL, width_px REAL, length_px REAL, n_samples INTEGER, touches_leaf INTEGER,
    measure_location TEXT, width_segment_json TEXT, sample_segments_json TEXT, width_cm REAL, length_cm REAL,
    leaf_mass_per_area REAL, created_at TEXT NOT NULL DEFAULT (datetime('now')), UNIQUE (leaf_id)
);
CREATE TABLE IF NOT EXISTS bilateral_symmetry (
    bsym_id INTEGER PRIMARY KEY, leaf_id INTEGER NOT NULL REFERENCES leaf_segmentation(leaf_id) ON DELETE CASCADE,
    specimen_id INTEGER NOT NULL REFERENCES specimen(specimen_id) ON DELETE CASCADE,
    detection_id INTEGER NOT NULL REFERENCES plant_detection(detection_id) ON DELETE CASCADE,
    instance_index INTEGER NOT NULL, si_a REAL, a_star REAL, dice REAL, sinuosity REAL, archetype_score REAL,
    term_symmetry REAL, term_integrity REAL, term_completeness REAL, term_trace REAL, gates_pass INTEGER,
    is_archetypal INTEGER, reasons_json TEXT, largest_frac REAL, solidity REAL, perimeter_ratio REAL,
    hole_frac REAL, kpt_conf_mean REAL, kpt_conf_min REAL, n_midvein_kpts INTEGER, truncated INTEGER,
    angle_cw REAL, crop_w INTEGER, crop_h INTEGER, mask_w INTEGER, mask_h INTEGER, tip_x REAL, tip_y REAL,
    base_x REAL, base_y REAL, midvein_json TEXT, n_bins INTEGER, qc_png TEXT,
    created_at TEXT NOT NULL DEFAULT (datetime('now')), UNIQUE (leaf_id)
);
CREATE TABLE IF NOT EXISTS specimen_mask (
    specimen_id INTEGER PRIMARY KEY REFERENCES specimen(specimen_id) ON DELETE CASCADE,
    mask_format TEXT NOT NULL DEFAULT 'png_path', mask_path TEXT, refined_path TEXT, sample_centers_json TEXT,
    frame_width INTEGER NOT NULL, frame_height INTEGER NOT NULL, area_frac REAL, model_name TEXT,
    paperclean_method TEXT, created_at TEXT NOT NULL DEFAULT (datetime('now'))
);
CREATE TABLE IF NOT EXISTS leaf_ect (
    leaf_id INTEGER PRIMARY KEY REFERENCES leaf_segmentation(leaf_id) ON DELETE CASCADE,
    specimen_id INTEGER NOT NULL REFERENCES specimen(specimen_id) ON DELETE CASCADE,
    detection_id INTEGER, instance_index INTEGER, mask_includes TEXT, h5_path TEXT, radial_png TEXT,
    ect_png TEXT, overlay_png TEXT, n_outline_points INTEGER, num_dirs INTEGER,
    created_at TEXT NOT NULL DEFAULT (datetime('now'))
);
CREATE TABLE IF NOT EXISTS leaf_green_index (
    leaf_id INTEGER PRIMARY KEY REFERENCES leaf_segmentation(leaf_id) ON DELETE CASCADE,
    specimen_id INTEGER NOT NULL REFERENCES specimen(specimen_id) ON DELETE CASCADE,
    detection_id INTEGER, instance_index INTEGER, leaf_image_name TEXT, leaf_image_path TEXT, overlay_png TEXT,
    n_lamina_px INTEGER, n_excluded_white_peak_px INTEGER, n_used_px INTEGER, used_frac REAL,
    white_peak_status TEXT, white_peak_cut INTEGER, mean_r REAL, mean_g REAL, mean_b REAL,
    green_index_signorelli_2025 REAL, green_chromatic_coordinate_woebbecke_1995 REAL,
    excess_green_thrash_2022 REAL, two_fold_red_excess_agarwal_2025 REAL,
    vegetation_index_2_kawashima_1998 REAL, green_leaf_index_louhaichi_2001 REAL, greenness_lazarevic_2022 REAL,
    excess_green_thrash_2022_window_mean REAL, excess_green_thrash_2022_window_n_px INTEGER,
    excess_green_thrash_2022_window_frac REAL, created_at TEXT NOT NULL DEFAULT (datetime('now'))
);
CREATE TABLE IF NOT EXISTS leaf_momocs (
    leaf_id INTEGER PRIMARY KEY REFERENCES leaf_segmentation(leaf_id) ON DELETE CASCADE,
    specimen_id INTEGER NOT NULL REFERENCES specimen(specimen_id) ON DELETE CASCADE,
    detection_id INTEGER, instance_index INTEGER, tree TEXT, mask_includes TEXT, source_mask TEXT,
    mask_path TEXT, json_path TEXT, n_outline_points INTEGER, image_width INTEGER, image_height INTEGER,
    created_at TEXT NOT NULL DEFAULT (datetime('now'))
);
CREATE TABLE IF NOT EXISTS project_status (
    stage_key TEXT PRIMARY KEY, stage_order INTEGER NOT NULL,
    state TEXT NOT NULL DEFAULT 'pending' CHECK (state IN ('pending','running','done','error')),
    n_total INTEGER DEFAULT 0, n_done INTEGER DEFAULT 0, settings_hash TEXT,
    started_at TEXT, finished_at TEXT, error_msg TEXT
);
CREATE TABLE IF NOT EXISTS image_status (
    specimen_id INTEGER NOT NULL REFERENCES specimen(specimen_id) ON DELETE CASCADE,
    stage_key TEXT NOT NULL REFERENCES project_status(stage_key) ON DELETE CASCADE,
    state TEXT NOT NULL DEFAULT 'done' CHECK (state IN ('done','error')),
    no_work INTEGER NOT NULL DEFAULT 0, updated_at TEXT NOT NULL DEFAULT (datetime('now')),
    error_msg TEXT, PRIMARY KEY (specimen_id, stage_key)
);
CREATE TABLE IF NOT EXISTS report_manifest (
    specimen_id INTEGER NOT NULL REFERENCES specimen(specimen_id) ON DELETE CASCADE,
    path TEXT NOT NULL, kind TEXT, PRIMARY KEY (specimen_id, path)
);
