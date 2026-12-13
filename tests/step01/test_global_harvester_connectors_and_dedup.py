"""Hermetic unit tests for global digital herbarium connectors, DwC-A/IIIF/JSTOR, geo-hygiene, and 4-layer dedup."""

from __future__ import annotations

import hashlib
import io
import json
from pathlib import Path
import tempfile
import unittest
import zipfile

from plantmatics.core.security.credential_vault import CredentialVault
from plantmatics.harvest.connectors.connector_base import HarvestQuery
from plantmatics.harvest.connectors.connector_dwca_iiif import (
    load_universal_dwca_records,
    parse_iiif_manifest_to_records,
    parse_jstor_specimen_identifier,
    resolve_jstor_citation_bridge,
)
from plantmatics.harvest.connectors.connector_global_keyless import _gbif_params
from plantmatics.harvest.connectors.multi_portal_orchestrator import run_global_voucher_harvest
from plantmatics.harvest.connectors.portal_registry import resolve_smart_portals_for_scope
from plantmatics.harvest.curation.step01_cross_portal_dedup import dedup_by_image_sha256, fuse_cross_portal_records
from plantmatics.harvest.intake.step01_global_media_resolver import build_candidate_image_urls, optimize_global_herbarium_image_url
from plantmatics.harvest.spatial.geographic_scope_catalog import GEOGRAPHIC_SCOPE_CATALOG
from plantmatics.harvest.spatial.step01_global_geo_scope import classify_tdwg_range_status, record_in_global_scope, validate_global_coordinates
from plantmatics.harvest.spatial.step01_index_herbariorum import load_index_herbariorum_registry, parse_index_herbariorum_payload


def _mock_global_http(url: str, *, method: str = "GET", post_body=None, headers=None):
    low = url.lower()
    if "api.gbif.org/v1/occurrence/search" in low:
        if "catalognumber=k000841299" in low:
            return {"count": 1, "endOfRecords": True, "results": [{"key": 901, "catalogNumber": "K000841299", "institutionCode": "K", "scientificName": "Eucalyptus globulus", "countryCode": "AU", "decimalLatitude": -42.88, "decimalLongitude": 147.32, "media": [{"identifier": "https://iiif.kew.org/K000841299/full/1000,/0/default.jpg"}]}]}
        return {
            "count": 2,
            "endOfRecords": True,
            "results": [
                {"key": 101, "occurrenceID": "urn:mel:245102", "catalogNumber": "MEL245102", "institutionCode": "MEL", "scientificName": "Eucalyptus globulus", "countryCode": "AU", "decimalLatitude": -42.882, "decimalLongitude": 147.327, "recordedBy": "R. Brown", "recordNumber": "412", "year": 1804, "typeStatus": "ISOTYPE", "media": [{"identifier": "https://images.ala.org.au/image/thumbnail/mel245102"}]},
                {"key": 102, "occurrenceID": "urn:k:rooftop", "catalogNumber": "K999001", "institutionCode": "K", "scientificName": "Eucalyptus globulus", "countryCode": "GB", "decimalLatitude": 51.4844, "decimalLongitude": -0.2912, "media": [{"identifier": "https://iiif.kew.org/K999001/full/max/0/default.jpg"}]},
            ],
        }
    if "api.idigbio.org/v2/search/records" in low:
        return {"itemCount": 1, "items": [{"uuid": "idig-1", "indexTerms": {"mediarecords": ["m-uuid-1"], "geopoint": {"lat": -42.882, "lon": 147.327}}, "data": {"dwc:scientificName": "Eucalyptus globulus", "dwc:catalogNumber": "MEL245102", "dwc:institutionCode": "MEL", "dwc:occurrenceID": "urn:mel:245102", "dwc:countryCode": "AU", "dwc:locality": "Mount Wellington slopes, Tasmania"}}]}
    if "biocache-ws.ala.org.au" in low:
        return {"totalRecords": 1, "occurrences": [{"uuid": "ala-1", "scientificName": "Eucalyptus globulus", "catalogNumber": "CANB1122", "institutionCode": "CANB", "countryCode": "AU", "decimalLatitude": -35.29, "decimalLongitude": 149.12, "recordedBy": "R. Brown", "recordNumber": "412", "year": 1804, "largeImageUrl": "https://images.ala.org.au/image/proxyImage/canb1122"}]}
    if "api.biodiversitydata.nl/v2/specimen/query" in low:
        return {"totalSize": 1, "resultSet": [{"item": {"id": "nat-1", "unitID": "L.2881044", "sourceInstitutionID": "L", "recordURI": "https://data.biodiversitydata.nl/naturalis/L.2881044", "identifications": [{"scientificName": {"fullScientificName": "Eucalyptus globulus"}, "typeStatus": "SYNTYPE"}], "gatheringEvent": {"country": "Indonesia", "localityText": "Java"}, "associatedMultiMediaUris": [{"accessUri": "https://medialib.naturalis.nl/file/id/L.2881044/format/medium"}]}}]}
    if "disscover.dissco.eu" in low:
        return {"meta": {"totalRecords": 1}, "data": [{"id": "https://doi.org/10.3535/abc", "attributes": {"ods:specimenName": "Eucalyptus globulus", "ods:normalisedPhysicalSpecimenID": "P001234", "ods:organisationCode": "P", "ods:hasMedia": [{"ac:accessURI": "https://mediaphoto.mnhn.fr/media/400x400/p001234.jpg"}]}}]}
    if "services.jacq.org" in low:
        return {"result": [{"specimenID": "WU0019", "herbNumber": "WU0019", "institutionCode": "WU", "scientificName": "Eucalyptus globulus", "stableIdentifier": "https://wu.jacq.org/WU0019", "imageUrl": "https://iiif.jacq.org/WU0019/full/pct:50/0/default.jpg"}]}
    if "specieslink.net/ws/1.0/search" in low:
        return {"numberMatched": 1, "features": [{"id": "sp1", "geometry": {"coordinates": [-43.59, -19.24]}, "properties": {"scientificname": "Eucalyptus globulus", "catalognumber": "RB00612844", "institutioncode": "RB", "countrycode": "BR", "imageurl": "https://images.splink.org.br/thumb/RB00612844_t.jpg"}}]}
    if "services.tropicos.org/name/search" in low:
        return [{"NameId": "22101727"}]
    if "services.tropicos.org/name/22101727/specimens" in low:
        return [{"SpecimenId": "MO1001", "Barcode": "MO1001", "InstitutionCode": "MO", "ScientificName": "Eucalyptus globulus", "CountryName": "Australia", "ImageUrl": "https://images.tropicos.org/mo1001.jpg"}]
    if "manifest" in low:
        return {"@id": "https://iiif.example.org/m1", "label": "Eucalyptus globulus", "metadata": [{"label": "Catalog Number", "value": "IIIF_001"}], "sequences": [{"canvases": [{"images": [{"resource": {"service": {"@id": "https://iiif.example.org/img/1"}}}]}]}]}
    return {}


class TestGlobalHarvesterConnectorsAndDedup(unittest.TestCase):
    """Verify multi-portal global harvesting, smart routing, IIIF/DwC-A/JSTOR, geo-hygiene, and 1-vs-N dedup."""

    def test_smart_routing_global_media_and_index_herbariorum(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            v = CredentialVault(vault_dir=Path(tmp), use_os_keyring=False)
            au_route = resolve_smart_portals_for_scope(geographic_scope="oceania", countries=["AU"], target_genus="Eucalyptus", vault=v)
            self.assertIn("gbif", au_route["selected_portals"])
            self.assertIn("idigbio", au_route["selected_portals"])
            self.assertIn("avh_ala", au_route["selected_portals"])

            br_route = resolve_smart_portals_for_scope(geographic_scope="south_america", countries=["BR"], target_genus="Begonia", vault=v)
            self.assertIn("reflora_mnhn", br_route["selected_portals"])
            self.assertIn("specieslink", {r["portal_id"] for r in br_route["recommended_optional_keys"]})
            self.assertNotIn("specieslink", br_route["selected_portals"])

            # Configuring free speciesLink key activates it automatically for South America
            v.set_credential("specieslink", api_key="splink-free-key-9999")
            br_route2 = resolve_smart_portals_for_scope(geographic_scope="south_america", countries=["BR"], target_genus="Begonia", vault=v)
            self.assertIn("specieslink", br_route2["selected_portals"])

            # Media upgrader + IIIF v3->v2 fallback chain
            self.assertEqual(
                optimize_global_herbarium_image_url("https://images.ala.org.au/image/thumbnail/x1"),
                "https://images.ala.org.au/image/proxyImage/x1",
            )
            self.assertEqual(
                optimize_global_herbarium_image_url("https://mediaphoto.mnhn.fr/media/400x400/p1.jpg"),
                "https://mediaphoto.mnhn.fr/media/original/p1.jpg",
            )
            chain = build_candidate_image_urls(["https://iiif.kew.org/K1/full/1000,/0/default.jpg"])
            self.assertEqual(chain[0], "https://iiif.kew.org/K1/full/max/0/default.jpg")
            self.assertIn("https://iiif.kew.org/K1/full/full/0/default.jpg", chain)

            # Index Herbariorum parser & global seed
            parsed_ih = parse_index_herbariorum_payload({"data": [{"code": "TESTH", "organization": "Test Herbarium", "location": {"lat": 10.5, "lon": 20.5}}]})
            self.assertIn("TESTH", parsed_ih)
            reg = load_index_herbariorum_registry(allow_network=False)
            self.assertTrue({"K", "P", "L", "MEL", "RB", "PRE", "PE", "NCU"}.issubset(reg.keys()))

    def test_universal_dwca_iiif_v2_v3_and_jstor_bridge(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            zpath = Path(tmp) / "australia_eucalyptus_dwca.zip"
            with zipfile.ZipFile(zpath, "w") as zf:
                zf.writestr("occurrence.txt", "id\tcatalogNumber\tinstitutionCode\tscientificName\tgenus\tcountryCode\tdecimalLatitude\tdecimalLongitude\n1\tMEL001\tMEL\tEucalyptus globulus\tEucalyptus\tAU\t-42.88\t147.32\n")
                zf.writestr("multimedia.txt", "coreid\taccessURI\n1\thttps://images.ala.org.au/image/proxyImage/mel001\n")
            dwca_recs = load_universal_dwca_records(zpath, allowed_genera={"Eucalyptus"}, require_image=True)
            self.assertEqual(len(dwca_recs), 1)
            self.assertEqual(dwca_recs[0]["countryCode"], "AU")
            self.assertEqual(dwca_recs[0]["institutionCode"], "MEL")

            # IIIF v3 manifest parsing
            v3 = {
                "id": "https://iiif.example.org/v3/m2",
                "label": {"en": ["Protea cynaroides"]},
                "metadata": [{"label": {"en": ["Catalog Number"]}, "value": {"en": ["NBG0091"]}}],
                "items": [{"items": [{"items": [{"body": {"id": "https://iiif.example.org/img/nbg.jpg", "service": [{"id": "https://iiif.example.org/svc/nbg"}]}}]}]}],
            }
            v3_recs = parse_iiif_manifest_to_records(v3, manifest_url="https://iiif.example.org/v3/m2")
            self.assertEqual(len(v3_recs), 1)
            self.assertEqual(v3_recs[0]["catalogNumber"], "NBG0091")
            self.assertIn("/full/max/0/default.jpg", v3_recs[0]["media"][0]["identifier"])

            # Compliant JSTOR bridge (no JSTOR scraping; resolves via GBIF open partner)
            self.assertEqual(parse_jstor_specimen_identifier("https://plants.jstor.org/stable/10.5555/al.ap.specimen.k000841299"), ("K", "K000841299"))
            bridge = resolve_jstor_citation_bridge(["10.5555/al.ap.specimen.k000841299"], http_fn=_mock_global_http)
            self.assertEqual(bridge["resolved_open_sheets"], 1)
            self.assertEqual(bridge["records"][0]["catalogNumber"], "K000841299")

    def test_multi_portal_1_vs_n_determinism_4layer_dedup_and_global_geo_hygiene(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            v = CredentialVault(vault_dir=Path(tmp), use_os_keyring=False)
            v.set_credential("specieslink", api_key="splink-test-key-123")
            v.set_credential("tropicos", api_key="trop-test-key-456")

            q = HarvestQuery(taxa=["Eucalyptus globulus"], target_genus="Eucalyptus", geographic_scope="global", max_records_per_taxon=10)
            portals = ["gbif", "idigbio", "avh_ala", "naturalis", "dissco", "jacq", "specieslink", "tropicos"]

            res_1 = run_global_voucher_harvest(q, portals=portals, iiif_manifest_urls=["https://iiif.example.org/manifest.json"], vault=v, http_fn=_mock_global_http, max_workers=1)
            res_n = run_global_voucher_harvest(q, portals=portals, iiif_manifest_urls=["https://iiif.example.org/manifest.json"], vault=v, http_fn=_mock_global_http, max_workers=4)

            # Bit-exact 1-vs-N deterministic catalog order & deduplication stats
            self.assertEqual([r["catalogNumber"] for r in res_1["records"]], [r["catalogNumber"] for r in res_n["records"]])
            self.assertEqual(res_1["dedup_stats"], res_n["dedup_stats"])
            self.assertGreaterEqual(res_1["dedup_stats"]["merged_by_pid"], 1)
            self.assertGreaterEqual(res_1["dedup_stats"]["exsiccatae_groups"], 1)

            by_cat = {r["catalogNumber"]: r for r in res_1["records"]}
            # MEL245102 fused across GBIF + iDigBio preserving richer locality from iDigBio and multi-portal provenance
            self.assertIn("Mount Wellington", by_cat["MEL245102"]["locality"])
            self.assertEqual(sorted(json.loads(by_cat["MEL245102"]["harvest_sources_json"])), ["GBIF", "iDigBio"])
            # Kew rooftop coordinate quarantined globally without discarding Southern Hemisphere AU coords
            self.assertTrue(by_cat["K999001"]["is_centroid_or_inst_coord"])
            self.assertIn("herbarium_rooftop:K", by_cat["K999001"]["coord_quarantine_reason"])
            self.assertFalse(by_cat["MEL245102"]["is_centroid_or_inst_coord"])
            # Ungeoreferenced Naturalis sheet retained for morphometrics
            self.assertEqual(by_cat["L.2881044"]["georef_qc_status"], "ungeoreferenced_morph_only")

            # Global hemisphere & TDWG range classification
            bad_hem = validate_global_coordinates(42.88, -147.32, country_code="AU")
            self.assertEqual(bad_hem["georef_qc_status"], "country_hemisphere_mismatch_nullified")
            self.assertEqual(classify_tdwg_range_status("AU", native_tdwg_codes={"TAS", "VIC"}, lat=-42.8, lon=147.3), "native_tdwg")
            self.assertEqual(classify_tdwg_range_status("BR", native_tdwg_codes={"TAS"}, introduced_tdwg_codes={"BZL"}, lat=-19.2, lon=-43.5), "introduced_tdwg_flagged")

            # Layer 4 SHA-256 byte dedup
            img_a, img_b = Path(tmp) / "a.jpg", Path(tmp) / "b.jpg"
            img_a.write_bytes(b"IDENTICAL_HERBARIUM_SCAN_BYTES")
            img_b.write_bytes(b"IDENTICAL_HERBARIUM_SCAN_BYTES")
            kept, dropped = dedup_by_image_sha256(
                [{"catalogNumber": "A1", "data_source": "GBIF"}, {"catalogNumber": "B1", "data_source": "JACQ"}],
                {"A1": img_a, "B1": img_b},
            )
            self.assertEqual(dropped, 1)
            self.assertEqual(len(kept), 1)
            self.assertEqual(kept[0]["image_sha256"], hashlib.sha256(b"IDENTICAL_HERBARIUM_SCAN_BYTES").hexdigest())

    def test_25_region_geographic_scope_filtering_label_matching_and_type_protection(self) -> None:
        self.assertEqual(len(GEOGRAPHIC_SCOPE_CATALOG), 25)
        scope_ids = [s.scope_id for s in GEOGRAPHIC_SCOPE_CATALOG]
        self.assertEqual(len(scope_ids), len(set(scope_ids)))
        self.assertTrue({"global", "north_america", "southeastern_us", "california_fp", "andes", "mediterranean", "cape_floristic", "madagascar", "himalaya_hengduan", "australia"}.issubset(scope_ids))

        # Continental & biogeographic enforcement on georeferenced records
        au_rec = {"countryCode": "AU", "stateProvince": "Tasmania", "decimalLatitude": -42.88, "decimalLongitude": 147.32}
        us_nc = {"countryCode": "US", "stateProvince": "North Carolina", "decimalLatitude": 35.5, "decimalLongitude": -80.2}
        us_ca = {"countryCode": "US", "stateProvince": "California", "decimalLatitude": 37.8, "decimalLongitude": -122.4}
        self.assertTrue(record_in_global_scope(au_rec, geographic_scope="australia"))
        self.assertFalse(record_in_global_scope(us_nc, geographic_scope="australia"))
        self.assertTrue(record_in_global_scope(us_nc, geographic_scope="southeastern_us"))
        self.assertFalse(record_in_global_scope(us_ca, geographic_scope="southeastern_us"))
        self.assertTrue(record_in_global_scope(us_ca, geographic_scope="california_fp"))

        # Ungeoreferenced sheets: retain when label country/state matches scope; drop when off-region or blank
        ungeo_nc = {"countryCode": "US", "stateProvince": "NC", "decimalLatitude": None, "decimalLongitude": None}
        ungeo_ca = {"countryCode": "US", "stateProvince": "CA", "decimalLatitude": None, "decimalLongitude": None}
        ungeo_blank = {"countryCode": "", "stateProvince": "", "decimalLatitude": None, "decimalLongitude": None}
        self.assertTrue(record_in_global_scope(ungeo_nc, geographic_scope="southeastern_us"))
        self.assertFalse(record_in_global_scope(ungeo_ca, geographic_scope="southeastern_us"))
        self.assertFalse(record_in_global_scope(ungeo_blank, geographic_scope="australia"))
        self.assertTrue(record_in_global_scope({"country": "Australia", "decimalLatitude": None, "decimalLongitude": None}, geographic_scope="australia"))

        # Nomenclatural Types are always protected as morphometric anchors even outside the regional filter
        off_type = {"countryCode": "ID", "typeStatus": "HOLOTYPE", "decimalLatitude": -6.9, "decimalLongitude": 107.6}
        self.assertTrue(record_in_global_scope(off_type, geographic_scope="southeastern_us", countries=["US"]))

        # GBIF query pushdown sends continent & geometry for regional scopes
        q_reg = HarvestQuery(taxa=["Quercus alba"], target_genus="Quercus", geographic_scope="southeastern_us", states_provinces=["North Carolina"])
        gbif_p = _gbif_params("Quercus alba", q_reg, limit=100, offset=0)
        self.assertEqual(gbif_p.get("continent"), "NORTH_AMERICA")
        self.assertEqual(gbif_p.get("stateProvince"), "North Carolina")
        self.assertIn("POLYGON((", str(gbif_p.get("geometry") or ""))
