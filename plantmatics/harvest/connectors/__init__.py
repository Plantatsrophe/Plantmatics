"""Global digital herbarium connector registry, smart routing, and multi-portal adapters."""

from plantmatics.harvest.connectors.portal_registry import (
    LIVING_ATLAS_PRESETS,
    PORTAL_CATALOG,
    SYMBIOTA_PORTAL_PRESETS,
    PortalDefinition,
    get_portal_definition,
    list_portals_with_status,
    resolve_smart_portals_for_scope,
    test_portal_credential,
)

__all__ = (
    "LIVING_ATLAS_PRESETS",
    "PORTAL_CATALOG",
    "SYMBIOTA_PORTAL_PRESETS",
    "PortalDefinition",
    "get_portal_definition",
    "list_portals_with_status",
    "resolve_smart_portals_for_scope",
    "test_portal_credential",
)
