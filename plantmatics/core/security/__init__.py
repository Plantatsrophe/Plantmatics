"""Local security primitives and encrypted API credential vault for Plantmatics 2.0."""

from plantmatics.core.security.credential_vault import (
    CredentialVault,
    CustomPortalEntry,
    CredentialStatus,
    get_default_vault,
    mask_secret,
    sanitize_secrets_in_text,
)

__all__ = (
    "CredentialVault",
    "CustomPortalEntry",
    "CredentialStatus",
    "get_default_vault",
    "mask_secret",
    "sanitize_secrets_in_text",
)
