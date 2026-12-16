/** ISO 7064 11-2 (Mod 11-2) ORCID iD validation & formatting utility. */

export interface OrcidValidationResult {
  empty: boolean;
  valid: boolean;
  formatted: string;
  message: string;
}

export function validateOrcid(raw: string): OrcidValidationResult {
  const trimmed = String(raw || "").trim().replace(/^https?:\/\/orcid\.org\//i, "");
  if (!trimmed) {
    return { empty: true, valid: true, formatted: "", message: "" };
  }
  const compact = trimmed.replace(/[-\s]/g, "").toUpperCase();
  if (!/^\d{15}[\dX]$/.test(compact)) {
    return {
      empty: false,
      valid: false,
      formatted: trimmed,
      message: "Expected 16-digit ORCID format (0000-0000-0000-000X).",
    };
  }
  let total = 0;
  for (let i = 0; i < 15; i += 1) {
    total = (total + Number(compact[i])) * 2;
  }
  const remainder = total % 11;
  const result = (12 - remainder) % 11;
  const expected = result === 10 ? "X" : String(result);
  const formatted = `${compact.slice(0, 4)}-${compact.slice(4, 8)}-${compact.slice(8, 12)}-${compact.slice(12, 16)}`;
  if (compact[15] !== expected) {
    return {
      empty: false,
      valid: false,
      formatted,
      message: `Invalid ORCID checksum digit (expected ${expected}).`,
    };
  }
  return { empty: false, valid: true, formatted, message: "Valid ORCID iD" };
}
