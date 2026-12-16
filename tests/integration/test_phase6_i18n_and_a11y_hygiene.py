"""Phase 6 verification: 5-language i18n key parity, 12 bauplan labels, OS shortcuts, and WCAG focus/hook hygiene."""

from __future__ import annotations

import json
from pathlib import Path
import re
import unittest

PROJECT_ROOT = Path(__file__).resolve().parents[2]
GUI_SRC = PROJECT_ROOT / "gui" / "src"
LOCALES = ("en", "es", "pt", "fr", "zh")


def _extract_locale_keys(ts_text: str) -> dict[str, dict[str, str]]:
    """Parse flat Record<LocaleCode, Record<Key, string>> dictionaries in locale*.ts files."""
    out: dict[str, dict[str, str]] = {}
    for idx, loc in enumerate(LOCALES):
        start_match = re.search(rf"^\s{{2}}{loc}:\s*\{{", ts_text, re.MULTILINE)
        if start_match is None:
            raise AssertionError(f"Missing locale block `{loc}`")
        start = start_match.end()
        if idx + 1 < len(LOCALES):
            next_match = re.search(rf"^\s{{2}}{LOCALES[idx + 1]}:\s*\{{", ts_text[start:], re.MULTILINE)
            if next_match is None:
                raise AssertionError(f"Missing locale block `{LOCALES[idx + 1]}`")
            block = ts_text[start : start + next_match.start()]
        else:
            block = ts_text[start:]
        pairs = re.findall(r'^\s{4}([A-Za-z0-9_]+):\s*"([^"]*)"', block, re.MULTILINE)
        out[loc] = dict(pairs)
    return out


class TestPhase6I18nAndA11yHygiene(unittest.TestCase):
    """Verify 5-language i18n key parity, all 12 bauplans, OS shortcut helpers, and WCAG focus/hook hygiene."""

    def test_five_language_i18n_key_parity_and_non_empty_values(self) -> None:
        for fname in ("localeCore.ts", "localeStudios.ts", "localeShell.ts"):
            path = GUI_SRC / "i18n" / fname
            self.assertTrue(path.is_file(), f"Missing i18n file {fname}")
            parsed = _extract_locale_keys(path.read_text(encoding="utf-8"))
            en_keys = set(parsed["en"].keys())
            self.assertGreaterEqual(len(en_keys), 20, f"{fname} unexpectedly small ({len(en_keys)} keys)")
            for loc in LOCALES:
                self.assertEqual(set(parsed[loc].keys()), en_keys, f"{fname} locale `{loc}` key mismatch vs `en`")
                empty_keys = [k for k, v in parsed[loc].items() if not v.strip()]
                self.assertEqual(empty_keys, [], f"{fname} locale `{loc}` has empty values: {empty_keys}")

    def test_all_12_bauplan_labels_and_os_shortcut_formatters(self) -> None:
        fmt = (GUI_SRC / "utils" / "formatters.ts").read_text(encoding="utf-8")
        expected_bauplans = (
            "herb_rosette_cauline",
            "herb_cauline_only",
            "woody_simple_branch",
            "compound_leaf_eudicot",
            "graminoid_cyperoid_culm",
            "petaloid_geophyte_monocot",
            "lycophyte_monilophyte_frond",
            "gymnosperm_shoot_cone",
            "succulent_stem_cladode",
            "vine_liana_twiner",
            "aquatic_macrophyte",
            "epiphyte_parasite_reduced",
        )
        for bp in expected_bauplans:
            self.assertIn(f"{bp}:", fmt, f"Missing BAUPLAN_LABELS entry for {bp}")
        self.assertIn('status === "Confirmed_Species"', fmt)
        self.assertIn("export function formatShortcut(", fmt)
        self.assertIn("export function modKeyLabel(", fmt)

    def test_tauri_conf_nsis_languages_and_portrait_min_dimensions(self) -> None:
        conf = json.loads((PROJECT_ROOT / "gui" / "src-tauri" / "tauri.conf.json").read_text(encoding="utf-8"))
        win = conf["app"]["windows"][0]
        self.assertLessEqual(win["minWidth"], 720)
        self.assertLessEqual(win["minHeight"], 560)
        langs = conf["bundle"]["windows"]["nsis"]["languages"]
        for req in ("English", "Spanish", "PortugueseBR", "French", "SimpChinese"):
            self.assertIn(req, langs, f"Missing NSIS language {req}")

    def test_a11y_focus_scroll_and_hook_hygiene(self) -> None:
        app_tsx = (GUI_SRC / "App.tsx").read_text(encoding="utf-8")
        self.assertIn("document.documentElement.lang = locale", app_tsx)

        inspector = (GUI_SRC / "components" / "EvidenceInspector.tsx").read_text(encoding="utf-8")
        self.assertIn("doApproveRef.current()", inspector)
        self.assertIn('window.removeEventListener("keydown", onKey);\n  }, []);', inspector)

        drawer = (GUI_SRC / "components" / "CurationHistoryDrawer.tsx").read_text(encoding="utf-8")
        self.assertIn("FOCUSABLE_SEL", drawer)
        self.assertIn("prevFocusRef.current?.focus?.()", drawer)
        self.assertIn('formatShortcut("Mod+Z")', drawer)

        coach = (GUI_SRC / "components" / "CoachMarkOverlay.tsx").read_text(encoding="utf-8")
        self.assertIn("scrollIntoView", coach)
        self.assertIn('addEventListener("scroll"', coach)

        install_hook = (GUI_SRC / "hooks" / "useInstallManager.ts").read_text(encoding="utf-8")
        m = re.search(r"window\.setInterval\([\s\S]*?,\s*(\d+)\s*\)", install_hook)
        self.assertIsNotNone(m)
        assert m is not None
        self.assertGreaterEqual(int(m.group(1)), 500)

        native_upd = (PROJECT_ROOT / "gui" / "src-tauri" / "src" / "native_updater.rs").read_text(encoding="utf-8")
        self.assertIn('var_os("APPIMAGE").is_none()', native_upd)
        self.assertIn("InFlightGuard", native_upd)
        self.assertIn("get_native_update_progress", native_upd)

        upd_tab = (GUI_SRC / "components" / "SettingsUpdatesTab.tsx").read_text(encoding="utf-8")
        self.assertIn("nativeDownloading", upd_tab)
        self.assertIn("get_native_update_progress", upd_tab)


if __name__ == "__main__":
    unittest.main()
