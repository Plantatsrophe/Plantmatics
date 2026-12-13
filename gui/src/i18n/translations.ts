import type { LocaleCode } from "../types/plantmatics";
import { CORE_TRANSLATIONS, type CoreTranslationKey } from "./localeCore";
import { STUDIO_TRANSLATIONS, type StudioTranslationKey } from "./localeStudios";

export type TranslationKey = CoreTranslationKey | StudioTranslationKey;

export const SUPPORTED_LOCALES: readonly LocaleCode[] = ["en", "es", "pt", "fr", "zh"] as const;

export const TRANSLATIONS: Record<LocaleCode, Record<TranslationKey, string>> = {
  en: { ...CORE_TRANSLATIONS.en, ...STUDIO_TRANSLATIONS.en },
  es: { ...CORE_TRANSLATIONS.es, ...STUDIO_TRANSLATIONS.es },
  pt: { ...CORE_TRANSLATIONS.pt, ...STUDIO_TRANSLATIONS.pt },
  fr: { ...CORE_TRANSLATIONS.fr, ...STUDIO_TRANSLATIONS.fr },
  zh: { ...CORE_TRANSLATIONS.zh, ...STUDIO_TRANSLATIONS.zh },
};

export function tr(locale: LocaleCode, key: TranslationKey): string {
  return TRANSLATIONS[locale]?.[key] ?? TRANSLATIONS.en[key];
}
