import type { LocaleCode } from "../types/plantmatics";

export type ShellTranslationKey =
  | "secOverview"
  | "secIntake"
  | "secLabs"
  | "secRunDelimit"
  | "secPublishExtend"
  | "navDownloads"
  | "navHelpBugs"
  | "navSettings"
  | "statusReady"
  | "statusOffline"
  | "searchPlaceholder"
  | "activityLabel"
  | "settingsTitle"
  | "settingsSub"
  | "tabAppearance"
  | "tabProject"
  | "tabConnections"
  | "tabAnalysis"
  | "tabCurator"
  | "tabCompute"
  | "tabUpdates"
  | "studioThemeHeading"
  | "interfaceLanguage"
  | "undoLast"
  | "closeLabel";

export const SHELL_TRANSLATIONS: Record<LocaleCode, Record<ShellTranslationKey, string>> = {
  en: {
    secOverview: "Overview",
    secIntake: "1. Intake & Curation",
    secLabs: "2. Evidence Labs (Optional)",
    secRunDelimit: "3. Run & Delimit",
    secPublishExtend: "4. Publish & Extend",
    navDownloads: "Downloads",
    navHelpBugs: "Help & Bugs",
    navSettings: "Settings",
    statusReady: "Ready",
    statusOffline: "Offline",
    searchPlaceholder: "Search workspaces, tutorials, tools...",
    activityLabel: "Activity",
    settingsTitle: "Settings",
    settingsSub: "All appearance, clade, scientific guardrail, curator, and compute preferences",
    tabAppearance: "Appearance & Language",
    tabProject: "Project & Authority",
    tabConnections: "Portals & API Keys",
    tabAnalysis: "Analysis & Guardrails",
    tabCurator: "Curator & Vault",
    tabCompute: "Compute & HPC",
    tabUpdates: "Updates",
    studioThemeHeading: "Studio Surface Theme",
    interfaceLanguage: "Interface Language",
    undoLast: "Undo Last",
    closeLabel: "Close",
  },
  es: {
    secOverview: "Resumen",
    secIntake: "1. Ingreso y Curación",
    secLabs: "2. Laboratorios (Opcional)",
    secRunDelimit: "3. Ejecutar y Delimitar",
    secPublishExtend: "4. Publicar y Extender",
    navDownloads: "Descargas",
    navHelpBugs: "Ayuda y Errores",
    navSettings: "Configuración",
    statusReady: "Listo",
    statusOffline: "Sin conexión",
    searchPlaceholder: "Buscar espacios, tutoriales, herramientas...",
    activityLabel: "Actividad",
    settingsTitle: "Configuración",
    settingsSub: "Preferencias de apariencia, clado, resguardos científicos, curador y cómputo",
    tabAppearance: "Apariencia e Idioma",
    tabProject: "Proyecto y Autoridad",
    tabConnections: "Portales y Claves API",
    tabAnalysis: "Análisis y Resguardos",
    tabCurator: "Curador y Bóveda",
    tabCompute: "Cómputo y HPC",
    tabUpdates: "Actualizaciones",
    studioThemeHeading: "Tema del Estudio",
    interfaceLanguage: "Idioma de la Interfaz",
    undoLast: "Deshacer Último",
    closeLabel: "Cerrar",
  },
  pt: {
    secOverview: "Visão Geral",
    secIntake: "1. Entrada e Curadoria",
    secLabs: "2. Laboratórios (Opcional)",
    secRunDelimit: "3. Executar e Delimitar",
    secPublishExtend: "4. Publicar e Estender",
    navDownloads: "Downloads",
    navHelpBugs: "Ajuda e Erros",
    navSettings: "Configurações",
    statusReady: "Pronto",
    statusOffline: "Offline",
    searchPlaceholder: "Buscar espaços, tutoriais, ferramentas...",
    activityLabel: "Atividade",
    settingsTitle: "Configurações",
    settingsSub: "Preferências de aparência, clado, salvaguardas científicas, curador e computação",
    tabAppearance: "Aparência e Idioma",
    tabProject: "Projeto e Autoridade",
    tabConnections: "Portais e Chaves API",
    tabAnalysis: "Análises e Salvaguardas",
    tabCurator: "Curador e Cofre",
    tabCompute: "Computação e HPC",
    tabUpdates: "Atualizações",
    studioThemeHeading: "Tema da Interface",
    interfaceLanguage: "Idioma da Interface",
    undoLast: "Desfazer Último",
    closeLabel: "Fechar",
  },
  fr: {
    secOverview: "Aperçu",
    secIntake: "1. Collecte & Curation",
    secLabs: "2. Labos de Preuves (Optionnel)",
    secRunDelimit: "3. Exécuter & Délimiter",
    secPublishExtend: "4. Publier & Étendre",
    navDownloads: "Téléchargements",
    navHelpBugs: "Aide & Bogues",
    navSettings: "Paramètres",
    statusReady: "Prêt",
    statusOffline: "Hors ligne",
    searchPlaceholder: "Rechercher espaces, tutoriels, outils...",
    activityLabel: "Activité",
    settingsTitle: "Paramètres",
    settingsSub: "Préférences d'apparence, clade, garde-fous scientifiques, conservateur et calcul",
    tabAppearance: "Apparence & Langue",
    tabProject: "Projet & Autorité",
    tabConnections: "Portails & Clés API",
    tabAnalysis: "Analyses & Garde-fous",
    tabCurator: "Conservateur & Coffre",
    tabCompute: "Calcul & HPC",
    tabUpdates: "Mises à jour",
    studioThemeHeading: "Thème du Studio",
    interfaceLanguage: "Langue de l'Interface",
    undoLast: "Annuler le Dernier",
    closeLabel: "Fermer",
  },
  zh: {
    secOverview: "概览",
    secIntake: "1. 标本采集与策展",
    secLabs: "2. 证据实验室（可选）",
    secRunDelimit: "3. 运行与物种界定",
    secPublishExtend: "4. 发表与扩展",
    navDownloads: "下载中心",
    navHelpBugs: "帮助与反馈",
    navSettings: "设置",
    statusReady: "就绪",
    statusOffline: "离线",
    searchPlaceholder: "搜索工作区、教程、工具...",
    activityLabel: "活动",
    settingsTitle: "设置",
    settingsSub: "外观、类群、科学护栏、策展人身份与硬件计算偏好设置",
    tabAppearance: "外观与语言",
    tabProject: "研究项目与权威",
    tabConnections: "门户与 API 密钥",
    tabAnalysis: "分析与护栏",
    tabCurator: "策展人与保险库",
    tabCompute: "计算与 HPC",
    tabUpdates: "软件更新",
    studioThemeHeading: "工作室界面主题",
    interfaceLanguage: "界面语言",
    undoLast: "撤销上一步",
    closeLabel: "关闭",
  },
};
