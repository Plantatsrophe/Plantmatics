import type { LocaleCode } from "../types/plantmatics";

export type TranslationKey =
  | "appTitle"
  | "navWelcome"
  | "navWizard"
  | "navComposer"
  | "navHarvester"
  | "navBench"
  | "navMorphometrics"
  | "navEcology"
  | "navGenomics"
  | "navTriage"
  | "navPublication"
  | "navSidecar"
  | "commandPalette"
  | "themeDarkHybrid"
  | "themeDarkFull"
  | "themeLight"
  | "welcomeHero"
  | "welcomeSub"
  | "offlineTutorials"
  | "launchTutorial"
  | "goalRecipes"
  | "composerTitle"
  | "runJob"
  | "stageSettings"
  | "benchFilmstrip"
  | "benchInspector"
  | "whyVerdict"
  | "approveAction"
  | "reassignAction"
  | "caliperTool"
  | "maskOverlay"
  | "triageTitle"
  | "plate300Dpi"
  | "pubStudioTitle"
  | "readerMode"
  | "sidecarTitle"
  | "auditClean"
  | "auditNoisy"
  | "pluginHub"
  | "tutorialComplete"
  | "newStudy"
  | "recentStudies"
  | "cancelRun"
  | "inspectResults";

export const TRANSLATIONS: Record<LocaleCode, Record<TranslationKey, string>> = {
  en: {
    appTitle: "Plantmatics 2.0",
    navWelcome: "Welcome Hub",
    navWizard: "Authority Wizard",
    navComposer: "Composer",
    navHarvester: "Voucher Harvester",
    navBench: "Specimen Bench",
    navMorphometrics: "Morphometrics Studio",
    navEcology: "Ecology Studio",
    navGenomics: "Genomics Studio",
    navTriage: "Triage & Maps",
    navPublication: "Publication & Reader",
    navSidecar: "Sidecar Studio",
    commandPalette: "Command Palette (Ctrl+K)",
    themeDarkHybrid: "Dark + Paper Hybrid",
    themeDarkFull: "Full Dark Studio",
    themeLight: "Light Archival",
    welcomeHero: "Integrative Vascular-Plant Systematics Studio",
    welcomeSub: "Launch a 3-minute offline Sandbox Tutorial or select a Goal Recipe to configure the Modular Analysis Composer across any vascular plant clade.",
    offlineTutorials: "3-Minute Offline Sandbox Tutorials",
    launchTutorial: "Launch 3-Min Tour",
    goalRecipes: "Goal-Driven Workflow Recipes",
    composerTitle: "Modular Analysis Composer",
    runJob: "Launch Pipeline Job",
    stageSettings: "Stage Settings Drawer",
    benchFilmstrip: "Voucher Filmstrip",
    benchInspector: "Evidence Inspector",
    whyVerdict: "Why This Verdict?",
    approveAction: "Approve (A)",
    reassignAction: "Reassign (R)",
    caliperTool: "2-Click Caliper (C)",
    maskOverlay: "Mask Overlay (M)",
    triageTitle: "Integrative Triage & Linked Brushing",
    plate300Dpi: "300-DPI Publication Plate (P)",
    pubStudioTitle: "Publication, Conservation & Reviewer Reader Studio",
    readerMode: "Zero-Compute Reviewer Reader",
    sidecarTitle: "Few-Shot Organ Sidecar Studio & 4-Gate Validity Firewall",
    auditClean: "Run Calibrated Sidecar Audit",
    auditNoisy: "Test Noisy Synthetic Sidecar",
    pluginHub: "Community .pmplugin Hub",
    tutorialComplete: "Offline Sandbox Tutorial Completed",
    newStudy: "New Study",
    recentStudies: "Recent Studies",
    cancelRun: "Cancel Run",
    inspectResults: "Inspect Results",
  },
  es: {
    appTitle: "Plantmatics 2.0",
    navWelcome: "Inicio",
    navWizard: "Asistente Taxonómico",
    navComposer: "Compositor",
    navHarvester: "Cosechador Global",
    navBench: "Mesa de Especímenes",
    navMorphometrics: "Estudio Morfométrico",
    navEcology: "Estudio Ecológico",
    navGenomics: "Estudio Genómico",
    navTriage: "Triaje y Mapas",
    navPublication: "Publicación y Lector",
    navSidecar: "Estudio Sidecar",
    commandPalette: "Paleta de Comandos (Ctrl+K)",
    themeDarkHybrid: "Oscuro + Papel Híbrido",
    themeDarkFull: "Estudio Oscuro",
    themeLight: "Archivo Claro",
    welcomeHero: "Estudio Integrativo de Sistemática de Plantas Vasculares",
    welcomeSub: "Inicia un tutorial sin conexión de 3 minutos o elige una receta para configurar el Compositor Modular en cualquier clado vascular.",
    offlineTutorials: "Tutoriales Sandbox Sin Conexión (3 Min)",
    launchTutorial: "Iniciar Tour de 3 Min",
    goalRecipes: "Recetas de Flujo por Objetivo",
    composerTitle: "Compositor Modular de Análisis",
    runJob: "Ejecutar Pipeline",
    stageSettings: "Panel de Ajustes de Etapa",
    benchFilmstrip: "Tira de Vouchers",
    benchInspector: "Inspector de Evidencia",
    whyVerdict: "¿Por Qué Este Veredicto?",
    approveAction: "Aprobar (A)",
    reassignAction: "Reasignar (R)",
    caliperTool: "Calibrador 2-Clics (C)",
    maskOverlay: "Máscara (M)",
    triageTitle: "Triaje Integrativo y Selección Vinculada",
    plate300Dpi: "Lámina 300-DPI (P)",
    pubStudioTitle: "Estudio de Publicación, Conservación y Revisión",
    readerMode: "Lector Sin Cómputo para Revisores",
    sidecarTitle: "Estudio de Sidecars y Auditoría de 4 Compuertas",
    auditClean: "Auditar Sidecar Calibrado",
    auditNoisy: "Probar Sidecar Sintético Ruidoso",
    pluginHub: "Centro Comunitario .pmplugin",
    tutorialComplete: "Tutorial Sin Conexión Completado",
    newStudy: "Nuevo Estudio",
    recentStudies: "Estudios Recientes",
    cancelRun: "Cancelar",
    inspectResults: "Inspeccionar Resultados",
  },
  pt: {
    appTitle: "Plantmatics 2.0",
    navWelcome: "Início",
    navWizard: "Assistente de Autoridade",
    navComposer: "Compositor",
    navHarvester: "Coletor Global",
    navBench: "Bancada de Espécimes",
    navMorphometrics: "Estúdio Morfométrico",
    navEcology: "Estúdio Ecológico",
    navGenomics: "Estúdio Genômico",
    navTriage: "Triagem e Mapas",
    navPublication: "Publicação e Leitor",
    navSidecar: "Estúdio Sidecar",
    commandPalette: "Paleta de Comandos (Ctrl+K)",
    themeDarkHybrid: "Escuro + Papel Híbrido",
    themeDarkFull: "Estúdio Escuro",
    themeLight: "Arquivo Claro",
    welcomeHero: "Estúdio Integrativo de Sistemática de Plantas Vasculares",
    welcomeSub: "Inicie um tutorial offline de 3 minutos ou escolha uma receita para configurar o Compositor Modular em qualquer clado vascular.",
    offlineTutorials: "Tutoriais Sandbox Offline (3 Min)",
    launchTutorial: "Iniciar Tour de 3 Min",
    goalRecipes: "Receitas Orientadas a Objetivos",
    composerTitle: "Compositor Modular de Análise",
    runJob: "Executar Pipeline",
    stageSettings: "Configurações da Etapa",
    benchFilmstrip: "Lista de Vouchers",
    benchInspector: "Inspetor de Evidências",
    whyVerdict: "Por Que Este Veredito?",
    approveAction: "Aprovar (A)",
    reassignAction: "Reatribuir (R)",
    caliperTool: "Paquímetro 2-Cliques (C)",
    maskOverlay: "Máscara (M)",
    triageTitle: "Triagem Integrativa e Brushing Vinculado",
    plate300Dpi: "Prancha 300-DPI (P)",
    pubStudioTitle: "Estúdio de Publicação, Conservação e Revisão",
    readerMode: "Leitor Sem Cálculo para Revisores",
    sidecarTitle: "Estúdio de Sidecars e Auditoria de 4 Portões",
    auditClean: "Auditar Sidecar Calibrado",
    auditNoisy: "Testar Sidecar Sintético Ruidoso",
    pluginHub: "Hub Comunitário .pmplugin",
    tutorialComplete: "Tutorial Offline Concluído",
    newStudy: "Novo Estudo",
    recentStudies: "Estudos Recentes",
    cancelRun: "Cancelar",
    inspectResults: "Inspecionar Resultados",
  },
  fr: {
    appTitle: "Plantmatics 2.0",
    navWelcome: "Accueil",
    navWizard: "Assistant d'Autorité",
    navComposer: "Compositeur",
    navHarvester: "Moissonneur Global",
    navBench: "Banc de Spécimens",
    navMorphometrics: "Studio Morphométrie",
    navEcology: "Studio Écologie",
    navGenomics: "Studio Génomique",
    navTriage: "Tri & Cartes",
    navPublication: "Publication & Lecteur",
    navSidecar: "Studio Sidecar",
    commandPalette: "Palette de Commandes (Ctrl+K)",
    themeDarkHybrid: "Sombre + Papier Hybride",
    themeDarkFull: "Studio Sombre",
    themeLight: "Archive Claire",
    welcomeHero: "Studio Intégratif de Systématique des Plantes Vasculaires",
    welcomeSub: "Lancez un tutoriel hors ligne de 3 minutes ou choisissez une recette pour configurer le Compositeur Modulaire sur tout clade vasculaire.",
    offlineTutorials: "Tutoriels Sandbox Hors Ligne (3 Min)",
    launchTutorial: "Démarrer le Tour 3 Min",
    goalRecipes: "Recettes par Objectif",
    composerTitle: "Compositeur Modulaire d'Analyse",
    runJob: "Lancer le Pipeline",
    stageSettings: "Paramètres de l'Étape",
    benchFilmstrip: "Pellicule de Vouchers",
    benchInspector: "Inspecteur de Preuves",
    whyVerdict: "Pourquoi Ce Verdict ?",
    approveAction: "Approuver (A)",
    reassignAction: "Réassigner (R)",
    caliperTool: "Pied à Coulisse 2-Clics (C)",
    maskOverlay: "Masque (M)",
    triageTitle: "Tri Intégratif & Sélection Liée",
    plate300Dpi: "Planche 300-DPI (P)",
    pubStudioTitle: "Studio de Publication, Conservation & Lecteur",
    readerMode: "Lecteur Sans Calcul pour Relecteurs",
    sidecarTitle: "Studio Sidecar & Pare-feu de Validité 4 Portes",
    auditClean: "Auditer Sidecar Calibré",
    auditNoisy: "Tester Sidecar Synthétique Bruité",
    pluginHub: "Hub Communautaire .pmplugin",
    tutorialComplete: "Tutoriel Hors Ligne Terminé",
    newStudy: "Nouvelle Étude",
    recentStudies: "Études Récentes",
    cancelRun: "Annuler",
    inspectResults: "Inspecter les Résultats",
  },
};

export function tr(locale: LocaleCode, key: TranslationKey): string {
  return TRANSLATIONS[locale]?.[key] ?? TRANSLATIONS.en[key];
}
