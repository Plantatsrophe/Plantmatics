import type { LocaleCode } from "../types/plantmatics";

export type StudioTranslationKey =
  | "returnToComposer"
  | "harvesterTitle"
  | "harvesterSub"
  | "harvesterApiVault"
  | "harvesterDryRun"
  | "harvesterRunPreview"
  | "harvesterTabPortals"
  | "harvesterTabScope"
  | "harvesterTabQueue"
  | "morphTitle"
  | "morphSub"
  | "morphLoadExample"
  | "morphTabIntake"
  | "morphTabBauplan"
  | "morphTabAnalyses"
  | "ecoTitle"
  | "ecoSub"
  | "ecoLoadExample"
  | "ecoTabLayers"
  | "ecoTabHygiene"
  | "ecoTabAnalyses"
  | "genoTitle"
  | "genoSub"
  | "genoLoadExample"
  | "genoTabIntake"
  | "genoTabSamples"
  | "genoTabAnalyses"
  | "synthTitle"
  | "synthReevaluate"
  | "synthCustomizePlate"
  | "synthScenarioLabel"
  | "synthEvoModeLabel"
  | "plateCustomizerTitle"
  | "plateExportPng"
  | "plateExportSvg"
  | "plateExportTiff"
  | "plateExportData"
  | "hpcExporterTitle"
  | "hpcExporterSub"
  | "hpcExportBtn";

export const STUDIO_TRANSLATIONS: Record<LocaleCode, Record<StudioTranslationKey, string>> = {
  en: {
    returnToComposer: "Return to Composer",
    harvesterTitle: "Global Voucher Harvester",
    harvesterSub: "Download vouchered herbarium sheets for any vascular plant worldwide across 9 keyless networks plus optional free-key portals.",
    harvesterApiVault: "API Key Vault",
    harvesterDryRun: "Dry-Run Estimate",
    harvesterRunPreview: "Preview Multi-Portal Harvest",
    harvesterTabPortals: "1. Taxon & Global Portals",
    harvesterTabScope: "2. Scope, Quality & Dedup",
    harvesterTabQueue: "3. Harvest Queue & Preview",
    morphTitle: "Morphometrics Studio",
    morphSub: "Import herbarium sheets, dissecting-scope micro-organs, binary masks, 2D/3D landmarks (.tps/.nts/CSV), or mixed continuous and discrete trait tables (CSV/NEXUS) across all 12 vascular-plant growth habits.",
    morphLoadExample: "Load Multi-Modal Example",
    morphTabIntake: "1. Import & Scale Audit",
    morphTabBauplan: "2. Growth Habit, Homology & MFA",
    morphTabAnalyses: "3. Choose Analyses",
    ecoTitle: "Ecology Studio",
    ecoSub: "Import spatial rasters (GeoTIFF, NetCDF, ASC), vectors (GPKG, SHP, GeoJSON), GPS/occurrences (GPX, KML, DwC-A, CSV), or in-situ field lab tables and choose exact Step 05 analyses.",
    ecoLoadExample: "Load Multi-Source Example",
    ecoTabLayers: "1. Layers & Field Tables",
    ecoTabHygiene: "2. Hygiene, Spatial M & Soils",
    ecoTabAnalyses: "3. Choose Analyses",
    genoTitle: "Genomics Studio",
    genoSub: "Import any combination of genetic formats (VCF/BCF, PLINK, STRUCTURE, GenePop, DArTseq, FASTA/PHYLIP/NEXUS/GenBank, Sanger .ab1, trees, SSR/AFLP, .Q, cytology, or FASTQ/BAM) and choose the exact analyses to run.",
    genoLoadExample: "Load Multi-Format Example",
    genoTabIntake: "1. Import & Inspect",
    genoTabSamples: "2. Sample & Voucher Map",
    genoTabAnalyses: "3. Choose Analyses",
    synthTitle: "Adaptive Step 07 Synthesis & Putative Novel Taxa Adjudicator",
    synthReevaluate: "Re-Evaluate Synthesis",
    synthCustomizePlate: "Customize 300-DPI Plate",
    synthScenarioLabel: "Evidence Scope / Global Test Scenario",
    synthEvoModeLabel: "Evolutionary Delimitation Mode",
    plateCustomizerTitle: "Adaptive 300-DPI Plate Customizer & Journal Export Studio",
    plateExportPng: "Export 300-DPI PNG",
    plateExportSvg: "Export SVG",
    plateExportTiff: "Export 300-DPI TIFF",
    plateExportData: "Export Plot Data (CSV + JSON)",
    hpcExporterTitle: "One-Click HPC Cluster Batch Exporter (SLURM & PBS)",
    hpcExporterSub: "Generate ready-to-submit cluster batch scripts and a portable study manifest for 10,000+ scans or raw FASTQ jobs.",
    hpcExportBtn: "Export HPC Batch Scripts",
  },
  es: {
    returnToComposer: "Volver al Compositor",
    harvesterTitle: "Cosechador Global de Vouchers",
    harvesterSub: "Descarga pliegos de herbario de cualquier planta vascular en 9 redes globales sin clave más portales opcionales.",
    harvesterApiVault: "Bóveda de Claves API",
    harvesterDryRun: "Estimación Simulada",
    harvesterRunPreview: "Previsualizar Cosecha Multiportal",
    harvesterTabPortals: "1. Taxón y Portales Globales",
    harvesterTabScope: "2. Alcance, Calidad y Dedup",
    harvesterTabQueue: "3. Cola de Cosecha y Vista Previa",
    morphTitle: "Estudio Morfométrico",
    morphSub: "Importa pliegos de herbario, micro-órganos, máscaras, hitos 2D/3D (.tps/.nts/CSV) o matrices mixtas continuas y discretas en los 12 hábitos vasculares.",
    morphLoadExample: "Cargar Ejemplo Multimodal",
    morphTabIntake: "1. Importar y Auditar Escala",
    morphTabBauplan: "2. Hábito, Homología y MFA",
    morphTabAnalyses: "3. Elegir Análisis",
    ecoTitle: "Estudio Ecológico",
    ecoSub: "Importa rásteres espaciales (GeoTIFF, NetCDF, ASC), vectores (GPKG, SHP, GeoJSON), registros GPS/DwC-A o tablas de campo y elige los análisis del Paso 05.",
    ecoLoadExample: "Cargar Ejemplo Multifuent",
    ecoTabLayers: "1. Capas y Tablas de Campo",
    ecoTabHygiene: "2. Higiene, M Espacial y Suelos",
    ecoTabAnalyses: "3. Elegir Análisis",
    genoTitle: "Estudio Genómico",
    genoSub: "Importa cualquier formato genético (VCF/BCF, PLINK, STRUCTURE, FASTA/NEXUS, Sanger .ab1, árboles, SSR/AFLP, citología o FASTQ/BAM) y elige tus análisis.",
    genoLoadExample: "Cargar Ejemplo Multiformato",
    genoTabIntake: "1. Importar e Inspeccionar",
    genoTabSamples: "2. Mapa de Muestras y Vouchers",
    genoTabAnalyses: "3. Elegir Análisis",
    synthTitle: "Síntesis Adaptativa Paso 07 y Evaluador de Taxones Nuevos",
    synthReevaluate: "Reevaluar Síntesis",
    synthCustomizePlate: "Personalizar Lámina 300-DPI",
    synthScenarioLabel: "Alcance de Evidencia / Escenario Global",
    synthEvoModeLabel: "Modo de Delimitación Evolutiva",
    plateCustomizerTitle: "Personalizador de Láminas 300-DPI y Exportación Editorial",
    plateExportPng: "Exportar PNG 300-DPI",
    plateExportSvg: "Exportar SVG",
    plateExportTiff: "Exportar TIFF 300-DPI",
    plateExportData: "Exportar Datos (CSV + JSON)",
    hpcExporterTitle: "Exportador HPC de Un Clic (SLURM y PBS)",
    hpcExporterSub: "Genera scripts listos para clúster y un manifiesto portátil para más de 10,000 pliegos o corridas FASTQ.",
    hpcExportBtn: "Exportar Scripts HPC",
  },
  pt: {
    returnToComposer: "Voltar ao Compositor",
    harvesterTitle: "Coletor Global de Vouchers",
    harvesterSub: "Baixe exsicatas de qualquer planta vascular em 9 redes globais sem chave e portais opcionais gratuitos.",
    harvesterApiVault: "Cofre de Chaves API",
    harvesterDryRun: "Estimativa Simulada",
    harvesterRunPreview: "Prévia da Coleta Multiportal",
    harvesterTabPortals: "1. Táxon e Portais Globais",
    harvesterTabScope: "2. Escopo, Qualidade e Dedup",
    harvesterTabQueue: "3. Fila de Coleta e Prévia",
    morphTitle: "Estúdio Morfométrico",
    morphSub: "Importe exsicatas, micro-órgãos, máscaras, marcos 2D/3D (.tps/.nts/CSV) ou tabelas mistas contínuas e discretas nos 12 hábitos vasculares.",
    morphLoadExample: "Carregar Exemplo Multimodal",
    morphTabIntake: "1. Importar e Auditar Escala",
    morphTabBauplan: "2. Hábito, Homologia e MFA",
    morphTabAnalyses: "3. Escolher Análises",
    ecoTitle: "Estúdio Ecológico",
    ecoSub: "Importe rasters (GeoTIFF, NetCDF, ASC), vetores (GPKG, SHP, GeoJSON), registros GPS/DwC-A ou tabelas de campo e selecione análises do Passo 05.",
    ecoLoadExample: "Carregar Exemplo Multifonte",
    ecoTabLayers: "1. Camadas e Tabelas de Campo",
    ecoTabHygiene: "2. Higiene, M Espacial e Solos",
    ecoTabAnalyses: "3. Escolher Análises",
    genoTitle: "Estúdio Genômico",
    genoSub: "Importe qualquer formato genético (VCF/BCF, PLINK, STRUCTURE, FASTA/NEXUS, Sanger .ab1, árvores, SSR/AFLP, citologia ou FASTQ/BAM) e escolha as análises.",
    genoLoadExample: "Carregar Exemplo Multiformato",
    genoTabIntake: "1. Importar e Inspecionar",
    genoTabSamples: "2. Mapa de Amostras e Vouchers",
    genoTabAnalyses: "3. Escolher Análises",
    synthTitle: "Síntese Adaptativa Passo 07 e Avaliador de Novos Táxons",
    synthReevaluate: "Reavaliar Síntese",
    synthCustomizePlate: "Personalizar Prancha 300-DPI",
    synthScenarioLabel: "Escopo de Evidências / Cenário Global",
    synthEvoModeLabel: "Modo de Delimitação Evolutiva",
    plateCustomizerTitle: "Personalizador de Pranchas 300-DPI e Exportação",
    plateExportPng: "Exportar PNG 300-DPI",
    plateExportSvg: "Exportar SVG",
    plateExportTiff: "Exportar TIFF 300-DPI",
    plateExportData: "Exportar Dados (CSV + JSON)",
    hpcExporterTitle: "Exportador HPC em Um Clique (SLURM e PBS)",
    hpcExporterSub: "Gere scripts prontos para cluster e manifesto portátil para mais de 10.000 exsicatas ou fluxos FASTQ.",
    hpcExportBtn: "Exportar Scripts HPC",
  },
  fr: {
    returnToComposer: "Retour au Compositeur",
    harvesterTitle: "Moissonneur Global de Vouchers",
    harvesterSub: "Téléchargez des planches d'herbier de toute plante vasculaire sur 9 réseaux sans clé et des portails optionnels.",
    harvesterApiVault: "Coffre de Clés API",
    harvesterDryRun: "Estimation à Blanc",
    harvesterRunPreview: "Aperçu de Moisson Multi-Portails",
    harvesterTabPortals: "1. Taxon et Portails Globaux",
    harvesterTabScope: "2. Portée, Qualité et Dédup",
    harvesterTabQueue: "3. File d'Attente et Aperçu",
    morphTitle: "Studio Morphométrie",
    morphSub: "Importez planches d'herbier, micro-organes, masques, repères 2D/3D (.tps/.nts/CSV) ou tables mixtes sur les 12 ports vasculaires.",
    morphLoadExample: "Charger Exemple Multimodal",
    morphTabIntake: "1. Import et Audit d'Échelle",
    morphTabBauplan: "2. Port, Homologie et AFM",
    morphTabAnalyses: "3. Choisir les Analyses",
    ecoTitle: "Studio Écologie",
    ecoSub: "Importez rasters (GeoTIFF, NetCDF, ASC), vecteurs (GPKG, SHP, GeoJSON), GPS/DwC-A ou tables de terrain et choisissez les analyses Étape 05.",
    ecoLoadExample: "Charger Exemple Multi-Sources",
    ecoTabLayers: "1. Couches et Tables Terrain",
    ecoTabHygiene: "2. Hygiène, Zone M et Sols",
    ecoTabAnalyses: "3. Choisir les Analyses",
    genoTitle: "Studio Génomique",
    genoSub: "Importez tout format génétique (VCF/BCF, PLINK, STRUCTURE, FASTA/NEXUS, Sanger .ab1, arbres, SSR/AFLP, cytologie ou FASTQ/BAM) et choisissez vos analyses.",
    genoLoadExample: "Charger Exemple Multi-Formats",
    genoTabIntake: "1. Importer et Inspecter",
    genoTabSamples: "2. Carte Échantillons & Vouchers",
    genoTabAnalyses: "3. Choisir les Analyses",
    synthTitle: "Synthèse Adaptative Étape 07 & Évaluateur de Taxons Nouveaux",
    synthReevaluate: "Réévaluer la Synthèse",
    synthCustomizePlate: "Personnaliser Planche 300-DPI",
    synthScenarioLabel: "Portée des Preuves / Scénario Global",
    synthEvoModeLabel: "Mode de Délimitation Évolutive",
    plateCustomizerTitle: "Personnalisateur de Planches 300-DPI & Export Revue",
    plateExportPng: "Exporter PNG 300-DPI",
    plateExportSvg: "Exporter SVG",
    plateExportTiff: "Exporter TIFF 300-DPI",
    plateExportData: "Exporter Données (CSV + JSON)",
    hpcExporterTitle: "Exportateur Cluster HPC Un Clic (SLURM & PBS)",
    hpcExporterSub: "Générez des scripts batch prêts à soumettre et un manifeste portable pour 10 000+ planches ou FASTQ.",
    hpcExportBtn: "Exporter Scripts HPC",
  },
  zh: {
    returnToComposer: "返回编排器",
    harvesterTitle: "全球凭证标本采集器",
    harvesterSub: "跨 9 个免密钥全球标本馆网络及可选免费密钥门户下载任意维管植物的凭证标本图像。",
    harvesterApiVault: "API 密钥保险库",
    harvesterDryRun: "试运行估算",
    harvesterRunPreview: "预览多门户采集",
    harvesterTabPortals: "1. 分类群与全球门户",
    harvesterTabScope: "2. 范围、质量与去重",
    harvesterTabQueue: "3. 采集队列与预览",
    morphTitle: "形态计量工作室",
    morphSub: "导入标本扫描图、解剖镜微器官、二值掩膜、2D/3D 地标点 (.tps/.nts/CSV) 或混合连续/离散性状表，全面适配 12 种维管植物生活型。",
    morphLoadExample: "加载多模态示例",
    morphTabIntake: "1. 导入与尺度审计",
    morphTabBauplan: "2. 生活型、同源与多因子分析",
    morphTabAnalyses: "3. 选择分析模块",
    ecoTitle: "生态分析工作室",
    ecoSub: "导入空间栅格 (GeoTIFF/NetCDF/ASC)、矢量 (GPKG/SHP/GeoJSON)、GPS/DwC-A 记录或野外实测表，并按需选择 Step 05 生态分析。",
    ecoLoadExample: "加载多源生态示例",
    ecoTabLayers: "1. 图层与野外数据表",
    ecoTabHygiene: "2. 坐标清洗、可达区 M 与土壤",
    ecoTabAnalyses: "3. 选择分析模块",
    genoTitle: "基因组工作室",
    genoSub: "导入任意遗传数据格式 (VCF/BCF、PLINK、STRUCTURE、FASTA/NEXUS、Sanger .ab1、系统发育树、SSR/AFLP、细胞学或 FASTQ/BAM) 并自由勾选分析流程。",
    genoLoadExample: "加载多格式遗传示例",
    genoTabIntake: "1. 导入与格式检测",
    genoTabSamples: "2. 样本与凭证映射",
    genoTabAnalyses: "3. 选择分析模块",
    synthTitle: "自适应 Step 07 综合整合与疑似新分类群裁决",
    synthReevaluate: "重新评估综合结果",
    synthCustomizePlate: "自定义 300-DPI 图版",
    synthScenarioLabel: "证据范围 / 全球测试场景",
    synthEvoModeLabel: "演化界定模式",
    plateCustomizerTitle: "自适应 300-DPI 图版定制与期刊导出工作室",
    plateExportPng: "导出 300-DPI PNG",
    plateExportSvg: "导出 SVG 矢量图",
    plateExportTiff: "导出 300-DPI TIFF",
    plateExportData: "导出绘图数据 (CSV + JSON)",
    hpcExporterTitle: "一键 HPC 集群批处理脚本导出 (SLURM 与 PBS)",
    hpcExporterSub: "为 10,000+ 标本或原始 FASTQ 任务生成可直接提交的集群脚本与可移植研究清单。",
    hpcExportBtn: "导出 HPC 批处理脚本",
  },
};
