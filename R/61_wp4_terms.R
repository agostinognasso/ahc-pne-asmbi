# =============================================================================
# analysis_rev1 — WP4 Step 61: termini candidati per area clinica
# =============================================================================
# Liste di partenza per la regola di pertinenza, da rivedere a mano. Per ogni area:
#   - descrittori MeSH candidati: tutti i descrittori major del corpus il cui nome
#     corrisponde all'espressione dell'area; quelli generici o di altre condizioni
#     sono proposti come esclusi, con il motivo;
#   - termini del titolo: dalla mappatura di V4, con i confini di parola, le varianti
#     britanniche e le sigle non ambigue; senza i termini generici.
# Per ogni candidato: articoli (2005-2024, 49 AHC) e accordo con l'altro canale
# (quota di articoli positivi anche nell'altro canale, tra quelli con MeSH major).
# La lista congelata e' data/pertinence_terms.csv: questo passo la crea dalla
# proposta solo se non esiste; dopo la revisione si modifica solo a mano.
# Lista del 29/09/2026: protesi d'anca, ginocchio e spalla unite in PROTESI;
# decisioni riga per riga nella colonna nota.
# Output: outputs/wp4/terms_candidates.csv (e, la prima volta, data/pertinence_terms.csv)
# =============================================================================

source("R/lib_wp4.R")

arts  <- readRDS(F_OA)
areas <- fread(F_AREAS)
ml    <- wp4_mesh_long(arts)
ti    <- wp4_norm(arts$TI)

# -----------------------------------------------------------------------------
# Descrittori MeSH: espressione dei candidati ed esclusioni per area
# -----------------------------------------------------------------------------
MESH_SEEDS <- tribble(
  ~area, ~candidati,
  "SCA", "MYOCARDIAL INFARCTION|ACUTE CORONARY SYNDROME|CORONARY INTERVENTION|ANGIOPLASTY|ANGINA, UNSTABLE|CORONARY THROMBOSIS|DRUG-ELUTING STENTS|NO-REFLOW|CORONARY OCCLUSION",
  "SCOMPENSO", "HEART FAILURE|CARDIAC OUTPUT, LOW|CARDIO-RENAL|CARDIOMYOPATHY, DILATED|VENTRICULAR DYSFUNCTION, LEFT|HEART-ASSIST|HEART TRANSPLANTATION|SHOCK, CARDIOGENIC",
  "ARTERIOPATIA", "PERIPHERAL ARTERIAL|PERIPHERAL VASCULAR|ARTERIAL OCCLUSIVE|INTERMITTENT CLAUDICATION|LIMB-THREATENING|LIMB SALVAGE|AMPUTATION|DIABETIC FOOT|^ISCHEMIA$|POPLITEAL ARTERY|FEMORAL ARTERY|ANKLE BRACHIAL",
  "BYPASS", "CORONARY ARTERY BYPASS|MAMMARY-CORONARY|CARDIOPULMONARY BYPASS",
  "EMBOLIA", "PULMONARY EMBOLISM|VENOUS THROMBOEMBOLISM|VENOUS THROMBOSIS|^THROMBOEMBOLISM$|VENA CAVA FILTERS",
  "ANEURISMA", "AORTIC ANEURYSM|ENDOLEAK|AORTIC RUPTURE|ENDOVASCULAR ANEURYSM|BLOOD VESSEL PROSTHESIS",
  "VALVOLE", "HEART VALVE|AORTIC VALVE|MITRAL VALVE|TRICUSPID VALVE|PULMONARY VALVE|TRANSCATHETER AORTIC VALVE|VALVULOPLASTY|BICUSPID",
  "ICTUS", "STROKE|BRAIN ISCHEMIA|CEREBRAL INFARCTION|BRAIN INFARCTION|INFARCTION, (MIDDLE|ANTERIOR|POSTERIOR) CEREBRAL|ISCHEMIC ATTACK, TRANSIENT|INTRACRANIAL EMBOLISM|INTRACRANIAL THROMBOSIS|THROMBECTOMY|CEREBROVASCULAR DISORDERS|BRAIN STEM INFARCTIONS",
  "COLECISTI", "CHOLECYST|CHOLELITHIASIS|GALLSTONES|GALLBLADDER|CHOLEDOCHOLITHIASIS",
  "FEMORE", "HIP FRACTURES|FEMORAL NECK FRACTURES|FEMORAL FRACTURES|INTERTROCHANTERIC|OSTEOPOROTIC FRACTURES|HIP INJURIES",
  "PROTESI", "ARTHROPLASTY, REPLACEMENT, (?:HIP|KNEE|SHOULDER)|(?:HIP|KNEE|SHOULDER) PROSTHESIS|OSTEOARTHRITIS, (?:HIP|KNEE)|(?:HIP|KNEE|SHOULDER) JOINT|ROTATOR CUFF",
  "TM_CERVELLO", "BRAIN NEOPLASMS|GLIOMA|GLIOBLASTOMA|ASTROCYTOMA|OLIGODENDROGLIOMA|MENINGIOMA|MENINGEAL NEOPLASMS|SUPRATENTORIAL NEOPLASMS|INFRATENTORIAL NEOPLASMS|CEREBELLAR NEOPLASMS|MEDULLOBLASTOMA|EPENDYMOMA|CRANIOTOMY|CENTRAL NERVOUS SYSTEM NEOPLASMS|NEUROECTODERMAL TUMORS",
  "TM_POLMONE", "LUNG NEOPLASMS|NON-SMALL-CELL LUNG|SMALL CELL LUNG|ADENOCARCINOMA OF LUNG|PNEUMONECTOMY|THORACIC SURGERY, VIDEO-ASSISTED|PULMONARY NODULE|PANCOAST|LUNG CARCINOMA",
  "TM_STOMACO", "STOMACH NEOPLASMS|GASTRECTOMY|ESOPHAGOGASTRIC JUNCTION",
  "TM_COLON", "COLONIC NEOPLASMS|COLORECTAL NEOPLASMS|SIGMOID NEOPLASMS|CECAL NEOPLASMS|ADENOMATOUS POLYPOSIS|COLECTOMY|COLONIC POLYPS",
  "TM_RETTO", "RECTAL NEOPLASMS|COLORECTAL NEOPLASMS|PROCTECTOMY|PROCTOCOLECTOMY",
  "TM_PROSTATA", "PROSTATIC NEOPLASMS|PROSTATECTOMY|PROSTATE-SPECIFIC ANTIGEN",
  "TM_RENE", "KIDNEY NEOPLASMS|CARCINOMA, RENAL CELL|WILMS TUMOR|NEPHRECTOMY",
  "TM_FEGATO", "LIVER NEOPLASMS|CARCINOMA, HEPATOCELLULAR|CHOLANGIOCARCINOMA|HEPATECTOMY|HEPATOBLASTOMA|BILE DUCT NEOPLASMS",
  "TM_MAMMELLA", "BREAST NEOPLASMS|BREAST CARCINOMA|CARCINOMA, DUCTAL, BREAST|CARCINOMA, LOBULAR|MASTECTOMY|MAMMAPLASTY|BREAST IMPLANT|MAMMOGRAPHY|TRIPLE NEGATIVE|HEREDITARY BREAST",
  "TM_PANCREAS", "PANCREATIC NEOPLASMS|CARCINOMA, PANCREATIC DUCTAL|PANCREATICODUODENECTOMY|PANCREATECTOMY|PANCREATIC FISTULA|PANCREATIC INTRADUCTAL|PANCREATIC CYST",
  "PARTO", "CESAREAN SECTION|DELIVERY, OBSTETRIC|LABOR, OBSTETRIC|LABOR, INDUCED|VAGINAL BIRTH AFTER CESAREAN|PUERPERAL|POSTPARTUM HEMORRHAGE|OBSTETRIC LABOR COMPLICATIONS|EXTRACTION, OBSTETRICAL|EPISIOTOMY|PARTURITION|LABOR STAGE|OBSTETRIC LABOR, PREMATURE|POSTPARTUM PERIOD|VACUUM EXTRACTION|TRIAL OF LABOR|ANALGESIA, OBSTETRICAL|NATURAL CHILDBIRTH",
  "BPCO", "PULMONARY DISEASE, CHRONIC OBSTRUCTIVE|EMPHYSEMA|BRONCHITIS, CHRONIC",
  "IRC", "RENAL INSUFFICIENCY|KIDNEY FAILURE|RENAL DIALYSIS|PERITONEAL DIALYSIS|HEMODIALYSIS|CHRONIC KIDNEY DISEASE|KIDNEY TRANSPLANTATION|RENAL REPLACEMENT")
stopifnot(setequal(MESH_SEEDS$area, unique(areas$area)))

# Descrittori esclusi, con il motivo (il primo motivo che corrisponde)
MESH_EXCL <- tribble(
  ~area, ~escludi, ~motivo,
  "SCA", "^ANGIOPLASTY$|^ANGIOPLASTY, BALLOON$|LASER", "angioplastica generica, anche periferica",
  "SCOMPENSO", "CARDIOMYOPATHY, DILATED", "cardiomiopatia: condizione diversa",
  "SCOMPENSO", "VENTRICULAR DYSFUNCTION", "disfunzione ventricolare: piu' ampia dello scompenso",
  "SCOMPENSO", "HEART-ASSIST|HEART TRANSPLANTATION", "terapie dello scompenso avanzato: ambito chirurgico distinto",
  "SCOMPENSO", "SHOCK, CARDIOGENIC", "shock cardiogeno: condizione acuta distinta",
  "ARTERIOPATIA", "^ISCHEMIA$", "generico",
  "ARTERIOPATIA", "^AMPUTATION", "amputazione: anche traumatica o oncologica",
  "ARTERIOPATIA", "DIABETIC FOOT", "piede diabetico: condizione diversa",
  "ARTERIOPATIA", "FEMORAL ARTERY|POPLITEAL ARTERY", "anatomia: anche accessi vascolari e aneurismi",
  "ARTERIOPATIA", "LIMB SALVAGE", "anche ortopedia oncologica",
  "ARTERIOPATIA", "ARTERIAL OCCLUSIVE", "generico (anche carotidi); accordo con il titolo 0.14",
  "BYPASS", "CARDIOPULMONARY BYPASS", "circolazione extracorporea: tutta la cardiochirurgia",
  "EMBOLIA", "VENOUS THROMBOSIS", "trombosi venosa profonda senza embolia",
  "EMBOLIA", "^THROMBOEMBOLISM$", "generico, anche arterioso",
  "ANEURISMA", "THORACIC", "aorta toracica",
  "ANEURISMA", "AORTIC RUPTURE", "generico",
  "ANEURISMA", "BLOOD VESSEL PROSTHESIS", "protesi vascolari: generico",
  "ANEURISMA", "^AORTIC ANEURYSM$", "generico, anche toracico; accordo con il titolo 0.06",
  "VALVOLE", "^BICUSPID$", "dente premolare",
  "ICTUS", "HEAT STROKE", "colpo di calore",
  "ICTUS", "STROKE VOLUME", "gittata sistolica",
  "ICTUS", "HEMORRHAGIC STROKE", "ictus emorragico",
  "ICTUS", "CEREBROVASCULAR DISORDERS", "generico",
  "ICTUS", "INTRACRANIAL THROMBOSIS", "anche trombosi venosa cerebrale",
  "COLECISTI", "NEOPLASMS", "tumore della colecisti",
  "COLECISTI", "CHOLECYSTOKININ", "ormone (colecistochinina)",
  "COLECISTI", "CHOLECYSTOGRAPHY|EMPTYING|^GALLBLADDER$", "anatomia, fisiologia o imaging: generico",
  "FEMORE", "^FEMORAL FRACTURES$", "tutte le fratture del femore",
  "FEMORE", "OSTEOPOROTIC FRACTURES", "generico, anche vertebre e polso",
  "FEMORE", "HIP INJURIES", "generico",
  "PROTESI", "HIP JOINT|KNEE JOINT|SHOULDER JOINT", "anatomia: generico",
  "PROTESI", "ROTATOR CUFF", "cuffia dei rotatori: chirurgia diversa",
  "TM_CERVELLO", "PARAGANGLIOMA", "paraganglioma: non cerebrale",
  "TM_CERVELLO", "PERIPHERAL", "tumori neuroectodermici periferici",
  "TM_CERVELLO", "^NEUROECTODERMAL TUMORS$", "generico",
  "TM_CERVELLO", "CENTRAL NERVOUS SYSTEM NEOPLASMS", "generico (anche midollo e linfomi); accordo con il titolo 0.08",
  "TM_POLMONE", "VIDEO-ASSISTED", "toracoscopia: anche indicazioni non oncologiche; accordo con il titolo 0.25",
  "TM_STOMACO", "GASTRECTOMY", "anche chirurgia bariatrica",
  "TM_STOMACO", "ESOPHAGOGASTRIC JUNCTION", "giunzione esofago-gastrica",
  "TM_COLON", "COLECTOMY", "anche malattie infiammatorie e diverticolite",
  "TM_COLON", "COLONIC POLYPS|ADENOMATOUS POLYPOSIS", "polipi e poliposi: prevenzione, non chirurgia del tumore",
  "TM_COLON", "PROCTOCOLECTOMY", "colite ulcerosa",
  "TM_RETTO", "PROCTOCOLECTOMY", "colite ulcerosa",
  "TM_RENE", "NEPHRECTOMY", "anche nefrectomia da donatore",
  "TM_RENE", "^GENES", "gene WT1: anche leucemie",
  "TM_FEGATO", "HEPATECTOMY", "anche epatectomia da donatore",
  "TM_FEGATO", "BILE DUCT NEOPLASMS", "vie biliari extraepatiche",
  "PARTO", "^PARTURITION$", "fisiologia: generico",
  "PARTO", "POSTPARTUM PERIOD", "generico",
  "PARTO", "PREMATURE", "parto pretermine: condizione diversa",
  "BPCO", "SUBCUTANEOUS EMPHYSEMA|MEDIASTINAL EMPHYSEMA", "enfisema non polmonare",
  "BPCO", "CHOLECYSTITIS", "colecistite enfisematosa",
  "IRC", "^RENAL INSUFFICIENCY$", "generico, anche acuta",
  "IRC", "KIDNEY TRANSPLANTATION", "trapianto: ambito chirurgico distinto",
  "IRC", "RENAL REPLACEMENT", "anche terapia sostitutiva in terapia intensiva",
  "IRC", "ACUTE KIDNEY", "insufficienza renale acuta",
  "IRC", "ADRENAL", "insufficienza surrenalica")

# -----------------------------------------------------------------------------
# Termini del titolo (espressioni regolari sul titolo normalizzato in maiuscolo;
# i confini di parola si aggiungono in wp4_title_rx). Sigle solo se non ambigue.
# -----------------------------------------------------------------------------
t_ <- function(area, ...) data.table(area = area, termine = c(...))
TITLE_SEEDS <- rbind(
  t_("SCA", "MYOCARDIAL INFARCTIONS?", "HEART ATTACKS?", "ACUTE CORONARY SYNDROMES?", "STEMI", "NSTEMI", "NSTE-?ACS",
     "ST[- ](?:SEGMENT[- ])?ELEVATION", "PERCUTANEOUS CORONARY INTERVENTIONS?", "PCI", "PRIMARY ANGIOPLASTY",
     "CORONARY ANGIOPLASTY", "CORONARY STENT(?:S|ING)?", "DRUG[- ]ELUTING STENTS?", "DOOR[- ]TO[- ]BALLOON", "AMI",
     "UNSTABLE ANGINA"),
  t_("SCOMPENSO", "HEART FAILURE", "CARDIAC FAILURE", "HFREF", "HFPEF", "HFMREF", "CONGESTIVE HEART", "CHF",
     "CARDIAC DECOMPENSATION"),
  t_("ARTERIOPATIA", "PERIPHERAL ART(?:ERY|ERIAL) DISEASES?", "PERIPHERAL ARTERIAL OCCLUSIVE DISEASES?",
     "PERIPHERAL ARTERIOPATH(?:Y|IES)", "PERIPHERAL VASCULAR DISEASES?", "LIMB[- ]THREATENING ISCHA?EMIA",
     "CRITICAL LIMB ISCHA?EMIA", "CLTI", "INTERMITTENT CLAUDICATION", "LOWER[- ](?:EXTREMITY|LIMB) ARTERIAL DISEASES?",
     "FEMORO-?POPLITEAL", "INFRAPOPLITEAL", "ANKLE[- ]BRACHIAL INDEX"),
  t_("BYPASS", "CORONARY ARTERY BYPASS", "CORONARY BYPASS", "CABG", "OFF[- ]PUMP CORONARY", "CORONARY SURGERY",
     "SURGICAL CORONARY REVASCULARI[SZ]ATION"),
  t_("EMBOLIA", "PULMONARY EMBOLI(?:SM|SMS)?", "PULMONARY THROMBOEMBOLI(?:SM|C)", "VENOUS THROMBOEMBOLI(?:SM|C)", "VTE",
     "THROMBOPROPHYLAXIS"),
  t_("ANEURISMA", "ABDOMINAL AORTIC ANEURYSMS?", "AAA", "EVAR", "ENDOVASCULAR ANEURYSM REPAIR",
     "INFRARENAL AORTIC ANEURYSMS?", "ENDOLEAKS?", "AORTIC ANEURYSM REPAIR", "JUXTARENAL", "PARARENAL"),
  t_("VALVOLE", "(?:AORTIC|MITRAL|TRICUSPID|PULMONARY|HEART|CARDIAC|PROSTHETIC) VALVES?",
     "VALV(?:E|ULAR) (?:REPLACEMENTS?|REPAIRS?|SURGERY|PROSTHES[EI]S|DISEASES?|INTERVENTIONS?)", "VALVULOPLAST(?:Y|IES)",
     "TAVI", "TAVR", "TRANSCATHETER (?:AORTIC|MITRAL|TRICUSPID)", "TRANSCATHETER EDGE[- ]TO[- ]EDGE", "MITRACLIP",
     "AORTIC STENOSIS", "AORTIC REGURGITATION", "MITRAL REGURGITATION", "MITRAL STENOSIS", "TRICUSPID REGURGITATION",
     "BICUSPID AORTIC", "VALVE[- ]IN[- ]VALVE"),
  t_("ICTUS", "ISCHA?EMIC STROKES?", "(?<!HEMORRHAGIC )(?<!HAEMORRHAGIC )(?<!HEAT )STROKES?(?! VOLUME)",
     "CEREBRAL INFARCT(?:ION|IONS|S)?", "BRAIN INFARCT(?:ION|IONS|S)?", "CEREBRAL ISCHA?EMIA", "BRAIN ISCHA?EMIA",
     "LARGE[- ]VESSEL OCCLUSIONS?", "MECHANICAL THROMBECTOM(?:Y|IES)", "ENDOVASCULAR THROMBECTOM(?:Y|IES)",
     "INTRAVENOUS THROMBOLYSIS"),
  t_("COLECISTI", "CHOLECYSTECTOM(?:Y|IES)", "CHOLECYSTITIS", "CHOLELITHIASIS", "CHOLECYSTOLITHIASIS",
     "CHOLEDOCHOLITHIASIS", "GALLSTONES?", "GALL STONES?", "GALLBLADDER STONES?", "BILIARY COLIC",
     "BILE DUCT INJUR(?:Y|IES)", "GALLBLADDER DISEASES?"),
  t_("FEMORE", "HIP FRACTURES?", "FEMORAL NECK FRACTURES?", "FRACTURES? OF THE (?:FEMORAL NECK|PROXIMAL FEMUR)",
     "PROXIMAL FEMORAL FRACTURES?", "PROXIMAL FEMUR FRACTURES?", "INTERTROCHANTERIC", "PERTROCHANTERIC",
     "TROCHANTERIC FRACTURES?", "SUBTROCHANTERIC", "FRAGILITY HIP", "ORTHOGERIATRIC"),
  t_("PROTESI", "HIP ARTHROPLAST(?:Y|IES)", "HIP REPLACEMENTS?", "TOTAL HIP", "THA", "HIP PROSTHES[EI]S",
     "HIP RESURFACING", "ACETABULAR (?:CUPS?|COMPONENTS?|REVISIONS?)", "FEMORAL STEMS?", "HIP OSTEOARTHRITIS",
     "OSTEOARTHRITIS OF THE HIP", "COXARTHROSIS", "REVISION HIP"),
  t_("PROTESI", "KNEE ARTHROPLAST(?:Y|IES)", "KNEE REPLACEMENTS?", "TOTAL KNEE", "TKA", "TKR", "UNICOMPARTMENTAL KNEE",
     "KNEE PROSTHES[EI]S", "KNEE OSTEOARTHRITIS", "OSTEOARTHRITIS OF THE KNEE", "GONARTHROSIS", "REVISION KNEE"),
  t_("PROTESI", "SHOULDER ARTHROPLAST(?:Y|IES)", "SHOULDER REPLACEMENTS?", "REVERSE SHOULDER", "TOTAL SHOULDER",
     "SHOULDER PROSTHES[EI]S", "SHOULDER HEMIARTHROPLAST(?:Y|IES)", "GLENOID COMPONENTS?"),
  t_("TM_CERVELLO", "BRAIN TUMOU?RS?", "BRAIN NEOPLASMS?", "BRAIN CANCERS?", "BRAIN METASTAS[EI]S",
     "INTRACRANIAL TUMOU?RS?", "CEREBRAL TUMOU?RS?", "GLIOMAS?", "GLIOBLASTOMAS?", "GBM", "ASTROCYTOMAS?",
     "OLIGODENDROGLIOMAS?", "MENINGIOMAS?", "MEDULLOBLASTOMAS?", "EPENDYMOMAS?", "CRANIOTOM(?:Y|IES)",
     "NEURO-?ONCOLOG(?:Y|ICAL)"),
  t_("TM_POLMONE", "LUNG CANCERS?", "LUNG CARCINOMAS?", "LUNG ADENOCARCINOMAS?", "LUNG NEOPLASMS?", "LUNG TUMOU?RS?",
     "NSCLC", "SCLC", "NON-SMALL[- ]CELL", "NON SMALL CELL", "SMALL[- ]CELL LUNG", "PULMONARY LOBECTOM(?:Y|IES)",
     "LUNG LOBECTOM(?:Y|IES)", "VATS LOBECTOM(?:Y|IES)", "PNEUMONECTOM(?:Y|IES)", "LUNG RESECTIONS?",
     "PULMONARY RESECTIONS?", "VATS", "PULMONARY NODULES?", "LUNG NODULES?", "THORACIC ONCOLOGY"),
  t_("TM_STOMACO", "GASTRIC CANCERS?", "GASTRIC CARCINOMAS?", "GASTRIC ADENOCARCINOMAS?", "STOMACH CANCERS?",
     "GASTRIC NEOPLASMS?", "GASTRIC TUMOU?RS?", "(?<!SLEEVE )GASTRECTOM(?:Y|IES)", "GASTRIC RESECTIONS?"),
  t_("TM_COLON", "COLON CANCERS?", "COLONIC CANCERS?", "COLON CARCINOMAS?", "COLON ADENOCARCINOMAS?", "COLONIC NEOPLASMS?",
     "COLON TUMOU?RS?", "COLORECTAL CANCERS?", "COLORECTAL CARCINOMAS?", "COLORECTAL ADENOCARCINOMAS?",
     "COLORECTAL NEOPLASMS?", "COLORECTAL TUMOU?RS?", "CRC", "HEMICOLECTOM(?:Y|IES)", "COLON RESECTIONS?"),
  t_("TM_RETTO", "RECTAL CANCERS?", "RECTAL CARCINOMAS?", "RECTAL ADENOCARCINOMAS?", "RECTAL TUMOU?RS?",
     "RECTAL NEOPLASMS?", "LARC", "MESORECTAL", "LOW ANTERIOR RESECTIONS?", "ABDOMINOPERINEAL RESECTIONS?",
     "PROCTECTOM(?:Y|IES)", "COLORECTAL CANCERS?", "COLORECTAL CARCINOMAS?", "COLORECTAL ADENOCARCINOMAS?",
     "COLORECTAL NEOPLASMS?", "COLORECTAL TUMOU?RS?", "CRC"),
  t_("TM_PROSTATA", "PROSTATE CANCERS?", "PROSTATE CARCINOMAS?", "PROSTATE ADENOCARCINOMAS?", "PROSTATIC CANCERS?",
     "PROSTATIC CARCINOMAS?", "PROSTATIC ADENOCARCINOMAS?", "PROSTATIC NEOPLASMS?", "PROSTATE TUMOU?RS?",
     "PROSTATECTOM(?:Y|IES)", "RARP", "M?CRPC", "CASTRATION[- ]RESISTANT"),
  t_("TM_RENE", "RENAL CELL CARCINOMAS?", "RCC", "KIDNEY CANCERS?", "RENAL CANCERS?", "RENAL TUMOU?RS?",
     "KIDNEY TUMOU?RS?", "RENAL MASS(?:ES)?", "RENAL NEOPLASMS?", "KIDNEY NEOPLASMS?", "PARTIAL NEPHRECTOM(?:Y|IES)",
     "RADICAL NEPHRECTOM(?:Y|IES)", "NEPHRON[- ]SPARING", "WILMS", "NEPHROBLASTOMAS?"),
  t_("TM_FEGATO", "HEPATOCELLULAR CARCINOMAS?", "HCC", "LIVER CANCERS?", "LIVER TUMOU?RS?", "LIVER NEOPLASMS?",
     "HEPATIC TUMOU?RS?", "HEPATIC NEOPLASMS?", "LIVER METASTAS[EI]S", "HEPATIC METASTAS[EI]S", "CHOLANGIOCARCINOMAS?",
     "(?<!DONOR )HEPATECTOM(?:Y|IES)", "LIVER RESECTIONS?", "HEPATIC RESECTIONS?", "HEPATOBLASTOMAS?"),
  t_("TM_MAMMELLA", "BREAST CANCERS?", "BREAST CARCINOMAS?", "BREAST NEOPLASMS?", "BREAST TUMOU?RS?",
     "BREAST ADENOCARCINOMAS?", "MASTECTOM(?:Y|IES)", "LUMPECTOM(?:Y|IES)", "QUADRANTECTOM(?:Y|IES)",
     "BREAST[- ]CONSERVING", "BREAST RECONSTRUCTIONS?", "DUCTAL CARCINOMA IN SITU", "DCIS", "TRIPLE[- ]NEGATIVE", "TNBC",
     "MAMMOGRAPH(?:Y|IC)"),
  t_("TM_PANCREAS", "PANCREATIC CANCERS?", "PANCREATIC CARCINOMAS?", "PANCREATIC ADENOCARCINOMAS?",
     "PANCREATIC DUCTAL ADENOCARCINOMAS?", "PDAC", "PANCREATIC NEOPLASMS?", "PANCREATIC TUMOU?RS?",
     "PANCREAT(?:IC)?O-?DUODENECTOM(?:Y|IES)", "DUODENOPANCREATECTOM(?:Y|IES)", "WHIPPLE (?:PROCEDURES?|OPERATIONS?|RESECTIONS?)",
     "PANCREATECTOM(?:Y|IES)", "PANCREATIC RESECTIONS?", "PANCREATIC SURGERY", "IPMNS?", "INTRADUCTAL PAPILLARY MUCINOUS",
     "PANCREATIC FISTULAS?", "PANCREATIC CYST(?:S|IC)?", "PANCREATIC NEUROENDOCRINE",
     "PERIAMPULLARY (?:CANCERS?|CARCINOMAS?|ADENOCARCINOMAS?|NEOPLASMS?|TUMOU?RS?)"),
  t_("PARTO", "CA?ESAREANS?", "CA?ESAREAN SECTIONS?", "C-SECTIONS?", "VAGINAL (?:DELIVER(?:Y|IES)|BIRTHS?)", "VBAC", "TOLAC",
     "LABOU?R INDUCTION", "INDUCTION OF LABOU?R", "INDUCED LABOU?R", "OPERATIVE VAGINAL",
     "INSTRUMENTAL (?:VAGINAL )?DELIVER(?:Y|IES)", "POSTPARTUM HA?EMORRHAGES?", "PUERPER(?:AL|IUM)",
     "POSTPARTUM READMISSIONS?", "MODE OF DELIVERY", "CHILDBIRTH", "INTRAPARTUM", "EPISIOTOM(?:Y|IES)",
     "OBSTETRIC ANAL SPHINCTER", "PERINEAL (?:TEARS?|TRAUMA|LACERATIONS?)", "LABOU?R ANALGESIA", "OBSTETRIC HA?EMORRHAGES?"),
  t_("BPCO", "COPD", "AECOPD", "CHRONIC OBSTRUCTIVE PULMONARY", "CHRONIC OBSTRUCTIVE LUNG", "CHRONIC OBSTRUCTIVE AIRWAYS?",
     "(?<!SUBCUTANEOUS )(?<!SURGICAL )(?<!MEDIASTINAL )EMPHYSEMA", "CHRONIC BRONCHITIS"),
  t_("IRC", "CHRONIC KIDNEY DISEASES?", "CKD", "CHRONIC RENAL (?:FAILURE|INSUFFICIENCY|DISEASES?)",
     "END[- ]STAGE (?:RENAL|KIDNEY)", "ESRD", "ESKD", "HA?EMODIALYSIS", "PERITONEAL DIALYSIS", "DIALYSIS"))
TITLE_SEEDS[, `:=`(proposta = TRUE, motivo = NA_character_)]

# Termini esclusi (di V4 o provati e scartati), documentati con il motivo
TITLE_EXCL <- tribble(
  ~area, ~termine, ~motivo,
  "EMBOLIA", "PE", "sigla ambigua: in V4 sottostringa nel 35% dei titoli; anche preeclampsia",
  "ARTERIOPATIA", "CLI", "sigla ambigua",
  "ARTERIOPATIA", "PAD", "sigla ambigua (anche pad test)",
  "ARTERIOPATIA", "LEAD", "parola comune",
  "TM_RETTO", "TME", "sigla ambigua (anche microambiente tumorale)",
  "PARTO", "CS", "sigla ambigua",
  "TM_MAMMELLA", "IBR", "sigla ambigua",
  "TM_MAMMELLA", "BCS", "sigla ambigua (anche sindrome di Budd-Chiari)",
  "TM_MAMMELLA", "BREAST SURGERY", "anche chirurgia estetica",
  "PROTESI", "TSA", "sigla ambigua",
  "PROTESI", "THR", "sigla ambigua (treonina); accordo 0",
  "IRC", "(?<!ACUTE )KIDNEY FAILURE", "anche insufficienza acuta; accordo 0.33",
  "IRC", "RENAL INSUFFICIENCY", "generico, anche acuta",
  "TM_PANCREAS", "WHIPPLE", "soprattutto malattia di Whipple; si usa WHIPPLE PROCEDURE/OPERATION",
  "SCA", "CARDIAC MORTALITY", "generico",
  "BPCO", "ACUTE EXACERBATION", "generico",
  "BYPASS", "CARDIAC SURGERY OUTCOMES", "generico",
  "TM_CERVELLO", "NEUROSURGERY", "generico",
  "TM_POLMONE", "THORACIC SURGERY", "generico",
  "TM_RENE", "RENAL SURGERY", "generico",
  "TM_FEGATO", "HEPATIC SURGERY", "generico",
  "TM_COLON", "COLORECTAL SURGERY", "anche malattie benigne",
  "FEMORE", "FRAGILITY FRACTURES?", "generico",
  "FEMORE", "OSTEOPOROTIC FRACTURES?", "generico")
TITLE_ALL <- rbind(TITLE_SEEDS, as.data.table(TITLE_EXCL)[, proposta := FALSE][, .(area, termine, proposta, motivo)])
stopifnot(setequal(TITLE_ALL$area, unique(areas$area)))
bad <- TITLE_ALL$termine[sapply(TITLE_ALL$termine, function(t) inherits(try(stri_detect_regex("X", wp4_title_rx(t)), silent = TRUE), "try-error"))]
if (length(bad)) stop("Espressioni non valide: ", paste(bad, collapse = "; "))

# Note sui casi di confine inclusi
NOTES <- tribble(
  ~area, ~termine, ~nota,
  "SCA", "CORONARY OCCLUSION", "comprende le occlusioni croniche trattate con PCI",
  "SCA", "DRUG-ELUTING STENTS", "anche stent periferici",
  "EMBOLIA", "VENOUS THROMBOEMBOLISM", "TEV: comprende la trombosi venosa profonda",
  "EMBOLIA", "VENOUS THROMBOEMBOLI(?:SM|C)", "TEV: comprende la trombosi venosa profonda",
  "EMBOLIA", "VTE", "TEV: comprende la trombosi venosa profonda",
  "EMBOLIA", "THROMBOPROPHYLAXIS", "prevenzione del TEV",
  "ANEURISMA", "AAA", "sigla; accordo con il MeSH 0.62",
  "ICTUS", "THROMBECTOMY", "anche trombectomia coronarica o venosa; accordo con il titolo 0.65",
  "ICTUS", "ISCHEMIC ATTACK, TRANSIENT", "TIA: stessa rete dell'ictus",
  "ICTUS", "(?<!HEMORRHAGIC )(?<!HAEMORRHAGIC )(?<!HEAT )STROKES?(?! VOLUME)", "esclusi ictus emorragico, colpo di calore, gittata sistolica",
  "FEMORE", "ORTHOGERIATRIC", "ortogeriatria: quasi sempre frattura di femore",
  "TM_CERVELLO", "CRANIOTOMY", "anche traumi e chirurgia vascolare; incluso perche' il 601 riguarda la craniotomia",
  "TM_CERVELLO", "CRANIOTOM(?:Y|IES)", "anche traumi e chirurgia vascolare; incluso perche' il 601 riguarda la craniotomia",
  "TM_POLMONE", "VATS", "soprattutto lobectomie; anche pneumotorace",
  "TM_FEGATO", "(?<!DONOR )HEPATECTOM(?:Y|IES)", "esclusa l'epatectomia da donatore",
  "TM_FEGATO", "CHOLANGIOCARCINOMA", "anche forme extraepatiche",
  "TM_FEGATO", "CHOLANGIOCARCINOMAS?", "anche forme extraepatiche",
  "TM_FEGATO", "LIVER NEOPLASMS, EXPERIMENTAL", "ricerca di base",
  "TM_MAMMELLA", "MAMMOGRAPHY", "screening e diagnosi",
  "TM_MAMMELLA", "MAMMOGRAPH(?:Y|IC)", "screening e diagnosi",
  "TM_MAMMELLA", "MAMMAPLASTY", "anche chirurgia estetica; incluso per il 606 (ricostruzione)",
  "TM_MAMMELLA", "BREAST IMPLANTS", "anche chirurgia estetica; incluso per il 606 (ricostruzione)",
  "TM_MAMMELLA", "BREAST IMPLANTATION", "anche chirurgia estetica; incluso per il 606 (ricostruzione)",
  "TM_PROSTATA", "PROSTATE-SPECIFIC ANTIGEN", "PSA: screening e diagnosi",
  "TM_PANCREAS", "PANCREATIC NEUROENDOCRINE", "tumori neuroendocrini del pancreas",
  "TM_RENE", "WILMS", "anche gene WT1 nelle leucemie",
  "PARTO", "INTRAPARTUM", "assistenza al travaglio; accordo con il MeSH 0.22",
  "PARTO", "CHILDBIRTH", "qualita' dell'assistenza al parto; accordo con il MeSH 0.17",
  "BPCO", "(?<!SUBCUTANEOUS )(?<!SURGICAL )(?<!MEDIASTINAL )EMPHYSEMA", "esclusi enfisema sottocutaneo, chirurgico, mediastinico",
  "IRC", "DIALYSIS", "anche dialisi per insufficienza acuta")

# -----------------------------------------------------------------------------
# Candidati MeSH, termini del titolo e accordo tra canali
# -----------------------------------------------------------------------------
v4 <- as.data.table(read_excel(F_MESH_MAP))
setnames(v4, c("Codice PNE", "Primary MeSH Term (EN)", "Secondary MeSH Terms (EN)", "Keywords / Sinonimi (EN)"),
         c("cod", "m1", "m2", "kw"))
spl <- function(x, sep) { p <- toupper(trimws(unlist(strsplit(x[!is.na(x)], sep, perl = TRUE)))); unique(p[nchar(p) > 0]) }
v4_terms <- merge(v4[, .(cod = as.integer(cod), m1, m2, kw)], areas[, .(cod, area)], by = "cod")[
  , .(mesh = list(spl(c(m1, m2), ";")), kw = list(spl(kw, "[,;]"))), by = area]

maj  <- ml[major == TRUE]
desc <- maj[, .(articoli = uniqueN(row)), by = ui][
  maj[, .N, by = .(ui, name)][order(-N)][, .SD[1], by = ui][, .(ui, name)], on = "ui"]
has_major <- rep(FALSE, nrow(arts)); has_major[unique(maj$row)] <- TRUE

excl_of <- function(g, nm) {
  e <- MESH_EXCL[MESH_EXCL$area == g, ]
  k <- which(vapply(e$escludi, function(p) stri_detect_regex(nm, p), logical(1)))
  if (length(k)) e$motivo[k[1]] else NA_character_
}
cand <- rbindlist(lapply(seq_len(nrow(MESH_SEEDS)), function(k) {
  s <- MESH_SEEDS[k, ]
  d <- desc[stri_detect_regex(name, s$candidati)]
  v <- v4_terms[area == s$area, mesh[[1]]]
  d[, .(area = s$area, canale = "mesh", termine = name, ui, articoli,
        motivo = sapply(name, function(nm) excl_of(s$area, nm)),
        fonte = fifelse(name %in% v, "V4", "corpus"))][, proposta := is.na(motivo)]
}))
# righe (articoli) trovate da ogni termine del titolo: una sola passata per termine
tidx <- lapply(TITLE_ALL$termine, function(t) which(stri_detect_regex(ti, wp4_title_rx(t))))
tit  <- TITLE_ALL[, .(area, canale = "titolo", termine, ui = NA_character_, articoli = lengths(tidx), motivo, proposta)]
tit[, fonte := mapply(function(g, t) {
  v <- v4_terms[area == g, kw[[1]]]
  if (any(stri_detect_regex(v, paste0("^(?:", t, ")$")))) "V4" else "aggiunto" }, area, termine)]

# Accordo con l'altro canale, sugli articoli con MeSH major: per un descrittore, la
# quota dei suoi articoli trovati anche dai termini proposti del titolo dell'area;
# per un termine del titolo, la quota dei suoi articoli con un descrittore proposto
title_area <- lapply(split(which(tit$proposta), tit$area[tit$proposta]), function(k) sort(unique(unlist(tidx[k]))))
mesh_area  <- lapply(split(cand[proposta == TRUE]$ui, cand[proposta == TRUE]$area), function(u) unique(maj[ui %in% u, row]))
cand[, accordo := mapply(function(g, u) mean(unique(maj[ui == u, row]) %in% title_area[[g]]), area, ui)]
tit[, accordo := mapply(function(g, j) {
  r <- tidx[[j]][has_major[tidx[[j]]]]
  if (!length(r) || is.null(mesh_area[[g]])) NA_real_ else mean(r %in% mesh_area[[g]]) }, area, seq_along(tidx))]
terms0 <- rbind(cand, tit, use.names = TRUE)
terms0 <- merge(terms0, as.data.table(NOTES), by = c("area", "termine"), all.x = TRUE)
terms0[, nota := fifelse(is.na(motivo), fifelse(is.na(nota), "", nota), motivo)]
terms0[, motivo := NULL]
setcolorder(terms0, c("area", "canale", "termine", "ui", "proposta", "fonte", "articoli", "accordo", "nota"))
setorder(terms0, area, canale, -proposta, -articoli)
stopifnot(nrow(merge(as.data.table(NOTES), terms0[, .(area, termine)], by = c("area", "termine"))) == nrow(NOTES))
write.csv(terms0, file.path(OUT4, "terms_candidates.csv"), row.names = FALSE)
cat("Candidati:", nrow(terms0), "| MeSH:", nrow(cand), "(proposti", sum(cand$proposta), ") | titolo:", nrow(tit),
    "(proposti", sum(tit$proposta), ")\n")

# Prima creazione della lista: dalla proposta. Poi data/pertinence_terms.csv si
# modifica solo a mano (revisione) e questo passo non la tocca piu'.
if (!file.exists(F_TERMS)) {
  fwrite(terms0[, .(area, canale, termine, ui, incluso = proposta, fonte, articoli,
                    accordo = round(accordo, 3), nota)], F_TERMS)
  cat("Creata", F_TERMS, "dalla proposta: da rivedere prima di congelarla\n")
}

# -----------------------------------------------------------------------------
# Riepilogo per la revisione della lista (sulla lista corrente, data/pertinence_terms.csv)
# -----------------------------------------------------------------------------
terms <- fread(F_TERMS)
hits  <- wp4_hits(arts, terms, ml, ti)
agr   <- wp4_agreement(arts, hits, ml)
DA0   <- readRDS(file.path(OUT, "mlm", "cells_d01.rds"))
DM0   <- DA0[DA0[, .N, by = .(pid, anno)][N >= 5, .(pid, anno)], on = .(pid, anno)]
ahc22 <- merge(unique(DM0[, .(codice_ahc)]), as.data.table(wp1_ahc_map())[, .(codice_ahc = codice_pne, AHC)],
               by = "codice_ahc")$AHC
aa    <- sort(unique(areas$area))
cnt_b <- wp4_counts(arts, hits, WIN_BASE, aa)[AHC %in% ahc22]
syn <- merge(areas[, .(indicatori = paste(cod, collapse = ", "), area_it = area_it[1]), by = area],
             terms[incluso == TRUE, .(descrittori = sum(canale == "mesh"), termini = sum(canale == "titolo")), by = area], by = "area")
syn <- merge(syn, hits[, .(articoli = .N, solo_titolo = mean(titolo & !mesh)), by = area], by = "area")
syn <- merge(syn, cnt_b[, .(art_22_base = sum(n), ahc_zero = sum(n == 0)), by = area], by = "area")
syn <- merge(syn, agr[area != "totale", .(area, precisione_titolo, recall_titolo)], by = "area", all.x = TRUE)
setorder(syn, area)
write.csv(syn, file.path(OUT4, "terms_review_areas.csv"), row.names = FALSE)

f2 <- function(x) ifelse(is.na(x), "–", sprintf("%.2f", x))
md <- c("# Revisione della lista dei termini di pertinenza (WP4)", "",
  sprintf("Generato da `R/61_wp4_terms.R` sulla lista corrente `%s` (%d righe, %d incluse). Si modifica solo la lista: colonne `incluso` (TRUE/FALSE) e `nota`.",
          F_TERMS, nrow(terms), sum(terms$incluso)), "",
  "**Regola.** Un articolo è pertinente a un'area se tra i suoi *major topic* MeSH c'è uno dei descrittori inclusi, oppure se il titolo contiene uno dei termini inclusi (espressioni regolari sul titolo in maiuscolo, con i confini di parola). Un articolo può essere pertinente a più aree. Corpus: articoli OpenAlex dei 49 AHC, 2005–2024.", "",
  "**Accordo.** Per un descrittore: quota dei suoi articoli trovati anche dai termini del titolo dell'area. Per un termine del titolo: quota dei suoi articoli (tra quelli con MeSH major) che hanno anche un descrittore incluso. Il MeSH è assegnato dagli indicizzatori NLM, quindi l'accordo è una validazione indipendente; un accordo basso può dipendere anche dal MeSH (per esempio descrittori esclusi perché ambigui).", "",
  "## Sintesi per area", "",
  "| Area | Indicatori | Descrittori | Termini | Articoli pertinenti 2005–24 | di cui solo dal titolo | Articoli 2010–14, 22 AHC principali | AHC principali con 0 articoli | Precisione titolo | Recall titolo |",
  "|---|---|---|---|---|---|---|---|---|---|",
  syn[, sprintf("| %s — %s | %s | %d | %d | %d | %.0f%% | %d | %d | %s | %s |", area, area_it, indicatori, descrittori, termini,
                articoli, 100 * solo_titolo, art_22_base, ahc_zero, f2(precisione_titolo), f2(recall_titolo))],
  sprintf("| **Totale** | | %d | %d | %d | | %d | | %s | %s |", sum(syn$descrittori), sum(syn$termini), uniqueN(hits$row),
          sum(syn$art_22_base), f2(agr[area == "totale"]$precisione_titolo), f2(agr[area == "totale"]$recall_titolo)), "",
  "Precisione e recall del titolo sono calcolate rispetto al MeSH sugli articoli 2010–2019 con MeSH major. Il totale degli articoli pertinenti conta ogni articolo una volta.", "",
  "## Aree", "",
  "Aree unite: 620, 95 e 621 nella sindrome coronarica acuta e angioplastica (stessi pazienti, STEMI è un sottoinsieme dell'infarto, la PTCA è il trattamento); 37, 204 e 318 nel parto (cesareo e vaginale); 66, 69 e 79 nelle protesi articolari (anca, ginocchio, spalla: stessa specialità e stesso esito, le riammissioni dopo una protesi programmata; con aree separate molti AHC principali non avevano articoli nel periodo di partenza). Le altre aree seguono gli indicatori.", "",
  "## Lista dei termini (29/09/2026)", "",
  "La lista è stata congelata il 29/09/2026, prima delle stime con gli esiti (`TERMS_MD5` in `R/lib_wp4.R`).", "",
  "Regola: un termine di confine si tiene se gli articoli che porta da solo (quelli che gli altri termini dell'area non trovano) sono in maggioranza pertinenti, cioè riguardano i pazienti, la malattia o l'intervento degli indicatori dell'area. Con meno di 10 articoli decide il principio dell'area. Le forme generiche escluse sono sostituite, dove serve, da forme specifiche (fonte `revisione`).", "",
  terms[grepl("revisione 29/09", nota, fixed = TRUE),
        sprintf("- %s, %s `%s` (%s; %d articoli): %s", area, canale, gsub("\\|", "\\\\|", termine),
                ifelse(incluso, "incluso", "escluso"), articoli, sub(".*revisione 29/09: ", "", nota))], "",
  "Casi di confine inclusi:", "",
  terms[incluso == TRUE & nchar(nota) > 0 & !grepl("revisione 29/09", nota, fixed = TRUE), sprintf("- %s, %s `%s` (%d articoli): %s", area, canale, termine, articoli, nota)], "",
  "Esclusioni con più di 50 articoli:", "",
  terms[incluso == FALSE & articoli > 50 & !grepl("revisione 29/09", nota, fixed = TRUE), sprintf("- %s, %s `%s` (%d articoli): %s", area, canale, termine, articoli, nota)], "",
  "## Dettaglio per area", "")
for (g in aa) {
  x <- terms[area == g]
  md <- c(md, sprintf("### %s — %s (indicatori %s)", g, areas[area == g, area_it[1]], syn[area == g, indicatori]), "",
          "| Canale | Termine | Incluso | Articoli | Accordo | Fonte | Nota |", "|---|---|---|---|---|---|---|",
          x[order(canale, -incluso, -articoli), sprintf("| %s | `%s` | %s | %d | %s | %s | %s |", canale, gsub("\\|", "\\\\|", termine),
            ifelse(incluso, "sì", "**no**"), articoli, f2(accordo), fonte, nota)], "")
}
writeLines(md, file.path(OUT4, "terms_review.md"))
cat("Riepilogo per la revisione:", file.path(OUT4, "terms_review.md"), "\n")
