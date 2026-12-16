# 기전(mechanism)별 유전자 세트 — 2.Mechanism_score.R 과 3.Regression.R 가 같이 쓴다.
# Obsidian: PROJECTS/HACK_2026/Mechanism/ 의 기전 노트와 1:1 (id 가 노트 이름 앞부분).
#
# 각 기전:
#   name    : 한글 이름 (그림·표에 씀)
#   cells   : 점수를 계산할 Subclass (여러 개면 도너별로 UMI 를 합친 뒤 CPM)
#   up      : AD 에서 올라간다고 보고된 유전자 (+1)
#   down    : AD 에서 내려간다고 보고된 유전자 (-1)
#   pattern : 유전자 이름 정규식 (down 쪽에 붙음, 예: OXPHOS)
#   comp    : 구성비 기전이면 c(Subclass = 부호) — 유전자 대신 CLR 구성비를 쓴다
#   targets : 가설상 연결되는 병리 (회귀 결과를 볼 때 먼저 볼 것)
#   papers  : 근거 논문 (Obsidian 02_PAPERS 노트 이름의 짧은 형태)
# 유전자 이름은 10x GRCh38-2020-A (Ensembl 98) 기준. 데이터에 없는 이름은 2 에서 경고 후 뺀다.

## ---- 세포타입 묶음 (SEA-AD Subclass 이름) ----------------------------------
EXC_NEURON <- c("L2/3 IT", "L4 IT", "L5 IT", "L5 ET", "L5/6 NP", "L6 CT", "L6 IT", "L6 IT Car3", "L6b")
INH_NEURON <- c("Lamp5", "Lamp5 Lhx6", "Pax6", "Pvalb", "Sncg", "Sst", "Sst Chodl", "Vip", "Chandelier")
NEURON     <- c(EXC_NEURON, INH_NEURON)
MICROGLIA  <- "Microglia-PVM"
ASTROCYTE  <- "Astrocyte"
OLIGO      <- "Oligodendrocyte"
OPC        <- "OPC"
VASCULAR   <- c("Endothelial", "VLMC")

# 2026-12-16 논문 17편 정리 반영 (Obsidian HK_07b_Mechanism_Papers).
#   - M06 을 둘로: 인지 연관 시냅스(일관되게 ↓) = M06, 핵심 시냅스(논문끼리 방향 충돌) = M14
#   - M10 에서 OXPHOS 분리 → M12 (병기·세포타입마다 방향이 다름)
#   - M02 에서 ACSL1 분리 → M11 (LDAM 은 DAM 과 다른 상태, Haney 2024)
#   - 새로: M13 OPC 재수초화 (SEA-AD 초기, Gabitto 2024)
#   - M12·M14 는 부호를 고정할 근거가 약함 → 회귀 β 의 부호로 방향을 읽는다

MECHANISMS <- list(

  M01_Abeta = list(
    name = "Aβ 생성·처리",
    cells = EXC_NEURON,
    up = c("APP", "BACE1", "PSEN1", "PSEN2", "NCSTN", "APH1A", "APH1B", "PSENEN"),   # APH1B: GWAS tier1 (2022·2026)
    down = c("ADAM10", "ADAM17", "SORL1"),             # α-secretase(비아밀로이드 경로, ADAM17 은 GWAS 신규), APP 재활용
    targets = c("6e10", "Thal", "CERAD"),
    papers = c("Hardy 2002 Science", "Bellenguez 2022 Nat Genet", "ADRD GWAS 2026 Nat Genet")
  ),

  M02_Microglia = list(
    name = "미세아교 반응 (DAM·GWAS)",
    cells = MICROGLIA,
    up = c("TREM2", "TYROBP", "APOE", "CD68", "GPNMB", "ITGAX", "CD9", "CLEC7A", "AXL",   # DAM (사람에서 재현된 것 위주)
           "CTSD", "CTSS",                                                                # SEA-AD 후기 (Gabitto 2024)
           "PLCG2", "INPP5D", "MS4A6A", "MS4A4A", "ABI3", "SPI1", "CD33",                 # GWAS 위험 유전자
           "SIGLEC11", "LILRB4", "BLNK"),                                                 # GWAS 신규 (2022·2026), 미세아교 발현
    down = c("P2RY12", "P2RY13", "CX3CR1", "TMEM119", "SELPLG"),   # 항상성(homeostatic) 마커
    # 뺌: SPP1 (사람 snRNA 에서 오히려 ↓), CST7·LPL (사람에서 거의 검출 안 됨), ACSL1 (→ M11)
    targets = c("6e10", "CERAD", "Thal"),
    papers = c("Keren-Shaul 2017 Cell", "Gabitto 2024 Nat Neurosci", "Bellenguez 2022 Nat Genet", "ADRD GWAS 2026 Nat Genet")
  ),

  M03_Astrocyte = list(
    name = "성상세포 반응",
    cells = ASTROCYTE,
    up = c("GFAP", "VIM", "CHI3L1", "SERPINA3", "CD44", "OSMR", "C3", "S100B", "CLU", "MAOB", "CRYAB",
           "HSPB1", "TNC", "HSP90AA1", "LCN2"),        # Leng 2021 GFAP-high, Escartin 2021 Table 1
    down = c("SLC1A2", "SLC1A3", "SLC6A11", "KCNJ10",  # 글루탐산·GABA 흡수, Kir4.1 (항상성)
             "SLC7A10", "MFGE8",                       # Gfap-low 항상성 상태 마커 (Habib 2020)
             "APOE"),                                  # 성상세포에서는 AD ↓ (Mathys 2019, Gabitto 2024)
    # 뺌: GJA1 (↓ 근거 없음, LPS 에서는 반응 쪽), AQP4 (WT 에도 있는 Gfap-high 마커)
    targets = c("GFAP", "6e10", "AT8"),
    papers = c("Habib 2020 Nat Neurosci", "Escartin 2021 Nat Neurosci", "Leng 2021 Nat Neurosci")
  ),

  M04_Complement = list(
    name = "보체·염증",
    cells = c(MICROGLIA, ASTROCYTE),
    up = c("C1QA", "C1QB", "C1QC", "C3", "C4B", "ITGAM", "ITGB2",       # 보체 → CR3 시냅스 탐식 (Hong 2016)
           "CD74", "HLA-DRA", "HLA-DRB1", "CD14",                       # Mic1 (Mathys 2019)
           "IL1B", "TNF", "NFKBIA", "CCL2", "IFITM3"),
    down = character(0),
    targets = c("6e10", "AT8", "NeuN"),
    papers = c("Hong 2016 Science", "Mathys 2019 Nature")
  ),

  M05_Tau = list(
    name = "Tau 인산화",
    cells = EXC_NEURON,
    up = c("MAPT", "GSK3B", "CDK5", "MARK4", "DYRK1A", "FYN"),            # tau kinase
    down = c("PPP2CA", "PPP2R2A", "PPP2R3A"),                             # PP2A (PPP2R3A: GWAS 신규 2026)
    # 뺌: CDK5R1 (p35→p25 는 단백질 절단이라 mRNA 로 안 잡힘)
    targets = c("AT8", "Braak"),
    papers = c("Wang 2016 Nat Rev Neurosci", "Otero-Garcia 2022 Neuron", "ADRD GWAS 2026 Nat Genet")
  ),

  M06_Synapse = list(
    name = "인지 연관 시냅스 소실",
    cells = NEURON,
    up = character(0),
    down = c("NPTX2", "VGF", "BDNF", "RPH3A", "CACNG3", "SVOP", "PAK1"),  # 인지 저하와 같이 ↓ (Mathys 2023)
    # 핵심 시냅스 유전자는 M14 로, SST 는 M07 구성비와 겹쳐서 뺌
    targets = c("AT8", "Braak", "NeuN"),
    papers = c("Mathys 2023 Cell", "Leng 2021 Nat Neurosci")
  ),

  M07_Vulnerable = list(
    name = "취약 뉴런 소실 (구성비)",
    comp = c("Sst" = -1, "Sncg" = -1, "Lamp5 Lhx6" = -1,                 # SEA-AD 초기 소실
             "L2/3 IT" = -1, "L5 IT" = -1, "Pvalb" = -1, "Vip" = -1,     # SEA-AD 후기 소실
             "L4 IT" = -1,                                               # RORB+ (Leng 2021, 간접 근거)
             "Microglia-PVM" = 1, "Astrocyte" = 1),
    # 뺌: Oligodendrocyte·OPC (+) — SEA-AD 에서는 Oligo 초기 ↓, OPC 후기 ↓, 데이터셋마다 방향이 다름
    targets = c("NeuN", "AT8", "ADNC", "Braak"),
    papers = c("Gabitto 2024 Nat Neurosci", "Leng 2021 Nat Neurosci", "Otero-Garcia 2022 Neuron", "Mathys 2023 Cell")
  ),

  M08_Myelin = list(
    name = "수초·희돌기세포",
    cells = OLIGO,
    up = c("SERPINA3", "C4B", "IL33", "KLK6", "SGK1", "B2M"),             # DOL (Kenigsbuch 2022)
    down = c("MBP", "PLP1", "MOBP", "MOG", "MAG", "CNP", "OPALIN", "OMG", "PLLP"),   # 수초 유전자 (Gabitto 2024 후기 ↓)
    # 뺌: CDKN1A (DOL 유전자로 확인 안 됨)
    targets = c("6e10", "AT8"),
    papers = c("Kenigsbuch 2022 Nat Neurosci", "Gabitto 2024 Nat Neurosci")
  ),

  M09_Vascular = list(
    name = "혈관·BBB",
    cells = VASCULAR,
    up = c("FLT1", "ICAM1", "ABCA1"),
    down = c("CLDN5", "OCLN", "TJP1", "SLC2A1", "ABCB1", "MFSD2A"),      # 방향은 Yang 2022 본문에서 미확인 (Supp Table 6)
    # 뺌: VWF (사람에서는 전 혈관에 기저 발현)
    targets = c("6e10", "Thal"),
    papers = c("Yang 2022 Nature")
  ),

  M10_Stress = list(
    name = "단백질 항상성 스트레스",
    cells = EXC_NEURON,
    up = c("HSPA1A", "HSPA1B", "HSP90AA1", "DNAJB1", "HSPB1", "CRYAB", "ATF4", "DDIT3", "XBP1", "SQSTM1", "UBB",
           "YWHAE", "YWHAZ", "BNIP3", "HIF1A"),        # NFT 뉴런 ↑ (Otero-Garcia 2022)
    down = character(0),
    # OXPHOS 는 M12 로
    targets = c("AT8", "Braak"),
    papers = c("Mathys 2019 Nature", "Otero-Garcia 2022 Neuron")
  ),

  M11_LDAM = list(
    name = "지질 방울 미세아교 (LDAM)",
    cells = MICROGLIA,
    up = c("ACSL1", "NAMPT", "DPYD", "CD163", "PLIN2"),                  # CD163 은 PVM 마커이기도 함
    down = character(0),
    targets = c("6e10", "AT8"),
    papers = c("Haney 2024 Nature")
  ),

  M12_OXPHOS = list(
    name = "뉴런 OXPHOS (부호 학습)",
    cells = NEURON,
    up = character(0),
    down = character(0),
    pattern = "^(NDUF[ABSV]|COX[4-8]|ATP5|UQCR)",                        # 핵 유전자만 (MT- 는 품질 신호라 안 씀)
    targets = c("AT8", "Braak"),
    papers = c("Gabitto 2024 Nat Neurosci", "Swerdlow 2018 J Alzheimers Dis", "Otero-Garcia 2022 Neuron")
  ),

  M13_OPC = list(
    name = "OPC 재수초화",
    cells = OPC,
    up = c("OLIG1", "OLIG2", "SOX10", "SOX8", "ASCL1", "DLL1", "DLL3"),  # SEA-AD 초기 ↑
    down = character(0),
    targets = c("6e10", "Thal"),
    papers = c("Gabitto 2024 Nat Neurosci")
  ),

  M14_SynapseCore = list(
    name = "핵심 시냅스 (부호 학습)",
    cells = NEURON,
    up = character(0),
    down = c("SNAP25", "SYT1", "SYN1", "SYP", "STX1A", "DLG4", "HOMER1", "NRGN", "CAMK2A", "GRIN2B"),
    # Leng 2021 은 ↓, Otero-Garcia 2022 (NFT 뉴런)·Mathys 2023 (핵) 은 ↑ → β 부호로 판단
    targets = c("AT8", "Braak", "NeuN"),
    papers = c("Leng 2021 Nat Neurosci", "Otero-Garcia 2022 Neuron", "Mathys 2023 Cell", "Hong 2016 Science")
  )
)

# 기전 하나의 유전자 → 부호 (+1 / -1). genes = 데이터의 전체 유전자 이름 (pattern 매칭용)
mechanism_signs <- function(m, genes = NULL) {
  s <- c(setNames(rep(1, length(m$up)), m$up), setNames(rep(-1, length(m$down)), m$down))
  if (!is.null(m$pattern) && !is.null(genes)) {
    pg <- setdiff(grep(m$pattern, genes, value = TRUE), names(s))
    s <- c(s, setNames(rep(-1, length(pg)), pg))
  }
  s[!duplicated(names(s))]
}

# 표: 기전 × 유전자 (Obsidian 노트·결과 해석용)
mechanism_table <- function(genes = NULL) {
  do.call(rbind, lapply(names(MECHANISMS), function(id) {
    m <- MECHANISMS[[id]]
    if (!is.null(m$comp)) {
      return(data.frame(mechanism = id, name = m$name, feature = names(m$comp), sign = unname(m$comp),
                        cells = "composition", targets = paste(m$targets, collapse = ",")))
    }
    s <- mechanism_signs(m, genes)
    data.frame(mechanism = id, name = m$name, feature = names(s), sign = unname(s),
               cells = paste(m$cells, collapse = ","), targets = paste(m$targets, collapse = ","))
  }))
}
