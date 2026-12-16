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
MICROGLIA  <- "Microglia-PVM"
ASTROCYTE  <- "Astrocyte"
OLIGO      <- "Oligodendrocyte"
VASCULAR   <- c("Endothelial", "VLMC")

MECHANISMS <- list(

  M01_Abeta = list(
    name = "Aβ 생성·처리",
    cells = EXC_NEURON,
    up = c("APP", "BACE1", "PSEN1", "PSEN2", "NCSTN", "APH1A", "PSENEN"),
    down = c("ADAM10", "SORL1"),                       # α-secretase(비아밀로이드 경로), APP 재활용
    targets = c("6e10", "Thal", "CERAD"),
    papers = c("Hardy 2002 Science", "Bellenguez 2022 Nat Genet")
  ),

  M02_Microglia = list(
    name = "미세아교 반응 (DAM·지질)",
    cells = MICROGLIA,
    up = c("TREM2", "TYROBP", "APOE", "SPP1", "CD68", "LPL", "CST7", "ITGAX", "GPNMB", "CD9", "CLEC7A", "AXL",
           "PLCG2", "INPP5D", "MS4A6A", "ABI3", "ACSL1"),  # 뒤 5개: GWAS 위험 유전자 + 지질 방울(ACSL1)
    down = c("P2RY12", "P2RY13", "CX3CR1", "TMEM119", "SELPLG"),   # 항상성(homeostatic) 마커
    targets = c("6e10", "CERAD", "Thal"),
    papers = c("Keren-Shaul 2017 Cell", "Haney 2024 Nature", "Bellenguez 2022 Nat Genet")
  ),

  M03_Astrocyte = list(
    name = "성상세포 반응",
    cells = ASTROCYTE,
    up = c("GFAP", "VIM", "CHI3L1", "SERPINA3", "CD44", "OSMR", "C3", "AQP4", "S100B", "CLU", "MAOB", "CRYAB"),
    down = c("SLC1A2", "SLC1A3", "GJA1"),              # 글루탐산 흡수·연결 (항상성)
    targets = c("GFAP", "6e10", "AT8"),
    papers = c("Habib 2020 Nat Neurosci", "Escartin 2021 Nat Neurosci")
  ),

  M04_Complement = list(
    name = "보체·염증",
    cells = c(MICROGLIA, ASTROCYTE),
    up = c("C1QA", "C1QB", "C1QC", "C3", "C4B", "CD74", "HLA-DRA", "IL1B", "TNF", "NFKBIA", "CCL2", "IFITM3"),
    down = character(0),
    targets = c("6e10", "AT8", "NeuN"),
    papers = c("Hong 2016 Science")
  ),

  M05_Tau = list(
    name = "Tau 인산화",
    cells = EXC_NEURON,
    up = c("MAPT", "GSK3B", "CDK5", "CDK5R1", "MARK4", "DYRK1A", "FYN"),   # tau kinase
    down = c("PPP2CA", "PPP2R2A"),                                        # PP2A (tau 탈인산화)
    targets = c("AT8", "Braak"),
    papers = c("Wang 2016 Nat Rev Neurosci", "Otero-Garcia 2022 Neuron")
  ),

  M06_Synapse = list(
    name = "시냅스·뉴런 기능 소실",
    cells = c(EXC_NEURON, INH_NEURON),
    up = character(0),
    down = c("SNAP25", "SYT1", "SYN1", "SYP", "STX1A", "DLG4", "NRGN", "CAMK2A", "VGF", "BDNF", "NPTX2", "GRIN2B", "SST"),
    targets = c("AT8", "Braak", "NeuN"),
    papers = c("Otero-Garcia 2022 Neuron", "Mathys 2019 Nature", "Mathys 2023 Cell")
  ),

  M07_Vulnerable = list(
    name = "취약 뉴런 소실 (구성비)",
    comp = c("Sst" = -1, "L2/3 IT" = -1, "Pvalb" = -1, "Vip" = -1, "Lamp5 Lhx6" = -1, "L4 IT" = -1,
             "Microglia-PVM" = 1, "Astrocyte" = 1, "Oligodendrocyte" = 1, "OPC" = 1),
    targets = c("NeuN", "AT8", "ADNC", "Braak"),
    papers = c("Gabitto 2024 Nat Neurosci", "Leng 2021 Nat Neurosci")
  ),

  M08_Myelin = list(
    name = "수초·희돌기세포",
    cells = OLIGO,
    up = c("SERPINA3", "C4B", "CDKN1A", "IL33"),                         # DOL (disease-associated oligo)
    down = c("MBP", "PLP1", "MOBP", "MOG", "MAG", "CNP", "OPALIN"),      # 수초 유전자
    targets = c("6e10", "AT8"),
    papers = c("Kenigsbuch 2022 Nat Neurosci", "Gabitto 2024 Nat Neurosci")
  ),

  M09_Vascular = list(
    name = "혈관·BBB",
    cells = VASCULAR,
    up = c("FLT1", "ICAM1", "VWF", "ABCA1"),
    down = c("CLDN5", "OCLN", "TJP1", "SLC2A1", "ABCB1", "MFSD2A"),
    targets = c("6e10", "Thal"),
    papers = c("Yang 2022 Nature")
  ),

  M10_Stress = list(
    name = "단백질 항상성·미토콘드리아",
    cells = EXC_NEURON,
    up = c("HSPA1A", "HSPA1B", "HSP90AA1", "DNAJB1", "HSPB1", "ATF4", "DDIT3", "XBP1", "SQSTM1", "UBB"),
    down = character(0),
    pattern = "^(NDUF[ABSV]|COX[4-8]|ATP5|UQCR)",                        # OXPHOS (down)
    targets = c("AT8", "Braak"),
    papers = c("Mathys 2019 Nature", "Swerdlow 2018 J Alzheimers Dis")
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
