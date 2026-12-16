# 병리 지표(정량 6개)별 RNA 유전자 세트 — 5.Pathology_score.R 이 쓴다.
# (기전 단위 세트는 mechanism_genes.R. 여기는 "이 염색 지표와 직접 연결되는 RNA" 단위라 일부 겹친다.)
#
# 각 세트:
#   target : 연결되는 정량 지표 (QUANT 짧은 이름: 6e10, AT8, NeuN, GFAP, aSyn, pTDP43)
#   name   : 설명
#   cells  : 점수를 계산할 Subclass (여러 개면 도너별 UMI 합 후 CPM). "ALL" = 모든 세포 합 (bulk)
#   up     : 지표가 높을수록 올라갈 것으로 기대 (+1)
#   down   : 지표가 높을수록 내려갈 것으로 기대 (-1)
#   signed : FALSE 면 방향이 문헌상 불확실 → 점수는 참고용, 유전자별 상관(cor_genes)을 먼저 볼 것
#   note   : 근거
# 유전자 이름은 GRCh38-2020-A 기준. GBA/GBA1 처럼 버전 따라 다른 이름은 둘 다 적어 두면 있는 쪽만 쓴다.

## ---- 세포타입 묶음 (SEA-AD Subclass 이름) ----------------------------------
PG_EXC   <- c("L2/3 IT", "L4 IT", "L5 IT", "L5 ET", "L5/6 NP", "L6 CT", "L6 IT", "L6 IT Car3", "L6b")
PG_INH   <- c("Lamp5", "Lamp5 Lhx6", "Pax6", "Pvalb", "Sncg", "Sst", "Sst Chodl", "Vip", "Chandelier")
PG_NEUR  <- c(PG_EXC, PG_INH)
PG_MICRO <- "Microglia-PVM"
PG_ASTRO <- "Astrocyte"
PG_OLIGO <- "Oligodendrocyte"

PATHO_SETS <- list(

  ## ---- 6e10 (Aβ; 항체가 APP 도 인식) ----
  A1_APP_processing = list(
    target = "6e10", name = "APP 생성·절단 (흥분성 뉴런)", cells = PG_EXC, signed = TRUE,
    up = c("APP", "BACE1", "PSEN1", "PSEN2", "NCSTN", "APH1A", "PSENEN"),
    down = c("ADAM10", "SORL1"),
    note = "아밀로이드 경로 vs α-secretase/재활용. 뉴런 APP mRNA 와 plaque 의 상관은 약하다고 알려짐"
  ),
  A2_plaque_induced = list(
    target = "6e10", name = "Plaque-induced genes (bulk)", cells = "ALL", signed = TRUE,
    up = c("C4B", "C1QA", "C1QB", "C1QC", "CTSS", "CTSZ", "CTSH", "CD68", "TREM2", "TYROBP", "GFAP", "VIM",
           "CLU", "APOE", "SERPINA3", "ITGAX", "LGALS3", "B2M", "HEXB", "LY86", "FCER1G", "LAPTM5", "CD74"),
    down = character(0),
    note = "Chen 2020 Cell (공간전사체 PIG). plaque 주변 보체·산화·염증"
  ),
  A3_microglia_ARM = list(
    target = "6e10", name = "미세아교 아밀로이드 반응 (ARM/DAM)", cells = PG_MICRO, signed = TRUE,
    up = c("TREM2", "APOE", "SPP1", "GPNMB", "CD9", "LPL", "ITGAX", "CST7", "CLEC7A", "MYO1E", "PPARG", "APOC1", "AXL"),
    down = c("P2RY12", "CX3CR1", "TMEM119", "SELPLG"),
    note = "Keren-Shaul 2017, Sala Frigerio 2019. 항상성 마커는 반대 방향"
  ),

  ## ---- AT8 (pTau Ser202/Thr205) ----
  T1_tau_kinase = list(
    target = "AT8", name = "Tau 인산화 효소 vs 탈인산화 (흥분성 뉴런)", cells = PG_EXC, signed = TRUE,
    up = c("MAPT", "GSK3B", "CDK5", "CDK5R1", "MARK4", "DYRK1A", "CSNK1D", "FYN"),
    down = c("PPP2CA", "PPP2R2A", "PIN1"),
    note = "AT8 에피토프(S202/T205) 를 인산화하는 GSK3β·CDK5, PP2A 가 탈인산화"
  ),
  T2_neuron_synapse_loss = list(
    target = "AT8", name = "시냅스·활동 유전자 소실 (뉴런)", cells = PG_NEUR, signed = TRUE,
    up = character(0),
    down = c("SNAP25", "SYT1", "NRGN", "VGF", "NPTX2", "BDNF", "SST", "CAMK2A", "SCG2", "CRH"),
    note = "Mathys 2019/2023, Otero-Garcia 2022. tangle 많은 피질에서 감소"
  ),
  T3_microglia_tau = list(
    target = "AT8", name = "Tau 동반 미세아교 염증", cells = PG_MICRO, signed = TRUE,
    up = c("CD74", "HLA-DRA", "C1QA", "C1QB", "IL1B", "NFKBIA", "CCL3", "CCL4", "TNF", "SPP1"),
    down = character(0),
    note = "tau-associated microglia (Gerrits 2021 AD2 등). 6e10 과도 상관할 것"
  ),

  ## ---- NeuN (RBFOX3; 뉴런 밀도) ----
  N1_neuron_vs_glia_bulk = list(
    target = "NeuN", name = "뉴런/교세포 비 (bulk)", cells = "ALL", signed = TRUE,
    up = c("RBFOX3", "SNAP25", "SYT1", "STMN2", "GAP43", "NEFL", "NEFM", "CELF4", "RBFOX1", "SYP"),
    down = c("GFAP", "AQP4", "MBP", "PLP1", "CSF1R", "P2RY12"),
    note = "SEA-AD 는 NeuN FANS 로 뉴런을 일정 비율로 맞춰 sort → 구성비 신호가 줄어 있을 수 있음"
  ),
  N2_RBFOX3_neuron = list(
    target = "NeuN", name = "RBFOX3 자체 (뉴런 내)", cells = PG_NEUR, signed = TRUE,
    up = c("RBFOX3"), down = character(0),
    note = "NeuN 항원 유전자. 뉴런당 발현이 줄면 염색 면적도 줄 수 있음"
  ),

  ## ---- GFAP (성상세포 반응) ----
  G1_GFAP_astro = list(
    target = "GFAP", name = "GFAP 자체 (성상세포)", cells = PG_ASTRO, signed = TRUE,
    up = c("GFAP"), down = character(0), note = "GFAP 항원 유전자"
  ),
  G2_reactive_astro = list(
    target = "GFAP", name = "반응성 성상세포 (DAA)", cells = PG_ASTRO, signed = TRUE,
    up = c("GFAP", "VIM", "CD44", "CHI3L1", "SERPINA3", "OSMR", "C3", "S100B", "CRYAB", "HSPB1", "TNC", "CLU", "MAOB", "AQP4"),
    down = c("SLC1A2", "GJA1", "SLC1A3"),
    note = "Habib 2020, Escartin 2021"
  ),

  ## ---- aSyn (보너스) ----
  S1_SNCA_dosage = list(
    target = "aSyn", name = "시누클레인 유전자 (뉴런)", cells = PG_NEUR, signed = TRUE,
    up = c("SNCA", "SNCG"), down = c("SNCB"),
    note = "SNCA 양 ↑ → 응집. β-syn 은 응집 억제. 단 Lewy body 뉴런은 소실되어 bulk 에서는 반대일 수 있음"
  ),
  S2_PD_lysosome = list(
    target = "aSyn", name = "PD/DLB 위험·리소좀 유전자 (뉴런)", cells = PG_NEUR, signed = FALSE,
    up = c("LRRK2", "GBA", "GBA1", "SCARB2", "TMEM175", "ATP13A2", "VPS35", "CTSD", "PINK1", "PRKN", "PARK7",
           "DNAJC6", "SYNJ1", "GCH1", "CHCHD2", "RAB39B", "FBXO7"),
    down = character(0),
    note = "방향 불확실 (위험 변이는 기능 소실/획득 섞임). cor_genes 로 유전자별로 볼 것"
  ),

  ## ---- pTDP43 (보너스, LATE) ----
  D1_TDP43_LOF = list(
    target = "pTDP43", name = "TDP-43 기능 소실 표적 (뉴런)", cells = PG_NEUR, signed = TRUE,
    up = c("TARDBP"),
    down = c("STMN2", "UNC13A", "ELAVL3", "KCNQ2", "POLDIP3", "AGRN", "SYT7", "PFKP", "ATG4B", "CAMK2B"),
    note = "핵 TDP-43 소실 → cryptic exon → NMD 로 mRNA 감소 (Klim 2019, Ma 2022, Brown 2022). gene count 로는 cryptic exon 자체는 안 보임"
  ),
  D2_LATE_risk = list(
    target = "pTDP43", name = "LATE 위험 유전자 (bulk)", cells = "ALL", signed = FALSE,
    up = c("TMEM106B", "GRN", "ABCC9", "KCNMB2", "TARDBP"), down = character(0),
    note = "Nelson 2019 LATE, GWAS. 방향 불확실"
  )
)

# 세트 하나 → 유전자 부호 (+1 / -1), 데이터에 있는 유전자만
patho_signs <- function(s, genes) {
  v <- c(setNames(rep(1, length(s$up)), s$up), setNames(rep(-1, length(s$down)), s$down))
  v <- v[!duplicated(names(v))]
  v[names(v) %in% genes]
}

# 표: 세트 × 유전자 (결과 해석·노트용)
patho_table <- function() {
  do.call(rbind, lapply(names(PATHO_SETS), function(id) {
    s <- PATHO_SETS[[id]]
    g <- c(s$up, s$down)
    data.frame(set = id, target = s$target, name = s$name, gene = g,
               sign = c(rep(1, length(s$up)), rep(-1, length(s$down))),
               cells = paste(s$cells, collapse = ","), signed = s$signed)
  }))
}
