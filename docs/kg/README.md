# AD 병리 KG seed: 2025년 IF≥15 논문 (검색일 2026-12-16)

`papers_2025.tsv`: 논문 목록. `genes_reported`에는 초록, 저널 페이지, 보도자료에서 **확인된 유전자만** 넣었다. TBD = supplementary에서 추출해야 함.

## 타깃별 커버리지

| 타깃 | 2025 IF≥15, 인간 snRNA 직접 근거 | 비고 |
|---|---|---|
| Aβ | van Olst *Nat Med* (spatial+scRNA), Liu *Cell* | Albertini *Nat Neurosci*: SPP1 (xenograft) |
| pTau | Liu *Cell*, *Nat Commun* temporal cortex/WM | Cell Reports 2025 L2/3 IT (CBLN2, LINC00507): IF<15라 제외 |
| NeuN | Liu *Cell* (RELN⁺ 뉴런 erosion) | Mol Neurodegener 2025 MEF2C/ATP8B1/RELN: IF≈14.9, 경계 |
| GFAP | 없음 (snRNA) | Ferrari-Souza *Nat Neurosci*: Aβ→microglia→astrocyte→pTau 인과 edge |
| α-syn | **없음** | PsychAD *Nature* (AD/DLBD/PD 공유 signature)는 2026-09 출판이라 조건 밖 |
| pTDP-43 | 없음 (AD snRNA) | *Nat Neurosci* 2025 두 편 (ALS/FTD): TLX1, ELK1, SIX3, SFPQ, NEFL, TMEM106B |

## 다음 단계
1. TBD 논문(van Olst, Nat Commun)의 supplementary DE/모듈 표를 받아 유전자 목록을 채운다.
2. α-syn, GFAP, TDP-43은 조건을 완화(2023–2025년, 또는 IF≥10)해 보강할지 결정한다.
   후보: Serrano-Pozo 2024 *Nat Neurosci* astrocyte, Mathys 2024 *Nature*, SEA-AD 2024 *Nat Neurosci*.
