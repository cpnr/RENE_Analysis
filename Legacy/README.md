# Legacy

예전 버전의 분석 코드를 버전별로 보관합니다. 참고용이며 현재 데이터 형식에서는 돌지 않습니다.

| 폴더 | 시기 | 출처 | 내용 |
|---|---|---|---|
| `V1ProdNormalRun/` | 2025-11 | ohjunkyo/RENE_Analysis_Code | `prod_NormalRun_v3/v4`, `Draw_NormalRun_v5`, `Draw_SubRun_v5`, `src/` |
| `V2PairingCode/` | 2025-12-04 | ohjunkyo/RENE_Analysis_Code (`PairingCode/`) | 첫 Step1–4 페어링 코드 |
| `V3PairingCode/` | 2025-12-07 | ohjunkyo/Pairing-Code | 수정된 Step1–4, `Check_SubRunStability6` |
| `V4Step3Step4/` | 2026 | 이 저장소 | 단일 채널 `AnalysisStep3/4` |
| `V5Step3Step4V2/` | 2026 | 이 저장소 | `AnalysisStep3_v2/4_v2`, `DrawStep2_v6`, `DrawStep3/4` |

현재 버전은 최상위의 `AnalysisStep1.C`, `AnalysisStep2.C`, `RunBothChannels.C` (n-Gd, n-H 동시 처리)입니다.

`MergeDebug4238/`는 run 4238 병합 문제를 볼 때 쓴 스크립트, `BuildProducts/`는 옛 빌드 부산물입니다. `Local/`은 git에 올라가지 않는 옛 결과 파일(그림, 보고서, 옛 Step1/Step2 출력)입니다.
