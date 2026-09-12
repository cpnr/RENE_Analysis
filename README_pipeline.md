# IBD Analysis Pipeline — 코드 레퍼런스

Gd-doped LS 검출기 IBD 분석 (n-Gd / n-H 두 채널). ROOT/C++ 매크로.

> 이 문서에 없는 `.C` 파일은 대부분 일회성 진단/디버깅 스크립트입니다. 용도가
> 불확실한 것들은 `archive/`로 옮기지 않고 그대로 뒀습니다 (실수로 아직 쓰는
> 스크립트를 지울 위험이 있어서). 확실히 다 쓴 것만 `archive/`로 옮깁니다
> (예: `RawPromptCompare.C` — 이번 세션 중 중단, 다른 방법으로 결론 남).

---

## 0. 데이터 흐름

```
RAW PRD ──Step1──> Step1/parts ──Step2──> Step2/parts ──Step3+4──> Step3/step3·step4
 (원시)            (이벤트,full)         (clean,slim)            (페어링·multiplicity)
                                                                      │
                          탐색도구(ScanCuts/SpecVsCut/…) ←─ Step2 ───┤
                          그림(DrawIBD/DrawStep…)        ←─ step3/4 ──┘
```

- **Step1/Step2는 채널 무관**(공유). **Step3/Step4만 채널별**(태그 `_nGd`/`_nH`).
- 모두 **resumable**(subrun parts, 이미 된 건 skip).
- 탐색 도구는 Step2를 직접 읽어 메모리 페어링 → **컷 변경 즉시 반영(RunBoth 불필요)**.

---

## 1. 설정 (essential/)

| 파일 | 내용 |
|------|------|
| `PathCondition.h` | **경로** `SAMPLE_DIR`, `RAW_DIR` — 서버 이전 시 여기 2줄만 수정 |
| `AnalysisCondition.h` | 컷(S1/S2/DT/ISO), `SetChannel()`, `ChannelTag()`, 구조체 |
| `StepProfiler.h` | `printProgress`, 리소스 프로파일 |
| `Step1Reader.h` | `OpenStep1Events()` — merged/parts 자동 |
| `Step2Reader.h` | `OpenStep2Clean()`, `LoadCleanSingles()` — parts/single·slim/full 자동 |
| `Format.cc`, `helper_functions.cc`, `variables_for_production.hh` | raw IO (Step1) |

**채널 전환** `SetChannel(CH_NGD/CH_NH)` 가 S2창·DT·ISO를 바꿈. S1(prompt)은 공통 상수.

---

## 2. 생산 파이프라인

### AnalysisStep1.C
```cpp
AnalysisStep1(int run, int startSubrun=0, int endSubrun=60000, bool mergeEvents=false)
```
RAW PRD → subrun parts (veto/carry 계산). `mergeEvents=true`면 옛 방식 full T_Event 병합(느림); 기본 light(T_LiveTime만).
- 출력: `Step1/parts/step1_Run<run>_sub<sid>.root`, `Step1/step1_Run<run>.root`(LiveTime)

### AnalysisStep2.C
```cpp
AnalysisStep2(int run, int startSubrun=0, int endSubrun=60000, double veto_cut_us=150.0)
```
Step1 → clean 이벤트(slim: evt_id,sub_id,t_us,q0,q1) + T_Muon/T_AfterMuon. resumable(subrun별 skip).
- 출력: `Step2/parts/step2_Run<run>_sub<sid>_veto<v>.root`

### AnalysisStep3_v2.C / AnalysisStep4_v2.C  (단일 채널)
```cpp
AnalysisStep3_v2(int run, int startSubrun=0, int endSubrun=99999, double veto_cut_us=150.0, TString tag="")
AnalysisStep4_v2(int run, TString tag="")
```
Step3=페어링(coincidence+off-window), Step4=multiplicity. `tag`="_nGd"/"_nH"면 채널 컷 적용+파일명 태그.
- 출력: `Step3/step3_Run<run><tag>.root`, `step4_Run<run><tag>.root`

### RunBothChannels.C  ★권장
```cpp
RunBothChannels(int run, double veto_cut_us=150.0)
```
Step2 **1회 로드** → 두 채널 Step3+Step4를 메모리에서 동시 생성 (효율적).
- 출력: step3/step4 `_nGd`, `_nH` 4개

---

## 3. 그림 (step3/step4 필요)

### DrawIBD.C
```cpp
DrawIBD(int run, TString tag="", double veto_cut_us=150.0)
```
3페이지 PDF: Overlay(dT/Prompt/Delayed) + Pair list + CutFlow. `tag`로 채널 선택(SetChannel 자동, dT피팅·Delayed X범위 자동).
- 내부 함수(단독 호출 가능): `DrawOverlay(run, pdf, SubtractOnly, tag)`, `ShowPairs(run, nPrint, useStep4, pdf, tag)`, `DrawCutFlow(run, veto, pdf, tag)`, `DrawSingles`, `DrawEventDisplay`
- 출력: `IBD_Run<run><tag>.pdf`

### DrawBothChannels.C
```cpp
DrawBothChannels(int run, double veto_cut_us=150.0)
```
두 채널 DrawIBD를 한 번에 → `IBD_Run<run>_nGd.pdf`, `_nH.pdf`

### DrawStep3.C / DrawStep4.C
```cpp
DrawStep3(int run, TString tag="")    // 페어링 결과(dT피팅 포함)
DrawStep4(int run, TString tag="")    // 최종 선택 결과
```

---

## 4. 분석/탐색 도구 (Step2 직접 — RunBoth 불필요)

### AccidentalRate.C
```cpp
AccidentalRate(int run, TString tag="", double veto_cut_us=150.0)
```
rate-product 우발(N_p·N_d·ΔT/T_live) vs off-window 교차검증. 콘솔 출력.

### ScanCuts.C
```cpp
ScanCuts(int run, int channel=CH_NGD, double veto_cut_us=150.0)
```
DT_ACCI × ISO_PRE × ISO_POST 격자 스캔 → 표(Clean, Mult.Rej%, Acci/Clean). 격자는 파일 상단 편집.

### SpecVsCut.C
```cpp
SpecVsCut(int run, int channel=CH_NGD, double veto_cut_us=150.0)
```
**Multiplicity 강도(배율 0/0.5/1/1.5/2)** 를 바꿔가며 Prompt·Delayed 스펙트럼 오버레이 + ε_mult.
배율=채널 기본 ISO_PRE/POST에 곱. 상단 `isoList` 편집.
- 출력: `SpecVsCut_Run<run><tag>.pdf`

### EffCutFlow.C
```cpp
EffCutFlow(int run, int channel=CH_NGD, double veto_cut_us=150.0)
```
AmBe 신호 효율: (0)coincidence→(1)+E창→(2)+multiplicity 누적. ε_E·ε_mult·ε_T·ε_total 표 + 스펙트럼.
주의: ε_E는 분모(전체 포획)를 봉우리 fit으로 잡아야 정확.

### DiagPrompt.C
```cpp
DiagPrompt(int run, int channel=CH_NH, double veto_cut_us=150.0)
```
Prompt 구조가 artifact인지 판별: raw singles vs clean pair vs accidental 오버레이.
singles=accidental면 페어링 artifact 아님.

### EnergyConversion2.C
```cpp
EnergyConversion2()
```
에너지 캘리브레이션 fit (Zn65/n-H/Co60/n-Gd) → `_NPE_MEV` 산출.

---

## 4-1. 검증/진단 도구 (2026-08 세션 추가)

### AllCandidatePairing.C
```cpp
AllCandidatePairing(int run, int channel=CH_NGD, double veto_cut_us=150.0)
```
Nearest-neighbor vs all-candidates pairing 비교(콘솔). all-candidates가 이미 `RunBothChannels.C`에 반영되어 있어 지금은 검증/참고용.

### MultiplicityDiag.C
```cpp
MultiplicityDiag(int run|TString runTag, int channel=CH_NGD, double veto_cut_us=150.0)
```
Step4 페어의 S1/S2 주변 gap 분포(ISO_PRE/POST 컷 라인 포함) + 기각률. 병합런은 `"004237+004238"` 같은 문자열 태그로 호출.

### PromptCutFlowFig.C
```cpp
PromptCutFlowFig(int run, int channel=CH_NGD, double veto_cut_us=150.0, int subrunStride=10)
```
RENO Fig 6.5 스타일 누적 cut flow (No cut→Muon Veto→IBD pairing→Trig Veto), S1 에너지창 없이 raw 스펙트럼. `subrunStride`로 "No cut" 단계만 샘플링(속도).

### MuonRecoveryRate.C
```cpp
MuonRecoveryRate(int run, double dtMaxUs=1000.0, int subrunStride=10, double veto_cut_us=150.0, double displayBinUs=5.0, int run2=-1)
```
Muon 태깅 후 경과시간별 rate 회복 곡선(at-risk censoring 보정) → veto_cut_us 마진 검증. `run2`로 병합런 지원.

### MuonRateExact.C
```cpp
MuonRateExact(int run)
```
Full-scan(샘플링 없음) 정확한 muon rate. `MuonRecoveryRate.C`의 샘플링 추정치 검증용.

### IsolationEfficiency.C
```cpp
IsolationEfficiency(int run, int channel=CH_NGD, double veto_cut_us=150.0)
```
Isolation(multiplicity) 컷으로 인한 **효율 손실**(muon veto와 달리 live time이 아니라 신호 손실) 추정: `eps_iso = exp(-R_LL × (ISO_PRE+ISO_POST))`.

### AcciDt.C
```cpp
AcciDt(int run, int channel=CH_NGD, double veto_cut_us=150.0, int subrunStride=1)
```
Off-window(control sample) dT/Prompt/Delayed 분포를 coincidence와 겹쳐 그림 — accidental 추정 방법론 자체를 시각적으로 검증. `subrunStride>1`이면 Step2 subrun 파일을 샘플링(빠른 미리보기).

### RateOverTime.C
```cpp
RateOverTime(int run, double veto_cut_us=150.0)
```
Subrun별 rate 추이(Step1 T_LiveTime 기준) — Step1/Step2 동기화 어긋남·라이브 run 이상 진단용 (4238 이슈에서 사용).

---

## 5. 채널/태그 규칙

- `tag` / `channel`: `"_nGd"`·`CH_NGD`(0), `"_nH"`·`CH_NH`(1)
- n-Gd: S2 [7.77,9.36] MeV, DT [1,100]µs, ISO 200/400, τ≈25µs
- n-H : S2 [2.15,3.01] MeV, DT [1,400]µs, ISO 600/1000, τ≈171µs
- S1(prompt, 공통): AmBe효율용 [4.75,7.125] / BKG·IBD용 [1.2,12] — `AnalysisCondition.h`에서 전환

---

## 6. 표준 워크플로우

```bash
# 생산 (다음 런부터, 새 subrun만 처리)
root -l -b -q 'AnalysisStep1.C(<run>)'
root -l -b -q 'AnalysisStep2.C(<run>)'
root -l -b -q 'RunBothChannels.C(<run>)'
root -l -b -q 'DrawBothChannels.C(<run>)'

# 컷 탐색 (RunBoth 불필요, 새 root 프로세스로)
root -l -b -q 'SpecVsCut.C(<run>, CH_NGD)'
root -l -b -q 'ScanCuts.C(<run>, CH_NH)'
```
