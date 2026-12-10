# RENE Analysis

Last Modified by Junkyo Oh December 8, 2026

RENE 검출기(20인치 PMT 2개 + VETO 패널) 데이터 분석 코드입니다.
20인치 PMT와 VETO 패널은 서로 다른 Digitizer를 사용중입니다.
VETO Detector를 사용하지 않는경우 소스코드에서 별도로 주석처리하시거나, 커맨드 라인을 지우시면 됩니다. (PR 요청 X)

Source 분석과 IBD 분석은 같은 Step1/Step2를 공유합니다.
- 실행이 되지 않는 경우, 경로와 ROOT 버전을 먼저 확인해 주시기 바랍니다.

아래에서 `<...>` 로 적힌 부분은 본인 값으로 바꿔 넣습니다. (예: `<run>` → `4221`)

## 1. 준비

- ROOT 6.28 이상이 필요합니다.
- 모든 명령은 저장소 최상위 폴더에서 실행합니다.
- 경로는 모두 상대 경로이고, 데이터 위치는 `Data/` 입니다.
  * 경로 정의는 `Essential/PathCondition.h`, cut 값은 `Essential/AnalysisCondition.h` 한 곳에 모여 있습니다.

## 2. 전처리 (Source 데이터, Pairing 공통)

```bash
root -l -b -q 'AnalysisStep1.C(<run>)'     # raw -> Pre-process. Charge/Time/Pulse shape 등을 저장합니다. (Data/Sample/Step1/)
root -l -b -q 'AnalysisStep2.C(<run>)'     # Saturation, Flasher, Muon 이벤트를 태깅합니다.            (Data/Sample/Step2/)
```

`./ExecuteStep.sh <start run> <end run>` 은 `RunList.dat`에 있는 run을 Step1 → Step2 → 페어링까지 실행합니다.
(`RunList.dat`은 run 번호 목록 입니다. 사용자에 맞게 수정해서 쓰시면 됩니다.)

## 3. Source 분석

1. `root -l -b -q 'Source/SourceSpectra.C(<run>)'` => 한 run의 Energy spectrum (Hz/bin). Source run과 배경 run 각각 실행합니다.
2. `root -l -b -q 'Source/SourceBkgSubtraction.C(<source run>, <bkg run>, "<source name>")'` => 배경을 제거한 뒤 피크를 피팅합니다.
3. `root -l -b -q 'Source/EnergyConversion2.C'` => NPE <-> MeV 변환 함수 피팅. 입력은 `Source/CalibrationPoints.dat` 입니다.
4. `root -l -b -q 'Source/EnergyLinearity.C'` => MeV vs NPE 그래프를 그립니다.

- `<source name>` 은 `Source/SourceFitRange.dat` 첫 열의 이름입니다. (예: `"^{60}Co"`, `"^{137}Cs"`, `"n-H,AmBe(n-Gd)"`; 피크가 여러 개면 쉼표로 나열)
- 피팅 범위는 `Source/SourceFitRange.dat`에 있습니다. 새 선원이나 다른 gain이면 이 파일에 줄을 추가하거나 범위를 고칩니다.
- 2번 결과(피크 NPE, 분해능)는 `Data/Sample/Results_Step2/FitResults_Summary.csv`에 쌓입니다. 이 값을 `Source/CalibrationPoints.dat`에 옮겨 적고 3번을 실행합니다.
- 3번에서 나온 p0, p1을 `Essential/AnalysisCondition.h`의 `_CAL_P0`, `_CAL_P1`에 넣으면 전체 분석의 MeV 축이 바뀝니다.
- 그 밖: `SourceDelayed.C`(중성자 선원의 delayed 스펙트럼), `CalibrationDataPanel.C`, `MeVFitZ5mm.C`, `SourceScan2025.C`(위치 스캔).

### Source energies
선원 에너지는 아래 자료를 참조했습니다.
NNDC NuDat 3 (https://www.nndc.bnl.gov/nudat3/), IAEA Live Chart of Nuclides (https://www-nds.iaea.org/livechart/), LNHB DDEP 권고값 (http://www.lnhb.fr/home/nuclear-data/nuclear-data-table/).

## 4. IBD 분석 (Pairing)

```bash
root -l -b -q 'RunBothChannels.C(<run>)'                         # 페어링 + 선택 (n-Gd, n-H)  (Data/Sample/Step3/)
root -l -b -q 'MergeStep4.C("<run list file>", "<tag>")'         # run 합치기. run list file: run 번호가 한 줄에 하나씩 있는 텍스트 파일
root -l -b -q 'IBD/FinalResult.C("<tag>", <live days>)'          # 최종 스펙트럼/rate
```

뮤온 veto 창 기본값은 500 µs (`MUON_VETO_US`)입니다. `RunBothChannels.C(<run>, 150)`처럼 다른 값을 주면 파일 이름에 `_veto150`이 붙습니다.

## 5. 폴더

| 폴더 | 내용 |
|---|---|
| (최상위) | 공통 파이프라인: `AnalysisStep1.C`, `AnalysisStep2.C`, `RunBothChannels.C`, `MergeStep4.C`, `DrawBothChannels.C` |
| `Essential/` | Common header: Path, Cut value |
| `Source/` | Source energy spectrum, Peak value extraction, Energy conversion |
| `IBD/` | IBD Candidate, cut study, Accidental, Background estimation |
| `Veto/` | VETO 패널 (Plastic scintillator + 2inch PMT (Hamamatsu)) |
| `PSD/` | Pulse shape discrimination (미완성, Update 중) |
| `PMT/` | PMT Response, Flasher events, Saturation |
| `Monitor/` | Rate per run, Time series monitoring |
| `Checks/` | Regression test: `root -l -b -q Checks/Regress.C` (주 파이프라인을 고친 뒤 실행) |
| `Diagnostics/` | 일회용 점검 매크로 (사용 X) |
| `Legacy/` | 예전 버전 코드 보관 (사용 X, `Legacy/README.md`) |

## 빠른 사용 가이드 (Source)

모든 명령은 저장소 최상위 폴더에서 실행합니다.

### 0. 경로 설정 (코드 수정 없음)

심볼릭 링크 두 개를 만듭니다.

```bash
mkdir -p Data results
ln -s <raw 데이터 폴더> Data/Raw
ln -s <결과를 쌓을 폴더> Data/Sample
```

* `Data/Raw`는 raw 데이터(`Data/Raw/<6자리 run 번호>/...`), `Data/Sample`은 결과가 쌓이는 곳입니다(쓰기 권한 필요).

### 1. AnalysisStep1.C → AnalysisStep2.C (Source run과 배경 run 둘 다)

```bash
root -l -b -q 'AnalysisStep1.C(<source run>)'
root -l -b -q 'AnalysisStep2.C(<source run>)'
root -l -b -q 'AnalysisStep1.C(<bkg run>)'
root -l -b -q 'AnalysisStep2.C(<bkg run>)'
```

### 2. Source/SourceSpectra.C (스펙트럼 만들기, Source run과 배경 run 각각)

```bash
root -l -b -q 'Source/SourceSpectra.C(<source run>)'
root -l -b -q 'Source/SourceSpectra.C(<bkg run>)'
```

- 주의: Source run과 배경 run 둘 다 돌려야 3번이 됩니다.

### 3. Source/SourceBkgSubtraction.C (배경 차감 + 피크 피팅)

```bash
root -l -b -q 'Source/SourceBkgSubtraction.C(<source run>, <bkg run>, "<source name>")'
```

* 예 (RENE, AmBe run 4221, 배경 run 4084): `root -l -b -q 'Source/SourceBkgSubtraction.C(4221, 4084, "n-H,AmBe(n-Gd)")'`
* 결과는 `Data/Sample/Results_Step2/`에 나옵니다: 그림은 `Summary_Src<source run>_Bkg<bkg run>.pdf`, 피크 값은 `FitResults_Summary.csv`.
* 피팅 범위를 바꾸려면 `Source/SourceFitRange.dat`를 고칩니다.
* 에너지 변환 함수까지 다시 구할 때만 `Source/EnergyConversion2.C`를 추가로 돌립니다(입력은 `Source/CalibrationPoints.dat`).

### 단계별 실행 및 출력

| 단계 | 나오는 것 | 그림 |
|---|---|---|
| `AnalysisStep1.C`, `AnalysisStep2.C` | 이벤트 파일 (`.root`) | 없음 |
| `Source/SourceSpectra.C` | 스펙트럼 히스토그램 파일 `Result_Run<run>.root` | 없음 |
| `Source/SourceBkgSubtraction.C` | `Summary_Src<source run>_Bkg<bkg run>.pdf` + `FitResults_Summary.csv` | PDF |
