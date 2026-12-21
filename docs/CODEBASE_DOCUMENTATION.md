# digiAnalysis — Code Documentation

> Documents the code base **as of commit `f650b0b` ("Plots capable", 1 Dec 2026)**,
> the parent commit of the `claudeoptimization` branch.
> For the memory/speed changes made on top of it see
> [`CHANGES_claudeoptimization.md`](CHANGES_claudeoptimization.md).

---

## 1. Purpose

`digiAnalysis` is a C++/ROOT library and a set of analysis programs for data
recorded with **CAEN digitizers (V1730 / DT57xx family) through CoMPASS**.
It reads the CoMPASS ROOT output (one tree entry per trigger, including the
full digitised waveform), sorts the hits in time, evaluates energies, PSD and
pulse-shape parameters from the waveforms, builds coincidence pairs between
channels and produces histograms / plots.

Typical use cases found in `test/`:

* energy / PSD / mean-time 2D plots of scintillators (NaI, CsI, CeBr, GGAG, LaBr)
* single-photo-electron (SPE) search and fitting
* moving-baseline correction, FFT-based baseline studies
* two/multi channel coincidences, saving coincidence pairs to new ROOT files

---

## 2. Repository layout

```
CMakeLists.txt        build description (library + one executable per test file)
inc/                  headers
  includes.hh         common STL + ROOT includes
  globals.h           global analysis parameters (extern)
  WaveForm.h          waveform class
  singleHits.h        one digitizer hit (+ waveform)
  Pair.h              two coincident hits
  PSBar.h             plastic scintillator bar (stub)
  Analysis.h          file loading, sorting, pairing
  diffWaveFrom.h      derivative waveform (declared only, not built)
  DictLinkDef.h       ROOT dictionary link definitions
src/                  implementations (globals.cpp, WaveForm.cpp, singleHits.cpp,
                      Pair.cpp, PSBar.cpp, Analysis.cpp, diffWaveForm.cpp = empty)
test/                 30 analysis programs (Test_*.cpp), one executable each
.vscode/, .cache/     editor settings / clangd index (not part of the build)
```

---

## 3. Building

Requirements: CMake ≥ 3.5, a C++17 compiler, ROOT 6 with the `Spectrum`
component (and the FFTW plugin, which ROOT uses for `TVirtualFFT`).

```bash
mkdir build && cd build
cmake ..            # options: -DWAVES=ON|OFF -DSMOOTH=ON|OFF -DCFD=ON|OFF
make -j4
```

| CMake option | Default | Effect |
|---|---|---|
| `WAVES`  | ON  | Defines `WAVES`: hits carry a `WaveForm`, waveform-based energies are evaluated. With `WAVES=OFF` only list-mode values are read (7 test programs then do not compile because they use waveform functions without `#ifdef WAVES`). |
| `SMOOTH` | OFF | Defines `SMOOTH`: the `WaveForm` constructors also fill `tracesSmooth` with a moving average of size `smoothBoxSz`. |
| `CFD`    | OFF | Defines `CFD` (no code uses it at this commit; `SetCFD()` is empty). |

The build produces:

* `libdigiAnalysisLib.so` — all `src/*.cpp` plus the ROOT dictionary
  `G__digiAnalysis.cxx` (generated from `WaveForm.h`, `singleHits.h`, `Pair.h`,
  `PSBar.h` with `DictLinkDef.h`). The dictionary allows `WaveForm`,
  `singleHits`, `Pair` and `PSBar` objects to be written to / read from ROOT
  files.
* one executable per `test/*.cpp` (named after the file).

At this commit no `CMAKE_BUILD_TYPE` is set, so a plain `cmake ..` compiles
**without optimisation** (`-O0`).

---

## 4. Input data format (CoMPASS ROOT output)

`Analysis::LoadData` opens the file and looks for the first tree that exists,
in this order:

| Tree | Meaning |
|---|---|
| `Data_F` | CoMPASS *filtered* data (default output) |
| `Data_R` | CoMPASS *raw* data |
| `Data_Pair` | file written by this library (`Test_SavePairs*`), one `digiAnalysis::Pair` per entry in branch `pair` |
| `Data` | other / older output |

Branches read from the CoMPASS trees:

| Branch | Type | Meaning |
|---|---|---|
| `Channel`     | `UShort_t`  | digitizer channel |
| `Timestamp`   | `ULong64_t` | trigger time stamp in **ps** |
| `Board`       | `UShort_t`  | board number |
| `Energy`      | `UShort_t`  | long-gate charge (energy) computed by the firmware |
| `EnergyShort` | `UShort_t`  | short-gate charge (for PSD) |
| `Samples`     | `TArrayS`   | the digitised waveform, **10000 samples** in the data used here (read only with `WAVES`) |

(`Flags` and other branches are ignored.) A 10000-sample waveform is 20 kB in
the file (16-bit samples) and **80 kB in memory** once converted to
`std::vector<double>`.

---

## 5. Global parameters — `globals.h / globals.cpp`

All in namespace `digiAnalysis`, defined in `src/globals.cpp`. They can be
changed at run time before loading data (e.g. `digiAnalysis::GateStart = 400;`).
Several alternative parameter sets are kept there as comments.

| Variable | Value at this commit | Meaning |
|---|---|---|
| `nSampleBL`      | 128  | samples used to compute the baseline |
| `smoothBoxSz`    | 100  | default smoothing kernel size |
| `GateStart`      | 970  | start sample of the integration gates |
| `GateLenLong`    | 1250 | long gate length (energy) |
| `GateLenShort`   | 80   | short gate length (PSD) |
| `GateMeanTime`   | 600  | window after `TriggerTime` used for the mean time |
| `TriggerTime`    | 990  | trigger position in the waveform |
| `noiseLevelPP`   | 15   | samples with \|value\| below this are ignored for the mean time |
| `PairCoincWindow`| 2000 | coincidence window in **ns** for `CreatePairs` |
| `nSampleMovBL`   | 64   | window of the moving baseline |
| `EvalNormFactor` | 10   | scales waveform energies to digitizer units |
| `BLError`        | 0.6  | max. change of the moving baseline before it is frozen |

---

## 6. Classes

### 6.1 `digiAnalysis::WaveForm` (`WaveForm.h/.cpp`, `TObject`)

Holds one waveform and everything derived from it.

**Data members**

| Member | Content |
|---|---|
| `traces` | baseline-subtracted, sign-inverted trace (`baseline − raw`, pulses are positive) |
| `tracesSmooth` | smoothed trace (`SetSmooth`) |
| `tracesNorm` | unused |
| `tracesFFT`, `tracesFFTPhase` | amplitude and phase spectrum (`SetTracesFFT`) |
| `tracesMovBLCorr` | moving-baseline corrected trace (`SetTracesMovBLCorr`) |
| `meantime` | log10 of the charge-weighted mean time relative to `TriggerTime` (negative sign if before the trigger) |
| `baseline` | baseline that was subtracted |
| `scale`, `blStart` | normalisation factor (unused), first baseline sample |
| `fitFunc` | `TF1*` of the last fit |
| static `fft`, `ifft` | shared `TVirtualFFT` plans (FFTW) |

**Constructors**

* `WaveForm()` – empty.
* `WaveForm(TArrayS*)` – from the CoMPASS samples: baseline from `nSampleBL`
  samples before `GateStart`, `traces = baseline − sample`, mean time over
  `[TriggerTime, TriggerTime+GateMeanTime]` using samples above `noiseLevelPP`.
* `WaveForm(const std::vector<double>)` – from a vector; if it still contains
  the raw baseline it is converted like the samples, otherwise copied.
* copy constructor (deep copy of traces, smooth, FFT; the `fitFunc` pointer is
  shared), concatenation constructor `WaveForm(wf1, wf2)` and averaging
  constructor `WaveForm(size, std::vector<WaveForm>)`.

Every constructor calls `InitFFT(size)` which creates the static FFT plans
(`"R2C M K"`, `"C2R M K"`) if they are null. The destructor clears all vectors
and **sets `fft`/`ifft` to nullptr without deleting them**.

**Main methods**

| Group | Methods | Description |
|---|---|---|
| Getters | `GetTraces()`, `GetTracesSmooth()`, `GetTracesFFT()`, `GetTracesFFTPhase()` | return a **copy** of the vector |
| | `GetMeanTime()`, `GetBaseLine()`, `GetSize()`, `IsFit()`, `GetFitPar(i)`, `GetFitParError(i)`, `GetFitFunction()`, `GetFitAt(x)`, `GetScale()`, `Is…Set()` | scalars / status |
| Setting traces | `SetWaveForm(vector)`, `SetWaveForm(vector, start, stop)`, `SetWaveForm(WaveForm)`, `SetWaveForm(WaveForm, start, stop, blstart, nsample)` | fill / replace traces (sub-range, re-baselined copy, …) |
| Smoothing | `SetSmooth()` (moving average, `smoothBoxSz`), `SetSmooth(size, "MovA"/"Gauss")`, `SetSmooth(vector)` | fill `tracesSmooth`; the Gaussian kernel has σ = size/10 |
| Baseline | `SetBaseLine(...)` (4 overloads), `EvalBaseLine(start, n)`, `ShiftWaveForm(BL)` | |
| Moving baseline | `SetTracesMovBLCorr()` | running mean over `nSampleMovBL` samples (frozen during pulses, `BLError`), low-pass filtered with FFT (first 10 bins), subtracted from `traces` → `tracesMovBLCorr`; mean time recomputed. Also creates `tracesSmooth` if missing. |
| Mean time | `SetMeanTime()`, `SetMeanTime(vector[, start, stop])` | |
| FFT | `SetTracesFFT()`, `SetTracesFFT("orig"/"smooth")`, `SetTracesFFT(vector)`, `ReSetTracesFFT(amp, phase)`, `EvalTracesFFT(vector)`, `EvalIFFT(amp, phase)` | each call creates a new `TVirtualFFT` and stores it in the static `fft`/`ifft` |
| Integration | `IntegrateWaveForm()` (long gate), `IntegrateWaveForm(a,b)`, `IntegrateWaveForm(vector,a,b)`, `IntegrateSmoothWaveForm(a,b)`, `IntegrateBLCorrWaveForm(a,b)` | |
| Shape | `EvalNoisePar2(a,b)` (decay parameter λ from the two halves of the window), `NormWaveForm()`, `ScaleWaveForm(s)`, `AddWaveForm`, `ConcatenateWaveForms`, `AverageWaveForms` (2 overloads), `SplitWaveForm(n)` | |
| Fits | `FitExponential(a,b)`, `FitExponential(nExp,a,b)`, `FitFunction(formula, parLimits, a, b)`, `PrintFitParameters()` | create a new `TF1` with `new` each call |
| Peaks | `DetectPeakValleys(thr[, start])` | peak / valley positions on `tracesSmooth` (if set) or `traces` |
| Plotting | `Plot()`, `Plot(vector, option)`, `Plot(vector, vector)` | draw on a canvas named `"canvas"` (reused, cleared); `Plot()` also draws baseline, short (green) and long (red) gates and the fit |

### 6.2 `digiAnalysis::singleHits` (`singleHits.h/.cpp`, `TObject`)

One hit (one tree entry).

| Member | Meaning |
|---|---|
| `hitNum` | position of the hit in the sorted index used by `LoadData` |
| `ChNum`, `Board`, `Timestamp` (ps), `Energy`, `EnergyShort` | copied from the tree |
| `PSD` | `1 − EnergyShort/Energy` |
| `WF` (`unique_ptr<WaveForm>`, WAVES) | the waveform |
| `evalEnergy`, `evalEnergyShort`, `evalPSD` (WAVES) | energies from the waveform: integral over the long / short gate of the best available trace (BL corrected › smoothed › raw), `/GateLenLong * EvalNormFactor` |

Constructors: default, copy (deep copy of the waveform), list-mode only, and
with `TArrayS*` or `WaveForm*` (WAVES) which build the waveform and evaluate
`evalEnergy`, `evalEnergyShort`, `evalPSD`.

Methods: getters for all members, `GetWF()` (**moves** the waveform out of the
hit), `GetWFPtr()` (non-owning pointer), `GetMeanTime()`, `DetectPeakValleys()`,
`SetWF(...)`, `SetSmoothWF(...)`, `SetEvalEnergy()`, `SetEvalEnergyShort()`,
`SetEvalPSD()`, `SetMovBLCorr()` (moving baseline correction + re-evaluation of
short energy and PSD), `SetX1X2()` (charge fractions in `[T,T+45)` and
`(T+80,T+300]`), `SetPSD()`, `Print()`.

### 6.3 `digiAnalysis::Pair` (`Pair.h/.cpp`, `TObject`)

Two coincident hits, **owned as deep copies** (`unique_ptr<singleHits>` each,
waveforms included).

* `SumEnergy` = sum of both energies; `PairDelTime` = time(lower channel) −
  time(higher channel) in ps.
* Hit selector used by all getters: `-1` first in time, `-2` second in time,
  `0` lower channel, `1` higher channel.
* Methods: `SetPair`, `ClearPair`, `GetHitPtr`, `GetPairHitCh/Time/Energy/
  EnergyShort/PSD`, `GetPairHitEvalEnergy/EvalEnergyShort/EvalPSD` (WAVES),
  `GetPairDelTime`, `GetPairEnergy()`, `GetPairEnergy(f1, f2)`, `Print()`.

### 6.4 `digiAnalysis::PSBar` (`PSBar.h/.cpp`)

Planned plastic-scintillator-bar class (near/far PMT). At this commit all
methods are stubs returning 0.

### 6.5 `digiAnalysis::Analysis` (`Analysis.h/.cpp`)

Owns all hits (`std::vector<std::unique_ptr<singleHits>> vecOfHits`) and pairs
(`std::vector<std::unique_ptr<Pair>> vecOfPairs`).

**Constructors** (all load the data immediately):

| Signature | Loads |
|---|---|
| `Analysis(file, numOfEvents=0, EThreshold=0)` | first `numOfEvents` hits in time order (0 = all) |
| `Analysis(file, start, numOfEvents=0, EThreshold=0)` | hits `start … start+numOfEvents` in time order |
| `Analysis(channel, file, start, numOfEvents=0, EThreshold=0)` | hits of one channel |

**`LoadData(start, numOfEvents, EThreshold)`** (all channels)

1. clear hits and pairs, open the file, find the tree (section 4);
2. clamp `start` / `numOfEvents` to the tree size (0 → all remaining);
3. CoMPASS trees: set branch addresses, `BuildIndex("Timestamp")`, then for
   `iev = start … start+numOfEvents` read entry `index[iev]` (**time order**)
   and keep it if `Energy >= EThreshold` (`hitNum = iev`);
4. `Data_Pair` trees: read every pair, store it in `vecOfPairs` and its two
   hits (first and second in time) in `vecOfHits`;
5. `Close()` the file.

**`LoadData(channel, start, numOfEvents, EThreshold)`** (one channel):
`BuildIndex("Channel", "Timestamp")`, find the first/last index position of the
channel, then read entries in index order, skipping other channels, until
`numOfEvents` hits above threshold were read.

**Other methods**

| Method | Description |
|---|---|
| `SortHits(major, minor="")` | sort `vecOfHits` by `"Energy"`, `"Time"`, `"Channel"`, `"Board"`, `"PSD"`, `"EvalEnergy"` |
| `CreatePairs(Ch1, Ch2[, window])` | for each hit of `Ch1`, the nearest hit of `Ch2` within `PairCoincWindow` (or `window`) ns forms a pair |
| `CreatePairs()` | any number of channels: walk through all hits in time order, pair each hit with the nearest next hit if it is in another channel and within `PairCoincWindow` |
| `FlattenPairs()` | replace `vecOfHits` by the hits stored in the pairs |
| `GetSingleHitsVec()` | reference to `vecOfHits` |
| `GetSingleHitsVec(channel)` | non-owning pointers to the hits of one channel |
| `GetSingleHit(i)` | **moves** a hit out of the vector |
| `SetSingleHit`, `DeleteHit`, `ResizeHitsVector` | edit the hit vector |
| `GetPairsVec()` | reference to `vecOfPairs` |
| `SaveData(file, channel)` | unfinished: creates a tree but writes nothing |

---

## 7. Typical workflow

```cpp
digiAnalysis::Analysis an(fname, 0, 0, 1);          // all hits with Energy >= 1
auto &hits = an.GetSingleHitsVec();                 // time ordered
for (auto &h : hits) {
  h->SetMovBLCorr();                                // optional
  hEPSD->Fill(h->GetEvalEnergy(), h->GetEvalPSD());
  digiAnalysis::WaveForm *wf = h->GetWFPtr();       // look at the waveform
}
an.CreatePairs(0, 2);                               // coincidences ch0-ch2
for (auto &p : an.GetPairsVec()) hDT->Fill(p->GetPairDelTime() / 1000.);
```

---

## 8. Test / analysis programs (`test/`)

Each file is a stand-alone program with a hard-coded input path (edit `fname`
before running). Most open a `TApplication` and show the histograms.

| Program | What it does |
|---|---|
| `Test_Dummy` | basic example: load, print, sort, smooth/plot one waveform, average 500 waveforms, Energy-vs-PSD plots |
| `Test_ViewWaveForms` | one channel: Energy vs PSD / mean time / λ plots and interactive waveform viewer |
| `Test_MeanTimePlot` | Energy vs mean time / λ / PSD plots, averaged waveforms, log-likelihood studies |
| `Test_TriggerValidation` | Energy vs mean time / λ with event selection and waveform inspection |
| `Test_Clean` | Energy vs mean time and averaged waveform |
| `Test_BaselineVar` | baseline distribution |
| `Test_SmoothMovBL` | compares raw, smoothed and moving-baseline-corrected energies |
| `Test_EvaluateBaselineShift` | baseline shift using an external baseline tree and FFTs |
| `Test_RemoveCorrBL` | removes a correlated baseline (FFT of a reference baseline) and writes a corrected `Data_F` file |
| `Test_BaselineCrossCorrelation` | FFT based cross-correlation of baselines between waveforms |
| `Test_Gabor` | short-time Fourier transform (Gabor) maps of waveforms |
| `Test_DecayTime` | exponential fits of the pulse tail, decay time vs energy, X1/X2 |
| `Test_NaI_LowE` | low-energy NaI events: smoothing, exponential fits, FFT |
| `Test_NormalizeWF` | normalised waveforms and averaged shapes |
| `Test_LogLikelihood` | signal/noise template waveforms and log-likelihood discrimination |
| `Test_PeakDetect` | peak/valley detection on single waveforms |
| `Test_SPE`, `Test_SPE_NaI`, `Test_SPEinTail` | single photo-electron search (peak detection) and spectra |
| `Test_SaveSPEWaveForms` | writes SPE waveforms to a tree `SPE_WF` |
| `Test_SPEAnalysis`, `Test_SPEFit` | fits of the saved SPE waveforms |
| `Test_InterEvtTime` | energy vs log(time to previous event) |
| `Test_MakePairs` | `CreatePairs(0, 2)`, pair spectra, interactive viewer |
| `Test_Coincidence`, `Test_MultiChannelCoincidence`, `Test_MultiChannelCoincidence_LowGain` | coincidence analysis between channels (E1 vs E2, ΔT, PSD, mean time) |
| `Test_Directionality` | time difference between detectors vs energy |
| `Test_ReduceFileSz` | `CreatePairs(0, 6, 5000)` and spectra of coincident events |
| `Test_SavePairs`, `Test_SavePairs_MultFiles` | `CreatePairs()` and write the pairs to `Data_Pair` files |
| `Test_CreateCalibHist` | writes calibration energy histograms per channel |

---

## 9. Memory model and known issues at this commit

Memory per hit (WAVES on, 10000 samples): ~80 kB for `traces`, +80 kB for
each of `tracesSmooth` / `tracesMovBLCorr` once filled. 1 M hits therefore
need ≥ 80 GB. Every `Pair` holds **deep copies** of its two hits, so pairing
roughly doubles the memory for the paired hits.

Issues found while documenting (all addressed on `claudeoptimization`, see the
change log):

1. **FFT plan leak / re-planning** — the `WaveForm` destructor nulls the static
   FFT plans without deleting them; the next constructor re-creates them with
   FFTW "measure" planning. `SetTracesFFT`, `EvalTracesFFT`, `EvalIFFT` also
   create a new plan per call and overwrite the static pointers.
2. **Random-order reading** — `LoadData` reads the entries in time order, which
   is not the order in the file, so ROOT decompresses the large waveform
   baskets again and again. Measured: 329 s for 20 000 waveforms.
3. Getters return the trace vectors **by value** (80 kB copy per call, also for
   `GetTraces()[i]`), and many functions take vectors (even
   `std::vector<WaveForm>`) by value.
4. `WaveForm` has no move constructor: `std::vector<WaveForm>` deep-copies all
   waveforms whenever it grows.
5. Leaks: `TFile` objects in `LoadData`, the `TArrayS` sample buffer, the `Pair`
   read buffer, every `TF1` created by the fit functions, every `TGraph`,
   `TLegend`, `TLine`, `TPolyLine` created by `Plot()`.
6. `CreatePairs` deep-copies each pair twice (`SetPair` + copy constructor).
7. The copy constructor does not copy `tracesMovBLCorr`.
8. `SortHits` with minor key `"EvalEnergy"` has no effect (tests `major`).
9. No default build type → unoptimised build.
10. `SaveData` is unfinished; `PSBar` and `diffWaveForm` are stubs;
    with `WAVES=OFF` seven test programs do not compile.
