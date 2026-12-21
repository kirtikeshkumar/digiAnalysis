# Changes on branch `claudeoptimization`

Base commit: `f650b0b` ("Plots capable"). Full description of the base code:
[`CODEBASE_DOCUMENTATION.md`](CODEBASE_DOCUMENTATION.md).

**Goal:** reduce memory use and remove memory leaks (memory bleed), and speed
up data loading and analysis of CoMPASS ROOT files with 10000-sample
waveforms, **without changing any analysis result**.

Conventions in the code:

* `// [OPT]` marks a line changed for memory or speed.
* `// [FIX]` marks a bug fix found along the way.
* Original lines that were replaced are kept next to the new code as
  comments. No existing comment was removed (checked automatically).

---

## 1. Results

Measured on a synthetic CoMPASS-like file with 20 000 events, 2 channels and
10000 samples per waveform (157 MB on disk). The file was made with
`tools/benchmark/GenSyntheticCompass`, and the stored entries are not in time
order, as in real CoMPASS output. The same benchmark program
(`tools/benchmark/Benchmark.cpp`) was built against the original and the
optimised library, both with `-O2`/Release. Machine: 4 cores, 15 GB RAM.

### 1.1 Speed and memory per step

| Step | Original | Optimised |
|---|---|---|
| `Analysis(file, 0, 0, 100)`: load all 20 000 hits | **328.9 s** | **3.6 – 4.0 s** |
| `Analysis(file, 1000, 4000, 0)`: load a range of 4000 hits | 35.0 s | 0.6 s |
| `Analysis(2, file, 0, 3000, 100)`: load one channel | 0.9 s | 0.5 s |
| copy 500 waveforms into `std::vector<WaveForm>` + average | 0.12 s, +186 MB | 0.06 s, +84 MB |
| `CreatePairs(0, 2)` (7744 pairs) | 1.0 s, +1338 MB | 0.65 s, +1158 MB |
| `CreatePairs()` + `FlattenPairs()` | 1.9 s | 1.7 s |
| **whole benchmark** | **441.5 s** | **11.6 s** |
| **peak memory (RSS)** | **6.46 GB** | **5.91 GB** |

### 1.2 Results are identical

Every checksum the benchmark prints matches the original bit for bit. The
checksums cover hit counts, time stamps, energies, `hitNum`, evaluated
energies, PSD, mean times, raw traces, moving-baseline correction, averaged
waveform, FFT and inverse FFT, fits, smoothing and peak detection, sort order,
pair counts, pair times and energies, and loading by channel or by range.

Pair files (`Data_Pair`) written by the original and the optimised code are
interchangeable: each version reads both files and gets identical results.

### 1.3 Memory bleed: growth after 1000 repetitions (`tools/benchmark/LeakCheck.cpp`)

| Operation ×1000 | Original | Optimised |
|---|---|---|
| copy and destroy a `WaveForm` | +30.7 MB | 0.0 MB |
| 50× `vector<WaveForm>::push_back` (per 20 iterations) | +118 MB | +2.8 MB |
| `Plot()` | +227 MB | +6 MB |
| `Plot(trace)` | +224 MB | 0.0 MB |
| scoped `Analysis(file, 0, 200)` (20 reloads) | +25 MB | +1 to +10 MB (varied between runs; allocator noise, no steady growth) |
| `GetTracesSmooth()[i]` in a 10000-sample loop | 0.018 s per loop | ≈ 0 s (no copy) |
| `FitExponential` | +14.5 MB | +14.6 MB, see note |

Note on fits: the remaining growth happens inside ROOT's `TGraph::Fit`. A
plain ROOT test that reuses one `TF1` grows by 30 MB per 1000 fits, so it is
outside this library. The fit functions themselves no longer leak.

---

## 2. Changes in detail

### 2.1 `src/Analysis.cpp`: loading data (the main speed-up)

1. **Read entries in file order.** `BuildIndex("Timestamp")` gives the entries
   in time order, but CoMPASS does not store them in time order. The waveform
   branch is compressed in large baskets that hold many entries each. Reading
   entry by entry in time order made ROOT decompress the same basket again for
   almost every entry: 16 ms per event in the benchmark.
   * `LoadData(start, n, thr)` now:
     1. collects `(entry, time position)` for the requested range;
     2. sorts that list by entry number;
     3. reads the entries sequentially;
     4. puts each hit back at its time-ordered position.

     The final `vecOfHits` is identical: same hits, same order, same `hitNum`.
   * `LoadData(channel, start, n, thr)` now works in two passes. Pass 1 runs
     the original selection loop but reads only the small `Channel` and
     `Energy` branches. Pass 2 reads the selected entries in file order.
2. **Energy cut before reading the waveform.** The cut reads only the `Energy`
   branch. `Samples` is read and decompressed only for hits that pass, so
   rejected hits cost almost nothing.
3. **Ownership and leaks.**
   * The `TFile` is held in a `std::unique_ptr`, which deletes it and the
     `TTree` and `TTreeIndex` it owns. Previously it was only `Close()`d and
     leaked.
   * The `TArrayS` sample buffer and the `Pair` read buffer are allocated by
     the library and freed after the file. Previously both leaked on every
     call.
4. `vecOfHits` and `vecOfPairs` are `reserve()`d where the size is known.
5. **`CreatePairs` (all three versions)** builds each pair with
   `Pair(hitA, hitB)`. This makes one deep copy of the two hits and their
   waveforms. The old `SetPair()` followed by `make_unique<Pair>(copy)` made
   two. Faster, with a lower peak during pairing.
6. **`FlattenPairs`** reserves the output vector.
7. **`SortHits`** converts the key names to integer codes once instead of
   comparing strings on every comparison. **[FIX]** A minor key of
   `"EvalEnergy"` used to have no effect: the old code tested `major` there.
   The old implementation is kept as a comment.
8. Comments were added to all functions. `SaveData` is marked as unfinished
   (unchanged).

### 2.2 `src/WaveForm.cpp` and `inc/WaveForm.h`

1. **FFT plan cache (leak and big slowdown).**
   * Before: every `WaveForm` destructor set the static `fft`/`ifft` plans to
     `nullptr` without deleting them. The next constructor then built a new
     FFTW plan with "measure" planning (slow) and leaked the old one.
     `SetTracesFFT`, `EvalTracesFFT` and `EvalIFFT` also created a new plan on
     every call and overwrote the static pointers. `SetTracesMovBLCorr` could
     then use a plan of the wrong length, or one ROOT had already deleted.
   * Now: `GetCachedFFT(n, forward)` builds one plan per (length, direction)
     on first use and reuses it. `InitFFT` points `fft`/`ifft` at the cached
     plans, and the destructor no longer touches them.
     `SetTracesMovBLCorr` always uses plans of the correct length.
2. **Getters return `const std::vector<double>&`** (`GetTraces`,
   `GetTracesSmooth`, `GetTracesFFT`, `GetTracesFFTPhase`) instead of an
   80 kB copy. Existing code still compiles: `std::vector<double> t =
   wf->GetTraces();` still copies, and `wf->GetTraces()[i]` no longer does.
3. **Vector arguments are passed by `const&`.** This covers the `vector<double>`
   arguments of the constructor, `SetWaveForm`, `SetSmooth`, `SetMeanTime`,
   `SetBaseLine`, `SetTracesFFT`, `ReSetTracesFFT`, `EvalTracesFFT`, `EvalIFFT`,
   `Plot`, `IntegrateWaveForm` and `FitFunction`. Most importantly it covers
   **`AverageWaveForms` and `WaveForm(size, vector<WaveForm>)`, which used to
   deep-copy every waveform in the vector** before averaging. Functions that
   clear a member before reading their argument (`SetWaveForm`, `SetSmooth`,
   `SetTracesFFT`, `ReSetTracesFFT`) copy the argument first when it is the
   object's own member, so a call like `wf->SetWaveForm(wf->GetTraces())`
   still works.
4. **Move constructor and move/copy assignment.** `std::vector<WaveForm>` now
   moves its elements when it grows instead of deep-copying them all.
5. **The `TF1` fit function is owned by the `WaveForm`.** It is deep-copied in
   the copy constructor and assignment, deleted in the destructor, and deleted
   before each new fit. Previously every fit leaked a `TF1`.
6. **`Plot` functions:** every `TGraph`, `TLegend`, `TLine` and `TPolyLine`
   they create gets the `kCanDelete` bit, so ROOT deletes it at the next
   `canvas->Clear()`. Each plot of a 10000-point waveform used to leak about
   230 kB.
7. **`reserve()`** before every `push_back` loop. This avoids about 14
   reallocations per 10000-sample trace and the memory fragmentation they
   cause.
8. `WaveForm(TArrayS*)` reads the samples through the raw array instead of the
   bounds-checked `At()`.
9. The Gaussian smoothing kernel is normalised once instead of once per sample.
   Because the original expression is evaluated left to right, the result is
   bit-for-bit identical.
10. The destructor no longer calls `clear()` and `shrink_to_fit()`: vectors free
    themselves. The old lines are kept as comments.
11. **[FIX]** The copy constructor now also copies `tracesMovBLCorr`.
    Previously a copy, such as a hit inside a `Pair`, silently lost the
    moving-baseline correction.
12. **[FIX]** `SetWaveForm(const WaveForm&)` ignores self-assignment instead of
    erasing the traces.

### 2.3 `src/singleHits.cpp`, `inc/singleHits.h`

* `SetX1X2()` uses a reference to the trace instead of copying it on every
  call.
* `SetWF(const std::vector<double>&)` now takes a const reference.
* Comments were added. The header notes that `GetWF()` *moves* the waveform out
  of the hit.

### 2.4 `CMakeLists.txt`

* **The default build type is `Release` (`-O3`).** Before, a plain `cmake ..`
  built with no optimisation. You can still choose another type with
  `-DCMAKE_BUILD_TYPE=Debug` and so on.
* **New `BUILD_BENCHMARK` option (OFF by default)** builds the tools in
  `tools/benchmark`.

### 2.5 Comments and documentation only

`inc/globals.h`, `inc/PSBar.h`, `inc/includes.hh`, `src/Pair.cpp`, plus the
two new documents in `docs/`.

### 2.6 New files

| File | Purpose |
|---|---|
| `docs/CODEBASE_DOCUMENTATION.md` | full documentation of the base commit |
| `docs/CHANGES_claudeoptimization.md` | this file |
| `tools/benchmark/GenSyntheticCompass.cpp` | writes a synthetic CoMPASS-like `Data_F` file with 10000-sample `TArrayS` waveforms |
| `tools/benchmark/Benchmark.cpp` | timing, memory and result checksums of the main operations |
| `tools/benchmark/LeakCheck.cpp` | memory growth of 1000 repetitions of single operations |

---

## 3. Compatibility

* **All 30 test programs compile unchanged**, with `WAVES=ON`. With
  `WAVES=OFF` the library builds, and the same 23 test programs build as
  before. The other 7 already failed at the base commit because they use
  waveform functions without `#ifdef WAVES`.
* **Getters now return references.** Code that keeps the reference, such as
  `const auto &t = wf->GetTraces();`, must not use it after the `WaveForm` is
  destroyed. Copying into a `std::vector<double>`, as all test programs do, is
  not affected.
* `GetFitFunction()` returns a pointer owned by the `WaveForm`. Do not delete
  it, and do not use it after the `WaveForm` is destroyed.
* **FFT results** are the same within floating-point rounding. The plans for
  `SetTracesFFT`, `EvalTracesFFT` and `EvalIFFT` now use FFTW "measure" planning
  like the rest of the code, instead of "estimate". All FFT checksums in the
  benchmark are identical.
* The ROOT dictionary and class versions are unchanged: no data members were
  added or removed. Files with streamed `WaveForm`, `singleHits` and `Pair`
  objects stay readable both ways.
* `LoadData` prints `Reading: <n> : <entry>` with the count of entries read
  instead of the time-ordered index. Only the progress message changed.

---

## 4. How to reproduce the measurements

```bash
mkdir build && cd build
cmake -DBUILD_BENCHMARK=ON ..
make -j4
./GenSyntheticCompass 20000 synthetic.root   # ~150 MB, or use a real CoMPASS file
./Benchmark synthetic.root > results.txt      # timing and memory on stderr
./LeakCheck synthetic.root > /dev/null        # memory growth per operation
```

Build the same `Benchmark.cpp` against another version of the library and
`diff` the `results.txt` files to check that the results are identical.

---

## 5. Further recommendations (not done, they would change behaviour or API)

1. **Memory per hit is still dominated by the waveform as `double`:** 80 kB
   per trace, against 20 kB as raw 16-bit samples. Keeping the raw samples, or
   `float`, would cut memory by 2–4× but changes the API (`GetTraces()`
   returns `vector<double>`).
2. **`Pair` stores deep copies of both hits.** After `CreatePairs` the paired
   hits exist twice. If you only need the pairs, free the singles with
   `std::vector<std::unique_ptr<digiAnalysis::singleHits>>().swap(an.GetSingleHitsVec());`.
   Alternatively, a future `Pair` could share hits (`shared_ptr`) or store
   indices.
3. **Load in chunks.** For large files, process the data in blocks with
   `Analysis an(file, start, n, thr)`: each `Analysis` going out of scope now
   releases all of its memory.
4. **Use an energy threshold.** With the new loader, hits below `EThreshold`
   are almost free, and their waveforms are never decompressed.
5. **`SetTracesMovBLCorr()` also computes a Gaussian smoothing** of size
   `smoothBoxSz` = 100, about 10⁶ multiply-adds per hit. The result is not
   needed for the correction itself, but other functions use `tracesSmooth`
   when it exists, so it was kept to avoid changing results.
6. **`SaveData` is unfinished.** For writing reduced files, follow
   `Test_RemoveCorrBL` / `Test_SavePairs`.
