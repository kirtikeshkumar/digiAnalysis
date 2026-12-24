// Usage: LeakCheck <file.root>   (RSS growth of 1000 repetitions of single operations)
// Repeats single operations many times and reports RSS growth (memory bleed) per block
#include "Analysis.h"
#include "WaveForm.h"
#include "singleHits.h"
#include <TROOT.h>
#include <chrono>
#include <fstream>
#include <string>
using namespace digiAnalysis;
static long rss() { std::ifstream f("/proc/self/status"); std::string l; while (std::getline(f, l)) if (l.rfind("VmRSS:", 0) == 0) return std::stol(l.substr(6)); return -1; }
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
int main(int, char **argv) {
  gROOT->SetBatch(true);
  Analysis an(argv[1], 0, 200, 0);
  WaveForm *w = an.GetSingleHitsVec()[3]->GetWFPtr();
  const int N = 1000;
  auto block = [&](const char *name, auto fn) {
    long r0 = rss(); double t0 = now();
    for (int i = 0; i < N; i++) fn(i);
    fprintf(stderr, "%-40s x%d : %8.3f s  RSS growth %7.1f MB\n", name, N, now() - t0, (rss() - r0) / 1024.0);
  };
  block("copy + destroy WaveForm", [&](int) { WaveForm c(*w); });
  block("vector<WaveForm>.push_back (x50) ", [&](int i) { if (i % 20) return; std::vector<WaveForm> v; for (int k = 0; k < 50; k++) v.push_back(*w); });
  block("FitExponential", [&](int) { w->FitExponential(990, 1500); });
  block("Plot()", [&](int) { w->Plot(); });
  block("Plot(tr)", [&](int) { w->Plot(w->GetTraces()); });
  block("SetTracesFFT(tr)+EvalIFFT", [&](int) { w->SetTracesFFT(w->GetTraces()); auto r = w->EvalIFFT(w->GetTracesFFT(), w->GetTracesFFTPhase()); });
  block("GetTracesSmooth()[i] in a 10000 loop", [&](int i) { if (i) return; w->SetSmooth(40); double s = 0; for (int k = 0; k < 10000; k++) s += w->GetTracesSmooth()[k]; });
  block("Analysis(fname, 0, 200) reload", [&](int i) { if (i % 50) return; Analysis a2(argv[1], 0, 200, 0); });
  return 0;
}
