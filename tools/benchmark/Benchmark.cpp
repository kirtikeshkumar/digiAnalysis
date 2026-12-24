// Usage: Benchmark <file.root>   (prints result checksums on stdout, time + memory on stderr)
// Regression + memory/timing benchmark for digiAnalysis (same source compiled against baseline and optimized libs)
#include "Analysis.h"
#include "Pair.h"
#include "WaveForm.h"
#include "singleHits.h"
#include <TROOT.h>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <string>
static long rssKB(const char *key) {
  std::ifstream f("/proc/self/status"); std::string l;
  while (std::getline(f, l)) if (l.rfind(key, 0) == 0) return std::stol(l.substr(strlen(key)));
  return -1;
}
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static double T0;
static void stage(const char *s) { fprintf(stderr, "[%-28s] t=%7.2fs RSS=%7ld MB peak=%7ld MB\n", s, now() - T0, rssKB("VmRSS:") / 1024, rssKB("VmHWM:") / 1024); }
using namespace digiAnalysis;
int main(int argc, char **argv) {
  gROOT->SetBatch(true);
  std::string fname = argv[1];
  T0 = now();
  stage("start");
  Analysis an(fname, 0, 0, 100);
  stage("LoadData(all, thr=100)");
  auto &hv = an.GetSingleHitsVec();
  // clamp hit indices so that the benchmark also runs on small files
  auto upTo = [&hv](size_t k) { return (int)std::min(k, hv.size()); };
  if (hv.size() < 10) { fprintf(stderr, "need at least 10 hits\n"); return 1; }
  double s1 = 0, s2 = 0, s3 = 0, s4 = 0;
  for (auto &h : hv) { s1 += h->GetTimestamp() % 1000003; s2 += h->GetEnergy() + h->GetEvNum(); s3 += h->GetEvalEnergy() + h->GetEvalPSD(); s4 += h->GetMeanTime(); }
  printf("load n=%zu s1=%.10g s2=%.10g s3=%.10g s4=%.10g\n", hv.size(), s1, s2, s3, s4);
  double tsum = 0; for (int i = 0; i < upTo(50); i++) { const auto &tr = hv[i]->GetWFPtr()->GetTraces(); for (double v : tr) tsum += v; tsum += hv[i]->GetWFPtr()->GetBaseLine(); }
  printf("traces sum=%.10g\n", tsum);
  // MovBL correction (uses FFT + gauss smoothing)
  double m1 = 0;
  for (int i = 0; i < upTo(300); i++) { hv[i]->SetMovBLCorr(); m1 += hv[i]->GetEvalEnergyShort() + hv[i]->GetEvalPSD() + hv[i]->GetMeanTime(); }
  printf("movbl s=%.10g\n", m1);
  stage("SetMovBLCorr x300");
  // copy waveforms + average
  std::vector<WaveForm> wv;
  for (int i = 0; i < upTo(500); i++) wv.push_back(*hv[i]->GetWFPtr());
  WaveForm av(wv[0].GetSize(), wv);
  double a = 0; for (double v : av.GetTraces()) a += v;
  printf("avg s=%.10g\n", a);
  stage("copy x500 + average");
  wv.clear(); wv.shrink_to_fit();
  // FFT/IFFT
  WaveForm *w = hv[5]->GetWFPtr();
  w->SetTracesFFT();
  std::vector<double> amp = w->GetTracesFFT(), ph = w->GetTracesFFTPhase();
  std::vector<double> back = w->EvalIFFT(amp, ph);
  double f1 = 0; for (double v : amp) f1 += v; double f2 = 0; for (double v : back) f2 += v;
  std::vector<double> ev = w->EvalTracesFFT(w->GetTraces()); double f3 = 0; for (double v : ev) f3 += v;
  printf("fft s=%.6g ifft s=%.6g evalfft=%.6g\n", f1, f2, f3);
  // fits
  double fp = 0; int nf = 0;
  for (int i = upTo(300); i < upTo(500); i++) { WaveForm *ww = hv[i]->GetWFPtr(); ww->FitExponential(990, 1500); if (ww->IsFit()) { fp += ww->GetFitPar(1); nf++; } }
  printf("fit n=%d s=%.6g\n", nf, fp);
  stage("fft + 200 fits");
  // gauss smoothing + peak detect
  double g = 0; for (int i = upTo(500); i < upTo(600); i++) { WaveForm *ww = hv[i]->GetWFPtr(); ww->SetSmooth(40, "Gauss"); auto pv = ww->DetectPeakValleys(20); g += pv.first.size() + pv.second.size(); for (double v : ww->GetTracesSmooth()) g += v * 1e-6; }
  printf("smooth s=%.10g\n", g);
  // plotting (batch)
  for (int i = upTo(600); i < upTo(800); i++) { hv[i]->GetWFPtr()->Plot(); }
  stage("smooth x100 + plot x200");
  // sorting
  an.SortHits("Energy", "PSD"); double o = 0; for (size_t i = 0; i < hv.size(); i++) o += (i % 97) * (double)hv[i]->GetEvNum();
  an.SortHits("Time"); double o2 = 0; for (size_t i = 0; i < hv.size(); i++) o2 += (i % 89) * (double)hv[i]->GetEvNum();
  printf("sort o=%.10g o2=%.10g\n", o, o2);
  stage("sort x2");
  // pairs
  an.CreatePairs(0, 2);
  auto &pv = an.GetPairsVec(); double p = 0; for (auto &pp : pv) p += pp->GetPairDelTime() * 1e-3 + pp->GetPairEnergy() + pp->GetPairHitEvalEnergy(0);
  printf("pairs(0,2) n=%zu s=%.10g\n", pv.size(), p);
  stage("CreatePairs(0,2)");
  an.CreatePairs();
  p = 0; for (auto &pp : pv) p += pp->GetPairDelTime() * 1e-3 + pp->GetPairEnergy();
  printf("pairs(all) n=%zu s=%.10g\n", pv.size(), p);
  an.FlattenPairs();
  printf("flatten n=%zu\n", hv.size());
  stage("CreatePairs() + Flatten");
  // channel load, repeated to show leak growth
  for (int k = 0; k < 3; k++) {
    Analysis an2(2, fname, 0, 3000, 100);
    auto &h2 = an2.GetSingleHitsVec(); double c = 0; for (auto &h : h2) c += h->GetEvNum() + h->GetEnergy() + h->GetEvalEnergy() + h->GetTimestamp() % 1000;
    printf("chload n=%zu s=%.10g\n", h2.size(), c);
    stage("Analysis(ch=2, 3000) scoped");
  }
  for (int k = 0; k < 3; k++) {
    Analysis an3(fname, 1000, 4000, 0);
    auto &h3 = an3.GetSingleHitsVec(); double c = 0; for (auto &h : h3) c += h->GetEvNum() + h->GetEnergy() + h->GetEvalEnergy();
    printf("rangeload n=%zu s=%.10g\n", h3.size(), c);
    stage("Analysis(1000..5000) scoped");
  }
  stage("end");
  return 0;
}
