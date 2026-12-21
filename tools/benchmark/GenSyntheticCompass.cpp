// Usage: GenSyntheticCompass <nEvents> <output.root>
// Generates a synthetic CoMPASS-like file: TTree Data_F with 10000-sample TArrayS waveforms
#include <TFile.h>
#include <TTree.h>
#include <TArrayS.h>
#include <TRandom3.h>
#include <vector>
#include <algorithm>
#include <cmath>
int main(int argc, char** argv) {
  int n = argc > 1 ? atoi(argv[1]) : 20000;
  const int NS = 10000;
  TFile f(argc > 2 ? argv[2] : "synthetic.root", "RECREATE");
  TTree t("Data_F", "CoMPASS like");
  UShort_t Channel, Board, Energy, EnergyShort; ULong64_t Timestamp; UInt_t Flags = 0;
  TArrayS *Samples = new TArrayS(NS);
  t.Branch("Channel", &Channel, "Channel/s");
  t.Branch("Timestamp", &Timestamp, "Timestamp/l");
  t.Branch("Board", &Board, "Board/s");
  t.Branch("Energy", &Energy, "Energy/s");
  t.Branch("EnergyShort", &EnergyShort, "EnergyShort/s");
  t.Branch("Flags", &Flags, "Flags/i");
  t.Branch("Samples", "TArrayS", &Samples);
  TRandom3 r(1);
  // build events: two channels, coincidences ~50%; file order is per-chunk by channel (not globally time sorted)
  struct Ev { UShort_t ch; ULong64_t ts; };
  std::vector<Ev> evs; ULong64_t ts = 1000000;
  for (int i = 0; i < n / 2; ++i) {
    ts += (ULong64_t)r.Exp(5e6) + 1000;
    evs.push_back({0, ts});
    if (r.Rndm() < 0.5) evs.push_back({2, ts + (ULong64_t)r.Gaus(20000, 5000)});
    else evs.push_back({2, ts + (ULong64_t)r.Exp(5e7) + 5000000});
  }
  std::stable_sort(evs.begin(), evs.end(), [](const Ev&a, const Ev&b){ return a.ts/2000000000ULL < b.ts/2000000000ULL ? true : (a.ts/2000000000ULL == b.ts/2000000000ULL && a.ch < b.ch); });
  for (auto &e : evs) {
    Channel = e.ch; Timestamp = e.ts; Board = 0;
    double amp = r.Uniform(50, 3000);
    Energy = (UShort_t)std::min(65000.0, amp * 2); EnergyShort = (UShort_t)(Energy * r.Uniform(0.6, 0.9));
    double tau = r.Rndm() < 0.5 ? 60 : 250;
    for (int j = 0; j < NS; ++j) {
      double v = 8000 + r.Gaus(0, 3) + 5 * std::sin(j * 0.002);
      if (j >= 990) v -= amp * std::exp(-(j - 990) / tau) * (1 - std::exp(-(j - 990) / 5.0));
      (*Samples)[j] = (Short_t)std::lround(v);
    }
    t.Fill();
  }
  t.Write(); f.Close(); return 0;
}
