#include "singleHits.h"
#include "WaveForm.h"
#include "diffWaveFrom.h"
#include "globals.h"
#include "includes.hh"
#include <iostream>
#include <utility>
#include <vector>

using namespace digiAnalysis;
ClassImp(singleHits);

using namespace std;

namespace digiAnalysis {
/*Constructors*/
singleHits::singleHits() {
  hitNum = 0;
  ChNum = 0;
  Board = 0;
  Timestamp = 0;
  Energy = 0;
  EnergyShort = 0;
  PSD = 0;
}

singleHits::singleHits(const singleHits &other)
    : hitNum(other.hitNum), ChNum(other.ChNum), Board(other.Board),
      Timestamp(other.Timestamp), Energy(other.Energy),
      EnergyShort(other.EnergyShort), PSD(other.PSD) {
#ifdef WAVES
  evalEnergy = other.evalEnergy;
  evalEnergyShort = other.evalEnergyShort;
  evalPSD = other.evalPSD;
  // Deep copy of unique pointers
  if (other.WF) {
    WF = std::make_unique<WaveForm>(*other.WF);
  }
  // if (other.dWF) {
  //   dWF = std::make_unique<diffWaveForm>(*other.dWF);
  // }
#endif
}

singleHits::singleHits(ULong64_t EvNum, UShort_t channel, UShort_t board,
                       ULong64_t timestamp, UShort_t energy,
                       UShort_t energyshort) {
  hitNum = EvNum;
  ChNum = channel;
  Board = board;
  Timestamp = timestamp;
  Energy = energy;
  EnergyShort = energyshort;
  PSD = 1.0 - (EnergyShort * 1.0) / Energy;
}

#ifdef WAVES
// Main constructor used by Analysis::LoadData: builds the WaveForm from the
// raw CoMPASS samples and evaluates energy, short energy and PSD from it
singleHits::singleHits(ULong64_t EvNum, UShort_t channel, UShort_t board,
                       ULong64_t timestamp, UShort_t energy,
                       UShort_t energyshort, TArrayS *arr) {
  hitNum = EvNum;
  ChNum = channel;
  Board = board;
  Timestamp = timestamp;
  Energy = energy;
  EnergyShort = energyshort;
  PSD = 1.0 - (EnergyShort * 1.0) / Energy;
  WF = std::make_unique<WaveForm>(arr);
  SetEvalEnergy();
  SetEvalEnergyShort();
  SetEvalPSD();
}

singleHits::singleHits(ULong64_t EvNum, UShort_t channel, UShort_t board,
                       ULong64_t timestamp, UShort_t energy,
                       UShort_t energyshort, WaveForm *WFptr) {
  hitNum = EvNum;
  ChNum = channel;
  Board = board;
  Timestamp = timestamp;
  Energy = energy;
  EnergyShort = energyshort;
  PSD = 1.0 - (EnergyShort * 1.0) / Energy;
  WF = std::make_unique<digiAnalysis::WaveForm>(*WFptr);
  SetEvalEnergy();
  SetEvalEnergyShort();
  SetEvalPSD();
}
#endif

/*Destructor*/
singleHits::~singleHits() {}

/*Getters*/
ULong64_t singleHits::GetEvNum() { return hitNum; }
UShort_t singleHits::GetChNum() { return ChNum; }
UShort_t singleHits::GetBoard() { return Board; }
ULong64_t singleHits::GetTimestamp() { return Timestamp; }
UShort_t singleHits::GetEnergy() { return Energy; }
UShort_t singleHits::GetEnergyShort() { return EnergyShort; }
double singleHits::GetPSD() { return PSD; }

#ifdef WAVES
std::unique_ptr<WaveForm> singleHits::GetWF() { return std::move(WF); }
WaveForm *singleHits::GetWFPtr() { return WF.get(); }
double singleHits::GetMeanTime() { return WF->GetMeanTime(); }
double singleHits::GetEvalEnergy() { return evalEnergy; }
double singleHits::GetEvalEnergyShort() { return evalEnergyShort; }
double singleHits::GetEvalPSD() { return evalPSD; }
// std::unique_ptr<diffWaveForm> singleHits::GetDiffWF() { return
// std::move(dWF); }

std::pair<std::vector<int>, std::vector<int>>
singleHits::DetectPeakValleys(double threshold) {
  return WF->DetectPeakValleys(threshold);
}
// std::pair<double, double> singleHits::GetX1X2() {
//   return std::make_pair(X1, X2);
// }
// double singleHits::GetX1() { return X1; }
// double singleHits::GetX2() { return X2; }

void singleHits::SetWF(const WaveForm &wf) { WF->SetWaveForm(wf); }
void singleHits::SetWF(const std::vector<double> &tr) { WF->SetWaveForm(tr); }
void singleHits::SetSmoothWF() { WF->SetSmooth(); }
void singleHits::SetSmoothWF(UShort_t sBoxSz) { WF->SetSmooth(sBoxSz); }
// Energy from the waveform: integral over the long gate of the best
// available trace (BL corrected > smoothed > raw), normalised to digitizer
// units with EvalNormFactor
void singleHits::SetEvalEnergy() {
  if (WF->IsTracesMovBLCorrSet()) {
    evalEnergy =
        (WF->IntegrateBLCorrWaveForm(GateStart, GateStart + GateLenLong)) *
        1.0 / GateLenLong * EvalNormFactor;
  } else if (WF->IsTracesSmoothSet()) {
    evalEnergy =
        (WF->IntegrateSmoothWaveForm(GateStart, GateStart + GateLenLong)) *
        1.0 / GateLenLong * EvalNormFactor;
  } else if (WF->IsTracesSet()) {
    evalEnergy = (WF->IntegrateWaveForm(GateStart, GateStart + GateLenLong)) *
                 1.0 / GateLenLong * EvalNormFactor;
  } else {
    std::cout << "err SetEvalEnergy: No waveform set" << std::endl;
  }
}

// Same as SetEvalEnergy over the short gate (normalised with GateLenLong)
void singleHits::SetEvalEnergyShort() {
  if (WF->IsTracesMovBLCorrSet()) {
    evalEnergyShort =
        (WF->IntegrateBLCorrWaveForm(GateStart, GateStart + GateLenShort)) *
        1.0 / GateLenLong * EvalNormFactor;
  } else if (WF->IsTracesSmoothSet()) {
    evalEnergyShort =
        (WF->IntegrateSmoothWaveForm(GateStart, GateStart + GateLenShort)) *
        1.0 / GateLenLong * EvalNormFactor;

  } else if (WF->IsTracesSet()) {
    evalEnergyShort =
        (WF->IntegrateWaveForm(GateStart, GateStart + GateLenShort)) * 1.0 /
        GateLenLong * EvalNormFactor;
  } else {
    std::cout << "err SetEvalEnergyShort: No waveform set" << std::endl;
  }
}

// Applies the moving baseline correction to the waveform and re-evaluates
// the short energy and the PSD
void singleHits::SetMovBLCorr() {
  if (WF->IsTracesSet()) {
    WF->InitFFT(WF->GetSize());
    WF->SetTracesMovBLCorr();
    SetEvalEnergyShort();
    SetEvalPSD();
  } else {
    std::cout << "err SetMovBLCorr: No waveform set" << std::endl;
  }
}

void singleHits::SetEvalPSD() { evalPSD = 1.0 - evalEnergyShort / evalEnergy; }
// void singleHits::SetDiffWF() {}
// Fractions of the charge in [T, T+45) (X1) and (T+80, T+300] (X2) with
// T = TriggerTime
std::pair<double, double> singleHits::SetX1X2() {
  double sum = 0;
  double X1 = 0.;
  double X2 = 0.;
  // std::vector<double> traces = WF->GetTraces();
  // [OPT] reference instead of a copy of the full 10000 sample trace
  const std::vector<double> &traces = WF->GetTraces();
  for (int iter = TriggerTime; iter <= TriggerTime + 300; iter++) {
    sum += traces[iter];
    if (iter < TriggerTime + 45) {
      X1 += traces[iter];
    }
    if (iter > TriggerTime + 80) {
      X2 += traces[iter];
    }
  }
  X1 /= sum;
  X2 /= sum;
  return std::make_pair(X1, X2);
}
#endif

void singleHits::SetPSD() { PSD = 1.0 - (EnergyShort * 1.0) / Energy; }

void singleHits::Print() {
  std::cout << "###############################################################"
            << std::endl;
  std::cout << "                    Single Hit Event                           "
            << std::endl;
  std::cout << "###############################################################"
            << std::endl;
  std::cout << "Hit Number      : " << hitNum << std::endl;
  std::cout << "Channel Number  : " << ChNum << std::endl;
  std::cout << "Board           : " << Board << std::endl;
  std::cout << "TimeStamp       : " << Timestamp << std::endl;
  std::cout << "Energy          : " << Energy << std::endl;
  std::cout << "EnergyShort     : " << EnergyShort << std::endl;
  std::cout << "PSD             : " << PSD << std::endl;
#ifdef WAVES
  std::cout << "Waves           : " << "ON" << std::endl;
  std::cout << "WaveForm        : " << "WF" << std::endl;
  std::cout << "MeanTime        : " << WF->GetMeanTime() << std::endl;
  std::cout << "EnergyEval      : " << evalEnergy << std::endl;
  std::cout << "EnergyShortEval : " << evalEnergyShort << std::endl;
  std::cout << "PSDEval         : " << evalPSD << std::endl;
  if (WF->IsFit()) {
    double A = WF->GetFitPar(0);
    double tau = WF->GetFitPar(1);
    double Aerr = WF->GetFitParError(0);
    double tauErr = WF->GetFitParError(1);
    std::cout << "Fit A         : " << A << " ± " << Aerr << std::endl;
    std::cout << "Fit Tau       : " << tau << " ± " << tauErr << std::endl;
  }
#else
  std::cout << "Waves           : " << "OFF" << std::endl;
#endif
  std::cout << "###############################################################"
            << std::endl;
}
} // namespace digiAnalysis