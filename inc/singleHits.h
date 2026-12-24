/*
This file saves individual hits as registered
(one hit = one CoMPASS tree entry: channel, board, timestamp [ps], energies and,
with WAVES on, the waveform plus the energies evaluated from the waveform)
*/

#ifndef singleHits_h
#define singleHits_h

#include "WaveForm.h"
#include "globals.h"
// #include "diffWaveFrom.h"
#include "TObject.h"
#include "includes.hh"
#pragma once

namespace digiAnalysis {

class WaveForm;
// class diffWaveForm;

class singleHits : public TObject {
private:
  // Compulsary Member Variables
  ULong64_t hitNum; // position of the hit in the sorted input (see LoadData)
  UShort_t ChNum;
  UShort_t Board;
  ULong64_t Timestamp;
  UShort_t Energy;
  UShort_t EnergyShort;
  double PSD; // 1 - EnergyShort / Energy

#ifdef WAVES
  // Needed for Waves Acquisition
  std::unique_ptr<WaveForm> WF; // owned waveform (deep copied with the hit)
  double evalEnergy;
  double evalEnergyShort;
  double evalPSD;
  // double X1, X2;

  // Initialize depending on situation
  // std::unique_ptr<diffWaveForm> dWF;
#endif

public:
  singleHits();
  singleHits(const singleHits &hit);
#ifdef WAVES
  singleHits(ULong64_t EvNum, UShort_t ChNum, UShort_t Board,
             ULong64_t Timestamp, UShort_t Energy, UShort_t EnergyShort,
             TArrayS *arr);
  singleHits(ULong64_t EvNum, UShort_t ChNum, UShort_t Board,
             ULong64_t Timestamp, UShort_t Energy, UShort_t EnergyShort,
             WaveForm *WF);
#endif
  singleHits(ULong64_t EvNum, UShort_t ChNum, UShort_t Board,
             ULong64_t Timestamp, UShort_t Energy, UShort_t EnergyShort);
  ~singleHits();

  // Getters
  ULong64_t GetEvNum();
  UShort_t GetChNum();
  UShort_t GetBoard();
  ULong64_t GetTimestamp();
  UShort_t GetEnergy();
  UShort_t GetEnergyShort();
  double GetPSD();

#ifdef WAVES
  // NOTE: GetWF() MOVES the waveform out of the hit (the hit has no waveform
  // afterwards). Use GetWFPtr() to only look at / modify the waveform.
  std::unique_ptr<WaveForm> GetWF();
  WaveForm *GetWFPtr();
  double GetMeanTime();
  double GetEvalEnergy();
  double GetEvalEnergyShort();
  double GetEvalPSD();
  // std::unique_ptr<diffWaveForm> GetDiffWF();
  std::pair<std::vector<int>, std::vector<int>>
  DetectPeakValleys(double threshold);
  // std::pair<double, double> GetX1X2();
  // double GetX1();
  // double GetX2();

  // Setters
  void SetWF(const WaveForm &wf);
  void SetWF(const std::vector<double> &tr); // [OPT] const reference
  void SetSmoothWF();
  void SetSmoothWF(UShort_t sBoxSz);
  void SetEvalEnergy();
  void SetEvalEnergyShort();
  void SetEvalPSD();
  // void SetDiffWF();
  void SetCFD();
  void SetMovBLCorr();
  std::pair<double, double> SetX1X2();
#endif
  void SetPSD();

  void Print();

  ClassDef(singleHits, 1);
};
} // namespace digiAnalysis
#endif