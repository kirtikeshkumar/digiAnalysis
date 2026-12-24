/*
This File defines how to hande the waveform
class WaveForm: parent class contains how to handle waveform including plotting
*/

#ifndef WaveForm_h
#define WaveForm_h

#include "TObject.h"
#include "globals.h"
#include "includes.hh"
#include <RtypesCore.h>
#include <TPolyLine.h>
#include <TROOT.h>
#include <string>
#include <sys/types.h>
#include <vector>
#pragma once

namespace digiAnalysis {
// MEMORY NOTE: every trace vector of a 10000 sample waveform takes 80 kB
// (10000 doubles). A hit with traces + tracesSmooth + tracesMovBLCorr thus
// needs ~240 kB. Copies of a WaveForm (Pair, std::vector<WaveForm>, ...) are
// deep copies of all filled vectors.
class WaveForm : public TObject {
protected:
  std::vector<double> traces;          // baseline subtracted (positive) trace
  std::vector<double> tracesSmooth;    // smoothed trace (SetSmooth)
  std::vector<double> tracesNorm;      // normalised trace (currently unused)
  std::vector<double> tracesFFT;       // FFT amplitude (SetTracesFFT)
  std::vector<double> tracesFFTPhase;  // FFT phase (SetTracesFFT)
  std::vector<double> tracesMovBLCorr; // moving baseline corrected trace
  double meantime;                     // log10 of the charge weighted mean time
  double baseline;                     // baseline subtracted from the raw data
  double scale = 0.;
  // double X1 = 0., X2 = 0.;
  // first sample used for the baseline evaluation
  int blStart = GateStart - nSampleBL - 1 > 0 ? GateStart - nSampleBL - 1 : 0;
  TF1 *fitFunc = nullptr; // last fit, OWNED by this WaveForm (deleted in dtor)
  // FFT plans of the last length passed to InitFFT. They are shared by all
  // WaveForms and owned by an internal cache (see WaveForm.cpp): never
  // delete them.
  static TVirtualFFT *fft;
  static TVirtualFFT *ifft;

  // returns a rectangle (TPolyLine) used to show a gate on the plot
  TPolyLine *DrawGate(UShort_t start, UShort_t stop, double Ht);

public:
  WaveForm();
  WaveForm(TArrayS *arr);
  // [OPT] vectors are now taken by const reference (no 80 kB copy per call)
  WaveForm(const std::vector<double> &tr);
  WaveForm(const WaveForm &wf);
  // [OPT] move constructor / move assignment: lets std::vector<WaveForm>
  // relocate its elements without deep-copying every trace on reallocation
  WaveForm(WaveForm &&wf) noexcept;
  WaveForm &operator=(const WaveForm &wf);
  WaveForm &operator=(WaveForm &&wf) noexcept;
  WaveForm(const WaveForm &wf1,
           const WaveForm &wf2); // constructor to concatenate waveforms
  WaveForm(UShort_t sizeOfWaveForms,
           const std::vector<WaveForm>
               &vecOfWaveForm); // Constructor to take average of waveforms

  virtual ~WaveForm();

  // [OPT] Getters return a const reference instead of a full copy.
  // Existing code such as `std::vector<double> t = wf->GetTraces();` or
  // `wf->GetTraces()[i]` keeps working; the copy is only made when the caller
  // asks for one. Do not keep the reference after the WaveForm is destroyed.
  const std::vector<double> &GetTraces() const;
  int GetTracesSize() { return traces.size(); }
  const std::vector<double> &GetTracesSmooth() const;
  const std::vector<double> &GetTracesFFT() const;
  const std::vector<double> &GetTracesFFTPhase() const;

  // status of the optional traces
  bool IsTracesMovBLCorrSet() { return !tracesMovBLCorr.empty(); }
  bool IsTracesSmoothSet() { return !tracesSmooth.empty(); }
  bool IsTracesFFTSet() { return !tracesFFT.empty(); }
  bool IsTracesSet() { return !traces.empty(); }

  // points the static fft/ifft to the (cached) plans for traces of length N
  static void InitFFT(int N);

  // scalar getters
  double GetMeanTime();
  double GetBaseLine();
  UShort_t GetSize();
  bool IsFit();
  double GetFitPar(int val);
  double GetFitParError(int val);
  TF1 *GetFitFunction() { return fitFunc; }
  double GetFitAt(double x) { return fitFunc->Eval(x); }
  double GetScale() { return scale; }
  // double GetX1() { return X1; }
  // double GetX2() { return X2; }

  // ---- setters (fill / replace the traces) ----
  void SetWaveForm(const std::vector<double> &tr);
  void SetWaveForm(const std::vector<double> &tr, Short_t start, Short_t stop);
  void SetWaveForm(const WaveForm &wf);
  void SetWaveForm(const WaveForm &wf, UShort_t start, UShort_t stop,
                   UShort_t blstart = 0, UShort_t nsample = 0);
  void SetTracesMovBLCorr();
  /**
   * @brief Smooth Waveforms.
   *
   * Smooths the waveform saved in traces for the particular hit.
   * kernel size is 10 sigma for gaussian kernel
   * kernel types are
   *    "MovA" for flat moving average (Default)
   *    "Gauss" for gaussian kernel
   *
   * @param sBoxSz smoothing kernel size.
   * @param kernel type of kernel.
   */
  void SetSmooth(UShort_t sBoxSz, const std::string &kernel = "Gauss");
  void SetSmooth();
  void SetSmooth(const std::vector<double> &tr);
  void SetCFD();
  void SetMeanTime();
  void SetMeanTime(const std::vector<double> &tr);
  void SetMeanTime(const std::vector<double> &tr, UShort_t start,
                   UShort_t stop);
  void SetBaseLine();
  void SetBaseLine(TArrayS *arr);
  void SetBaseLine(const std::vector<double> &tr);
  void SetBaseLine(const std::vector<double> &tr, int start, int nSample);
  void SetTracesFFT();
  void SetTracesFFT(const std::string &whichTrace);
  void SetTracesFFT(const std::vector<double> &trace);
  void ReSetTracesFFT(const std::vector<double> &Amp,
                      const std::vector<double> &Phase);
  std::vector<double> EvalTracesFFT(const std::vector<double> &trFFT);
  double EvalBaseLine(int start, int numSamples) const;
  std::vector<double> EvalIFFT(const std::vector<double> &Amp,
                               const std::vector<double> &Phase);

  // ---- plotting on the canvas named "canvas" (reused if it exists) ----
  void Plot();
  void Plot(const std::vector<double> &tr,
            const std::string &option = "CLEAR");
  void Plot(const std::vector<double> &tr1, const std::vector<double> &tr2);
  // ---- analysis helpers ----
  void ShiftWaveForm(int BL);
  double IntegrateWaveForm();
  double IntegrateWaveForm(int startTime, int stopTime);
  double IntegrateWaveForm(const std::vector<double> &tr, int startTime,
                           int stopTime);
  double IntegrateSmoothWaveForm(int startTime, int stopTime);
  double IntegrateBLCorrWaveForm(int startTime, int stopTime);
  double EvalNoisePar2(int startTime = GateStart,
                       int stopTime = GateStart + GateLenLong);
  // void EvalX1X2();
  void FitExponential(int start, int stop);
  void FitFunction(const std::string &func, const std::vector<double> &parLims,
                   int start, int stop);
  void PrintFitParameters() const;
  void FitExponential(UShort_t numExp, int start, int stop);
  std::vector<double> GenerateWaveFromFFT();

  /**
   * @brief Returns peak and valley locations.
   *
   * @param treshold peak-valley value above which WF is considered proper SPE.
   */
  std::pair<std::vector<int>, std::vector<int>>
  DetectPeakValleys(double threshold);
  std::pair<std::vector<int>, std::vector<int>>
  DetectPeakValleys(double threshold, ushort start);

  // [OPT] vector<WaveForm> passed by const reference: previously every call
  // deep-copied ALL waveforms in the vector before averaging them.
  void AverageWaveForms(UShort_t sizeOfWaveForms,
                        const std::vector<WaveForm> &vecOfWaveForm);
  void AverageWaveForms(ULong_t start, UShort_t numWaveForm,
                        UShort_t sizeOfWaveForms,
                        const std::vector<WaveForm> &vecOfWaveForm);
  // void SetScaledWaveForm(double Scale);
  std::vector<double> ScaleWaveForm(double Scale);
  // void SetNormWaveForm();
  std::pair<double, std::vector<double>> NormWaveForm();
  void AddWaveForm(const WaveForm &wf1);
  void ConcatenateWaveForms(const WaveForm &wf1, const WaveForm &wf2);
  std::vector<std::unique_ptr<WaveForm>> SplitWaveForm(UShort_t numSplits);

  // static UShort_t nSampleBL;   // Number of baseline samples
  // static UShort_t smoothBoxSz; // Size of smoothing box

  ClassDef(WaveForm, 1);
};

} // namespace digiAnalysis
#endif /*WaveForm_h*/