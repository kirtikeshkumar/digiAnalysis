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
class WaveForm : public TObject {
protected:
  std::vector<double> traces;
  std::vector<double> tracesSmooth;
  std::vector<double> tracesNorm;
  std::vector<double> tracesFFT;
  std::vector<double> tracesFFTPhase;
  std::vector<double> tracesMovBLCorr;
  double meantime;
  double baseline;
  double scale = 0.;
  // double X1 = 0., X2 = 0.;
  int blStart = GateStart - nSampleBL - 1 > 0 ? GateStart - nSampleBL - 1 : 0;
  TF1 *fitFunc = nullptr;
  static TVirtualFFT *fft;
  static TVirtualFFT *ifft;

  TPolyLine *DrawGate(UShort_t start, UShort_t stop, double Ht);

public:
  WaveForm();
  WaveForm(TArrayS *arr);
  WaveForm(const std::vector<double> tr);
  WaveForm(const WaveForm &wf);
  WaveForm(const WaveForm &wf1,
           const WaveForm &wf2); // constructor to concatenate waveforms
  WaveForm(UShort_t sizeOfWaveForms,
           const std::vector<WaveForm>
               vecOfWaveForm); // Constructor to take average of waveforms

  virtual ~WaveForm();

  std::vector<double> GetTraces();
  int GetTracesSize() { return traces.size(); }
  std::vector<double> GetTracesSmooth();
  std::vector<double> GetTracesFFT();
  std::vector<double> GetTracesFFTPhase();

  bool IsTracesMovBLCorrSet() { return !tracesMovBLCorr.empty(); }
  bool IsTracesSmoothSet() { return !tracesSmooth.empty(); }
  bool IsTracesFFTSet() { return !tracesFFT.empty(); }
  bool IsTracesSet() { return !traces.empty(); }

  static void InitFFT(int N);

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

  void SetWaveForm(const std::vector<double> tr);
  void SetWaveForm(const std::vector<double> tr, Short_t start, Short_t stop);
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
  void SetSmooth(UShort_t sBoxSz, std::string kernel = "Gauss");
  void SetSmooth();
  void SetSmooth(const std::vector<double> tr);
  void SetCFD();
  void SetMeanTime();
  void SetMeanTime(const std::vector<double> tr);
  void SetMeanTime(const std::vector<double> tr, UShort_t start, UShort_t stop);
  void SetBaseLine();
  void SetBaseLine(TArrayS *arr);
  void SetBaseLine(const std::vector<double> tr);
  void SetBaseLine(const std::vector<double> tr, int start, int nSample);
  void SetTracesFFT();
  void SetTracesFFT(std::string whichTrace);
  void SetTracesFFT(std::vector<double> trace);
  void ReSetTracesFFT(const std::vector<double> Amp,
                      const std::vector<double> Phase);
  std::vector<double> EvalTracesFFT(std::vector<double> trFFT);
  double EvalBaseLine(int start, int numSamples) const;
  std::vector<double> EvalIFFT(const std::vector<double> Amp,
                               const std::vector<double> Phase);

  void Plot();
  void Plot(std::vector<double> tr, const std::string &option = "CLEAR");
  void Plot(std::vector<double> tr1, std::vector<double> tr2);
  void ShiftWaveForm(int BL);
  double IntegrateWaveForm();
  double IntegrateWaveForm(int startTime, int stopTime);
  double IntegrateWaveForm(std::vector<double> tr, int startTime, int stopTime);
  double IntegrateSmoothWaveForm(int startTime, int stopTime);
  double IntegrateBLCorrWaveForm(int startTime, int stopTime);
  double EvalNoisePar2(int startTime = GateStart,
                       int stopTime = GateStart + GateLenLong);
  // void EvalX1X2();
  void FitExponential(int start, int stop);
  void FitFunction(std::string func, std::vector<double> parLims, int start,
                   int stop);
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

  void AverageWaveForms(UShort_t sizeOfWaveForms,
                        const std::vector<WaveForm> vecOfWaveForm);
  void AverageWaveForms(ULong_t start, UShort_t numWaveForm,
                        UShort_t sizeOfWaveForms,
                        const std::vector<WaveForm> vecOfWaveForm);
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