#ifndef Global_h
#define Global_h

#include "includes.hh"
#include <RtypesCore.h>

// Global analysis parameters (values are set in src/globals.cpp). All times
// are in samples unless noted otherwise.
namespace digiAnalysis {
extern UShort_t nSampleBL; // number of samples used for the baseline
extern UShort_t smoothBoxSz;  // default smoothing kernel size
extern UShort_t GateStart;    // start of the integration gates
extern UShort_t GateLenLong;  // length of the long gate (energy)
extern UShort_t GateLenShort; // length of the short gate (PSD)
extern UShort_t GateMeanTime; // window after TriggerTime for the mean time
extern UShort_t TriggerTime;  // sample of the trigger in the waveform
extern UShort_t PairCoincWindow; // in ns
extern UShort_t noiseLevelPP;  // samples below this are ignored (meantime)
extern double EvalNormFactor;  // scale evaluated energy to digitizer energy
extern UShort_t nSampleMovBL;  // window of the moving baseline
extern double BLError;         // max. change of the moving baseline
extern double EnergyCutoffBLCorr; // Energy Cutoff for Baseline correction
} // namespace digiAnalysis

#endif
