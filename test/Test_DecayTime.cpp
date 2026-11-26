#include "Analysis.h"
#include "Pair.h"
#include "WaveForm.h"
#include "globals.h"
#include "includes.hh"
#include "singleHits.h"
#include <RtypesCore.h>
#include <TApplication.h>
#include <TCanvas.h>
#include <TH1.h>
#include <TH2.h>
#include <TMath.h>
#include <TString.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <ratio>
#include <string>
#include <utility>
#include <vector>

int main(int argc, char *argv[]) {
#ifdef WAVES
  TApplication *fApp = new TApplication("TEST", NULL, NULL);
  std::cout << "hello DigiAnalysis..." << std::endl;

  // std::string fname =
  //     "/home/kirtikesh/Analysis/DATA/LeadPit/CopperLining/CoincidenceStudies/"
  //     "NaI_13_CoincidenceStudies_Cs_HV_1900V_1365V_240min_2Vpp/FILTERED/"
  //     "SDataF_NaI_13_CoincidenceStudies_Cs_HV_1900V_1365V_240min_2Vpp.root";

  // std::string fname = "/home/kirtikesh/Analysis/DATA/LeadPit/CopperLining/"
  //                     "CoincidenceStudies/01JuneNoSrc/"
  //                     "NaI1342_June26_1750_1345_1350_1350_NoSrc_Thresh_2_30_"
  //                     "300_WAVES_Coinc_144ns_LeadPit_Sum_BLCorrected.root";

  // std::string fname = "/home/kirtikesh/Analysis/DATA/LeadPit/CopperLining/"
  //                     "CoincidenceStudies/01JuneNoSrc/"
  //                     "NaI1342_04June26_1750_1345_1350_1350_NoSrc_Thresh_120_"
  //                     "300_WAVES_Singles_LeadPit_45/FILTERED/"
  //                     "DataF_NaI1342_04June26_1750_1345_1350_1350_NoSrc_Thresh_"
  //                     "120_300_WAVES_Singles_LeadPit_45_BLCorrected.root";

  // std::string fname =
  //     "/home/kirtikesh/Analysis/DATA/extCoincSep/1800V/Data/PairFiles/"
  //     "pair_PreTrig1000.root";

  std::string fname =
      "/home/kirtikesh/Analysis/DATA/extCoincSep/1800V/Data/"
      "NaI134_NoSrc_WAVES_SplitSignal_Gain_6_Acquisition_4_ExtTrig_Threshold_"
      "6mV_160nsPromt_270nsDelay_800nsLong_1200nsCoinc_PreTrig1000_BLC_"
      "12OctSum."
      "root";

  digiAnalysis::Analysis an(0, fname, 0, 100000, 01);
  std::cout << "getting the vector from an" << std::endl;

  std::vector<std::unique_ptr<digiAnalysis::singleHits>> &hitsVector =
      an.GetSingleHitsVec();
  int nentries = hitsVector.size();
  std::cout << "got the vector from an: " << nentries << std::endl;

  bool keepGoing = true;
  std::string userInput;
  TH2 *hDecTime =
      new TH2F("hDecTime", "DecayTime vs Energy", 150, 0, 150, 500, 0, 5000);

  TProfile *havDecTime =
      new TProfile("havDecTime", "Average decay time", 150, 0, 150, 10, 500);

  TH2 *hEMT = new TH2F("hEMT", "hEMT", 150, 0, 150, 1000, 0, 4);
  TH2 *hX1X2 = new TH2F("hX1X2", "hX1X2", 1200, -0.2, 1, 1200, -0.2, 1);
  TH2 *hX1X2_1 = new TH2F("hX1X2_1", "hX1X2_1", 1200, -0.2, 1, 1200, -0.2, 1);

  digiAnalysis::WaveForm *wfPtr = nullptr;
  double meanTime, energy, X1, X2;
  for (int iter = 0; iter < nentries && keepGoing; iter++) {
    if (iter % 10000 == 0)
      std::cout << iter << " : " << hitsVector[iter]->GetEnergy() << std::endl;
    if (hitsVector[iter]->GetChNum() == 0) {
      double preint = hitsVector[iter]->GetWFPtr()->IntegrateWaveForm(
                          0, digiAnalysis::GateStart) /
                      digiAnalysis::GateStart;
      if (preint < 5.0) {
        meanTime = hitsVector[iter]->GetMeanTime();
        // std::cout << std::endl << iter << std::endl;

        energy = hitsVector[iter]->GetEnergy() * 0.0062915 +
                 0.3047; //* 0.09032 - 3.385;
        std::pair<double, double> res = hitsVector[iter]->SetX1X2();
        X1 = res.first;
        X2 = res.second;
        hX1X2->Fill(X1, X2);
        if (X2 > 0.2 and X2 < -1.0 * X1 + 0.9 and X1 > 0.0) {
          double newLam = hitsVector[iter]->GetWFPtr()->EvalNoisePar2();
          if (fabs(meanTime - 2.0) < 0.2 and newLam > 3.44 * meanTime - 13.4 and
              newLam > -5.5) {
            hEMT->Fill(energy, hitsVector[iter]->GetMeanTime());
            hX1X2_1->Fill(X1, X2);
            wfPtr = hitsVector[iter]->GetWFPtr();
            wfPtr->SetSmooth(40);
            wfPtr->FitExponential(1, 550, 1500);
            if (wfPtr->IsFit()) {
              // std::cout << iter << std::endl;
              hDecTime->Fill(energy, wfPtr->GetFitPar(1) * 2);
              havDecTime->Fill(energy, wfPtr->GetFitPar(1) * 2);
              // std::cout << iter << std::endl;
            }

            // std::cout << iter << std::endl;
            if (energy < 1.5 and wfPtr->GetFitPar(1) * 2 < 170 and
                wfPtr->GetFitPar(1) * 2 > 120) {
              wfPtr->Plot();
              std::cout << "Energy: " << energy
                        << " par val: " << wfPtr->GetFitPar(1) * 2
                        << " meanTime: " << hitsVector[iter]->GetMeanTime()
                        << std::endl;
              std::cout << "Do you want to see the next waveform? (y/n): ";
              std::getline(std::cin, userInput);
              if (userInput != "y" && userInput != "Y") {
                keepGoing = false;
              }
            }
          }
        }
      }
    }
  }

  TCanvas *c1 = new TCanvas("c1", "DecayTime vs Energy", 800, 600);
  hDecTime->Draw("COLZ");
  TCanvas *c2 = new TCanvas("c2", "Average DecayTime vs Energy", 800, 600);
  havDecTime->SetErrorOption("s");
  havDecTime->SetMarkerStyle(20);
  havDecTime->Draw("E1");
  TCanvas *c3 = new TCanvas("c3", "Energy vs MeanTime", 800, 600);
  hEMT->Draw("COLZ");
  TCanvas *c4 = new TCanvas("c4", "X1 vs X2 no cuts", 800, 600);
  hX1X2->Draw();
  TCanvas *c5 = new TCanvas("c5", "X1 vs X2 cuts", 800, 600);
  hX1X2_1->Draw();
  fApp->Run();
#else
  std::cout << "Build with WAVES set to ON" << std::endl;
#endif
}