#include "Analysis.h"
#include "Pair.h"
#include "WaveForm.h"
#include "globals.h"
#include "includes.hh"
#include "singleHits.h"
#include <RtypesCore.h>
#include <TApplication.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TMath.h>
#include <TString.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <memory>
#include <ratio>
#include <string>
#include <vector>

int main(int argc, char *argv[]) {
  TApplication *fApp = new TApplication("TEST", NULL, NULL);

  // Read the SPE graph and extract the points
  std::string fname = "SPEWF_Am_Averaged_Isolated.root";
  TFile *file = new TFile(fname.c_str(), "READ");
  TGraph *SPEgr = (TGraph *)file->Get("Graph");

  std::vector<double> SPE;
  int N = SPEgr->GetN();

  for (int i = 100; i < N; i++) {
    double x, y;
    SPEgr->GetPoint(i, x, y);
    SPE.push_back(y);
  }

  file->Close();

  // Define the fit function
  std::string funcSPE =
      Form("[0] - ([1]*exp([2]*(x-[3])))/(exp([4]*(x-[5]))+1)");
  std::vector<double> parLimSPE = {-1,  1,     0.5, 15,    -0.1, -0.0001,
                                   140, 170.0, -3,  -0.01, 140,  160.0};
  funcSPE += " + [6]*exp(-0.5*((x-[7])/[8])*((x-[7])/[8]))";
  parLimSPE.insert(parLimSPE.end(), {0.9, 200, 148, 152, 0.9, 2});
  funcSPE += "- [9]*exp(-0.5*((x-[10])/[11])*((x-[10])/[11]))";
  parLimSPE.insert(parLimSPE.end(), {0.001, 100, 150, 156, 0.5, 5});
  int numParSet = 12;
  int numGauss = 8;
  double gaussMid = 150;
  for (int inum = 0; inum < numGauss; inum++) {
    funcSPE += Form(" + [%d]*exp(-0.5*((x-[%d])/[%d])*((x-[%d])/[%d]))",
                    (numParSet), (numParSet + 1), (numParSet + 2),
                    (numParSet + 1), (numParSet + 2));
    numParSet += 3;
    std::cout << inum << " : " << gaussMid << std::endl;
    parLimSPE.insert(parLimSPE.end(),
                     {0.1, 200, gaussMid - 8, gaussMid + 8, 1, 4});

    // below is the function in the paper 2025 JINST 20 P03019
    // funcSPE += Form(
    //     " + ((x>[%d]) ?
    //     [%d]*exp(-0.5*pow(TMath::Log((x-[%d])/[%d])/[%d],2)) "
    //     ": 0)",
    //     4 + inum * 4, 3 + inum * 4, 4 + inum * 4, 5 + inum * 4, 6 + inum *
    //     4);
    // parLimSPE.insert(parLimSPE.end(),
    //                  {0.1, 6, gaussMid - 5, gaussMid + 10, 1, 8, 0.1, 3 });
    gaussMid += 10;
  }

  funcSPE +=
      Form(" + [%d]*exp(-0.5*((x-[%d])/[%d])*((x-[%d])/[%d]))", (numParSet),
           (numParSet + 1), (numParSet + 2), (numParSet + 1), (numParSet + 2));
  parLimSPE.insert(parLimSPE.end(), {0.1, 200, 120, 130, 1, 5});
  // numParSet += 3;
  // funcSPE += Form("+[%d]*x+[%d]", numParSet, numParSet + 1);

  digiAnalysis::WaveForm *WFSPE = new digiAnalysis::WaveForm(SPE);
  WFSPE->SetSmooth(20);

  std::cout << funcSPE << std::endl;
  WFSPE->FitFunction(funcSPE, parLimSPE, 115, 240);
  // WFAveraged->Plot();
  WFSPE->PrintFitParameters();

  WFSPE->Plot();
  fApp->Run();
}