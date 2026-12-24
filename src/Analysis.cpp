#include "Analysis.h"
#include "Pair.h"
#include "RtypesCore.h"
#include "globals.h"
#include "includes.hh"
#include "singleHits.h"
#include <TTree.h>
#include <algorithm>
#include <iostream>
#include <memory>
#include <utility>

using namespace std;

/*
** ============================================================================
**  MEMORY / SPEED NOTES (claudeoptimization branch)
** ============================================================================
**  Lines marked [OPT] were changed to reduce memory use and loading time,
**  lines marked [FIX] fix a bug found on the way. The original code is kept
**  as comments next to the new code. The main changes in this file:
**
**  1. Reading order. BuildIndex("Timestamp") gives the entries in time order,
**     but in a CoMPASS file the entries are not stored in time order (they
**     are grouped per board/channel buffer). The 10000 sample waveforms are
**     compressed in large baskets holding many entries, so reading the
**     entries in TIME order made ROOT decompress the same basket again and
**     again (random access). Now the list of wanted entries is sorted by
**     FILE order, read sequentially, and every hit is put back at its time
**     ordered position. The resulting vecOfHits is identical (same hits,
**     same order, same hitNum) but each basket is decompressed only once.
**
**  2. Energy cut first. Only the small "Energy" branch is read to apply the
**     EThreshold cut. The waveform (Samples) is only read and decompressed
**     for hits that pass the cut.
**
**  3. Ownership. The TFile (and with it the TTree and its index), the TArrayS
**     buffer for the samples and the Pair buffer were never deleted. They are
**     now owned by std::unique_ptr and released when LoadData returns.
**
**  4. Pairs are constructed directly from the two hits (one deep copy of the
**     hits) instead of SetPair() + copy constructor (two deep copies).
** ============================================================================
*/

namespace digiAnalysis {
// Constructors: store file name / threshold and load the data immediately
Analysis::Analysis() {
  EnergyThreshold = 0;
  fDatafileName = "";
}

Analysis::Analysis(std::string datafilename, ULong64_t numOfEvents,
                   double EThreshold) {
  if (datafilename.empty()) {
    throw std::logic_error("Data file name is empty!");
  }
  fDatafileName = datafilename;
  EnergyThreshold = EThreshold;
  LoadData(numOfEvents, EnergyThreshold);
}

Analysis::Analysis(std::string datafilename, ULong64_t start,
                   ULong64_t numOfEvents, double EThreshold) {
  if (datafilename.empty()) {
    throw std::logic_error("Data file name is empty!");
  }
  fDatafileName = datafilename;
  EnergyThreshold = EThreshold;
  LoadData(start, numOfEvents, EnergyThreshold);
}

Analysis::Analysis(UShort_t channel, std::string datafilename, ULong64_t start,
                   ULong64_t numOfEvents, double EThreshold) {
  if (datafilename.empty()) {
    throw std::logic_error("Data file name is empty!");
  }
  fDatafileName = datafilename;
  EnergyThreshold = EThreshold;
  LoadData(channel, start, numOfEvents, EnergyThreshold);
}

void Analysis::LoadData(ULong64_t numOfEvents, double EThreshold) {
  LoadData(0, numOfEvents, EThreshold);
}

// Loads numOfEvents hits starting from the start-th hit in TIME order with
// Energy >= EThreshold. Works for CoMPASS trees (Data_F / Data_R / Data) and
// for files of saved pairs (Data_Pair).
void Analysis::LoadData(ULong64_t start, ULong64_t numOfEvents,
                        double EThreshold) {
  // Release all previously loaded hits and pairs (swap with an empty vector
  // also releases the capacity of the vectors)
  std::vector<std::unique_ptr<singleHits>>().swap(vecOfHits);
  std::vector<std::unique_ptr<Pair>>().swap(vecOfPairs);

  // [OPT] buffers handed to ROOT with SetBranchAddress. They are declared
  // BEFORE the file so that they are destroyed AFTER it (the tree, owned by
  // the file, still points to them until the file is deleted).
  // Previously `Samples` was allocated by ROOT and `detPair` with new, and
  // both leaked at every call.
  std::unique_ptr<TArrayS> samplesBuffer(new TArrayS());
  std::unique_ptr<Pair> pairBuffer(new Pair());

  // TFile *fp = new TFile(fDatafileName.c_str(), "READ");
  // [OPT] the file is now deleted when LoadData returns (it used to leak; the
  // old code only called Close()).
  std::unique_ptr<TFile> fp(new TFile(fDatafileName.c_str(), "READ"));

  if (!fp || fp->IsZombie()) {
    std::cerr << "Error: Unable to open file " << fDatafileName << std::endl;
    return; // Exit or handle the error appropriately
  }

  TTree *tr = (TTree *)fp->Get("Data_F");
  bool isPair = false;

  // Check if the TTree was retrieved successfully
  if (!tr) {
    std::cerr << "Error: Unable to retrieve TTree 'Data_F' from file."
              << std::endl;
    // fp->Close();
    // return; // Exit or handle the error appropriately
    tr = (TTree *)fp->Get("Data_R");
    if (!tr) {
      std::cerr << "Error: Unable to retrieve TTree 'Data_R' from file."
                << std::endl;
      tr = (TTree *)fp->Get("Data_Pair");
      if (!tr) {
        std::cerr << "Error: Unable to retrieve TTree 'Data_Pair' from file."
                  << std::endl;
        tr = (TTree *)fp->Get("Data");
        if (!tr) {
          std::cerr << "Error: Unable to retrieve TTree 'Data' from file."
                    << std::endl;
          fp->Close();
          return; // Exit or handle the error appropriately
        }
      } else {
        isPair = true;
      }
    }
  }

  Long64_t nentries = tr->GetEntries();

  std::cout << "Loading data from: " << fDatafileName << " (" << numOfEvents
            << " / " << nentries << " events)" << std::endl;

  Long64_t nbytes = 0;

  if (numOfEvents + start > nentries) {
    std::cout << "Warning in LoadData: Cannot fetch till "
              << start + numOfEvents << " entries from file containing "
              << nentries << " entries" << std::endl;
    numOfEvents = nentries - start;
  }

  if (start > nentries) {
    std::cout << "Warning in LoadData: Cannot fetch " << start
              << " th entry from file containing " << nentries << " entries"
              << std::endl;
    start = 0;
    numOfEvents = nentries;
  }

  if (numOfEvents == 0) {
    std::cout << "Warning in LoadData: 0 numOfEvents passed to LoadData, "
                 "fetching all entries after "
              << start << std::endl;
    numOfEvents = nentries - start;
  }

  if (!isPair) {
    // Declaration of leaves types
    UShort_t Channel = 0;
    ULong64_t Timestamp = 0;
    UShort_t Board = 0;
    UShort_t Energy = 0;
    UShort_t EnergyShort = 0;
    // #ifdef WAVES
    // TArrayS *Samples = nullptr;
    TArrayS *Samples = samplesBuffer.get(); // [OPT] owned by samplesBuffer
    // #endif

    // TTree *tr = GetTreeFromFile(fDatafileName);

    // Set branch addresses.
    tr->SetBranchAddress("Channel", &Channel);
    tr->SetBranchAddress("Timestamp", &Timestamp);
    tr->SetBranchAddress("Board", &Board);
    tr->SetBranchAddress("Energy", &Energy);
    tr->SetBranchAddress("EnergyShort", &EnergyShort);
#ifdef WAVES
    tr->SetBranchAddress("Samples", &Samples);
    std::cout << "Branch waves set" << std::endl;
#endif
    // [OPT] direct access to the Energy branch for the cheap energy cut
    TBranch *bEnergy = tr->GetBranch("Energy");

    //////////////////////////////////////////////////////////////////////////////
    /// SORTING
    //////////////////////////////////////////////////////////////////////////////

    std::cout << "Now sorting: " << nentries << " entries in order of timestamp"
              << std::endl;

    tr->BuildIndex("Timestamp");
    TTreeIndex *index = (TTreeIndex *)tr->GetTreeIndex();
    if (!index) {
      std::cerr << "Error creating tree index!" << std::endl;
      gROOT->ProcessLine(".q");
      return;
    }
    Long64_t *indices = index->GetIndex();
    if (!indices) {
      std::cerr << "Error retrieving index array!" << std::endl;
      gROOT->ProcessLine(".q");
      return;
    }

    std::cout << "sorting done" << std::endl;
    //////////////////////////////////////////////////////////////////////////////
    /// READING
    //////////////////////////////////////////////////////////////////////////////
    // for (ULong64_t iev = start; iev < start + numOfEvents; iev++) {
    //   if ((iev - start) % 100000 == 0) {
    //     std::cout << "Reading: " << iev << " \t: " << indices[iev] <<
    //     std::endl;
    //   }
    //   nbytes += tr->GetEntry(indices[iev]);
    //   if (Energy >= EThreshold) {
    // #ifndef WAVES
    //     std::unique_ptr<singleHits> hit = std::make_unique<singleHits>(
    //         iev, Channel, Board, Timestamp, Energy, EnergyShort);
    // #else
    //     std::unique_ptr<singleHits> hit = std::make_unique<singleHits>(
    //         iev, Channel, Board, Timestamp, Energy, EnergyShort, Samples);
    // #endif
    //     vecOfHits.push_back(std::move(hit));
    //   }
    // }

    // [OPT] Step 1: list of (tree entry, time ordered position iev) of the
    // requested range, sorted in FILE order for sequential reading.
    std::vector<std::pair<Long64_t, ULong64_t>> readOrder;
    readOrder.reserve(numOfEvents);
    for (ULong64_t iev = start; iev < start + numOfEvents; iev++) {
      readOrder.emplace_back(indices[iev], iev);
    }
    std::sort(readOrder.begin(), readOrder.end());

    // [OPT] Step 2: read sequentially. The hits are stored at their time
    // ordered position (iev - start) in a temporary vector of pointers.
    std::vector<std::unique_ptr<singleHits>> timeOrderedHits(numOfEvents);
    ULong64_t nRead = 0;
    for (const auto &entryAndPos : readOrder) {
      const Long64_t entry = entryAndPos.first;
      const ULong64_t iev = entryAndPos.second;
      if (nRead % 100000 == 0) {
        std::cout << "Reading: " << nRead << " \t: " << entry << std::endl;
      }
      nRead++;
      // cheap energy cut: read only the Energy branch first
      if (bEnergy) {
        nbytes += bEnergy->GetEntry(entry);
        if (!(Energy >= EThreshold)) {
          continue; // waveform of a rejected hit is never decompressed
        }
      }
      nbytes += tr->GetEntry(entry); // read all branches incl. waveform
      if (Energy >= EThreshold) {
#ifndef WAVES
        std::unique_ptr<singleHits> hit = std::make_unique<singleHits>(
            iev, Channel, Board, Timestamp, Energy, EnergyShort);
#else
        std::unique_ptr<singleHits> hit = std::make_unique<singleHits>(
            iev, Channel, Board, Timestamp, Energy, EnergyShort, Samples);
#endif
        timeOrderedHits[iev - start] = std::move(hit);
      }
    }

    // [OPT] Step 3: move the hits to vecOfHits in time order (same order as
    // the old code produced). Only pointers are moved, no waveform copies.
    ULong64_t nAccepted = 0;
    for (const auto &hit : timeOrderedHits) {
      if (hit) {
        nAccepted++;
      }
    }
    vecOfHits.reserve(nAccepted);
    for (auto &hit : timeOrderedHits) {
      if (hit) {
        vecOfHits.push_back(std::move(hit));
      }
    }
  } else {
    // Code to load pairs
    // Pair *detPair = new Pair();
    Pair *detPair = pairBuffer.get(); // [OPT] owned by pairBuffer (leaked)
    tr->SetBranchAddress("pair", &detPair);
    vecOfPairs.reserve(numOfEvents);    // [OPT] single allocation
    vecOfHits.reserve(2 * numOfEvents); // [OPT] single allocation
    for (ULong64_t iev = start; iev < start + numOfEvents; iev++) {
      if ((iev - start) % 100000 == 0) {
        std::cout << "Reading: " << iev << std::endl;
      }
      nbytes += tr->GetEntry(iev);
      // detPair->Print();
      vecOfPairs.push_back(std::make_unique<Pair>(*detPair));
      vecOfHits.push_back(
          std::make_unique<singleHits>(*detPair->GetHitPtr(-1)));
      vecOfHits.push_back(
          std::make_unique<singleHits>(*detPair->GetHitPtr(-2)));
    }
  }
  fp->Close();
  // [OPT] fp (TFile + TTree + index) is deleted here by the unique_ptr, then
  // the sample and pair buffers.
}

// Loads numOfEvents hits of ONE channel (in time order) with
// Energy >= EThreshold. `start` is the position in the (Channel, Timestamp)
// sorted index; if it is not inside the range of the channel reading starts
// at the first hit of the channel.
void Analysis::LoadData(UShort_t channel, ULong64_t start,
                        ULong64_t numOfEvents, double EThreshold) {
  vecOfHits.clear();

  // [OPT] buffer for the samples, destroyed after the file (see above)
  std::unique_ptr<TArrayS> samplesBuffer(new TArrayS());

  // TFile *fp = new TFile(fDatafileName.c_str(), "READ");
  // [OPT] file deleted automatically when LoadData returns (used to leak)
  std::unique_ptr<TFile> fp(new TFile(fDatafileName.c_str(), "READ"));

  if (!fp || fp->IsZombie()) {
    std::cerr << "Error: Unable to open file " << fDatafileName << std::endl;
    return; // Exit or handle the error appropriately
  }

  TTree *tr = (TTree *)fp->Get("Data_F");

  // Check if the TTree was retrieved successfully
  if (!tr) {
    std::cerr << "Error: Unable to retrieve TTree 'Data_F' from file."
              << std::endl;
    // fp->Close();
    // return; // Exit or handle the error appropriately
    tr = (TTree *)fp->Get("Data_R");
    if (!tr) {
      std::cerr << "Error: Unable to retrieve TTree 'Data_R' from file."
                << std::endl;
      tr = (TTree *)fp->Get("Data");
      if (!tr) {
        std::cerr << "Error: Unable to retrieve TTree 'Data_R' from file."
                  << std::endl;
        fp->Close();
        return; // Exit or handle the error appropriately
      }
    }
  }
  // Declaration of leaves types
  UShort_t Channel = 0;
  ULong64_t Timestamp = 0;
  UShort_t Board = 0;
  UShort_t Energy = 0;
  UShort_t EnergyShort = 0;
  // #ifdef WAVES
  // TArrayS *Samples = nullptr;
  TArrayS *Samples = samplesBuffer.get(); // [OPT] owned by samplesBuffer
  // #endif

  std::cout << "Loading data from: " << fDatafileName << " (" << numOfEvents
            << " events) for Channel: " << channel << std::endl;
  // TTree *tr = GetTreeFromFile(fDatafileName);

  // Set branch addresses.
  tr->SetBranchAddress("Channel", &Channel);
  tr->SetBranchAddress("Timestamp", &Timestamp);
  tr->SetBranchAddress("Board", &Board);
  tr->SetBranchAddress("Energy", &Energy);
  tr->SetBranchAddress("EnergyShort", &EnergyShort);
#ifdef WAVES
  tr->SetBranchAddress("Samples", &Samples);
  std::cout << "Branch waves set" << std::endl;
#endif
  // [OPT] direct access to the small branches used for the selection
  TBranch *bChannel = tr->GetBranch("Channel");
  TBranch *bEnergy = tr->GetBranch("Energy");

  Long64_t nentries = tr->GetEntries();
  Long64_t nbytes = 0;

  if (numOfEvents + start > nentries) {
    std::cout << "Warning in LoadData: Cannot fetch till" << start + numOfEvents
              << " entries from file containing " << nentries << " entries"
              << std::endl;
    numOfEvents = nentries - start;
  }

  if (start > nentries) {
    std::cout << "Warning in LoadData: Cannot fetch " << start
              << " th entry from file containing " << nentries << " entries"
              << std::endl;
    start = 0;
    numOfEvents = nentries;
  }

  if (numOfEvents == 0) {
    std::cout << "Warning in LoadData: 0 numOfEvents passed to LoadData, "
                 "fetching all entries after "
              << start << std::endl;
    numOfEvents = nentries - start;
  }

  //////////////////////////////////////////////////////////////////////////////
  /// SORTING
  //////////////////////////////////////////////////////////////////////////////

  std::cout << "Now sorting: " << nentries
            << " entries in order of Channel Number and Timestamp" << std::endl;

  tr->BuildIndex("Channel", "Timestamp");
  TTreeIndex *index = (TTreeIndex *)tr->GetTreeIndex();
  if (!index) {
    std::cerr << "Error creating tree index!" << std::endl;
    gROOT->ProcessLine(".q");
    return;
  }
  Long64_t *indices = index->GetIndex();
  if (!indices) {
    std::cerr << "Error retrieving index array!" << std::endl;
    gROOT->ProcessLine(".q");
    return;
  }

  std::cout << "sorting done" << std::endl;
  //////////////////////////////////////////////////////////////////////////////
  /// READING
  //////////////////////////////////////////////////////////////////////////////
  ULong64_t nev = 0;
  Long64_t first = -1;
  Long64_t last = -1;
  const Long64_t *values = index->GetIndexValues();
  for (Long64_t i = 0; i < index->GetN(); ++i) {
    if (values[i] == channel) {
      first = i;
      break;
    }
  }
  for (Long64_t i = first; i < index->GetN(); ++i) {
    if (values[i] != channel) {
      last = i;
      break;
    }
  }

  if (first < 0) {
    std::cout << "Channel " << channel << " not found\n";
    return;
  }
  ULong64_t iev = first;
  if (first <= start and last >= start) {
    iev = start;
    std::cout << "Reading " << numOfEvents << " from " << start << std::endl;
  } else {
    std::cout << "WARNING: start event is not in range of channel events: "
              << first << " - " << last << std::endl;
    std::cout << "Reading " << numOfEvents << " from start" << std::endl;
  }
  // while (nev < numOfEvents && iev < nentries) {
  //   nbytes += tr->GetEntry(indices[iev]);
  //   if (iev % 100000 == 0) {
  //     std::cout << "Reading: " << iev << " \t: " << indices[iev] <<
  //     std::endl;
  //   }
  //   if (Channel < channel) {
  //     iev += 1;
  //     continue;
  //   } else if (Energy >= EThreshold and Channel == channel) {
  // #ifndef WAVES
  //     std::unique_ptr<singleHits> hit = std::make_unique<singleHits>(
  //         iev, Channel, Board, Timestamp, Energy, EnergyShort);
  // #else
  //     std::unique_ptr<singleHits> hit = std::make_unique<singleHits>(
  //         iev, Channel, Board, Timestamp, Energy, EnergyShort, Samples);
  // #endif
  //     vecOfHits.push_back(std::move(hit));
  //     nev += 1;
  //   } else if (Channel > channel) {
  //     break;
  //   }
  //   iev += 1;
  // }

  // [OPT] Pass 1 (selection): exactly the same loop logic as the old code,
  // but only the small Channel and Energy branches are read. The selected
  // (tree entry, index position) pairs are remembered.
  std::vector<std::pair<Long64_t, ULong64_t>> selected;
  selected.reserve(std::min<ULong64_t>(numOfEvents, nentries));
  while (nev < numOfEvents && iev < nentries) {
    const Long64_t entry = indices[iev];
    if (bChannel && bEnergy) {
      nbytes += bChannel->GetEntry(entry);
      nbytes += bEnergy->GetEntry(entry);
    } else {
      nbytes += tr->GetEntry(entry); // fallback: branches not found
    }
    if (iev % 100000 == 0) {
      std::cout << "Reading: " << iev << " \t: " << indices[iev] << std::endl;
    }
    if (Channel < channel) {
      iev += 1;
      continue;
    } else if (Energy >= EThreshold and Channel == channel) {
      selected.emplace_back(entry, iev);
      nev += 1;
    } else if (Channel > channel) {
      break;
    }
    iev += 1;
  }

  // [OPT] Pass 2 (reading): read the selected entries in FILE order
  // (sequential, each compressed basket is decompressed only once) and store
  // every hit at its position in the selection (= time order).
  std::vector<size_t> fileOrder(selected.size());
  for (size_t k = 0; k < fileOrder.size(); k++) {
    fileOrder[k] = k;
  }
  std::sort(fileOrder.begin(), fileOrder.end(), [&selected](size_t a, size_t b) {
    return selected[a].first < selected[b].first;
  });
  std::vector<std::unique_ptr<singleHits>> orderedHits(selected.size());
  for (size_t k : fileOrder) {
    const Long64_t entry = selected[k].first;
    const ULong64_t hitIndex = selected[k].second;
    nbytes += tr->GetEntry(entry);
#ifndef WAVES
    orderedHits[k] = std::make_unique<singleHits>(hitIndex, Channel, Board,
                                                  Timestamp, Energy, EnergyShort);
#else
    orderedHits[k] = std::make_unique<singleHits>(
        hitIndex, Channel, Board, Timestamp, Energy, EnergyShort, Samples);
#endif
  }
  vecOfHits.reserve(vecOfHits.size() + orderedHits.size());
  for (auto &hit : orderedHits) {
    vecOfHits.push_back(std::move(hit));
  }
  fp->Close();
}

// NOTE: SaveData is unfinished in this commit: the branches are never created
// (SetBranchAddress on a new tree), nothing is filled or written, and the file
// object is not deleted. It is not called anywhere; left unchanged on purpose.
void Analysis::SaveData(std::string fname, int channel) {
  TFile *fp = new TFile(fname.c_str(), "WRITE");
  TTree *tr = new TTree("Data_F", "Data_F");
  // Declaration of leaves types
  UShort_t Channel;
  ULong64_t Timestamp;
  UShort_t Board;
  UShort_t Energy;
  UShort_t EnergyShort;
  // #ifdef WAVES
  TArrayS *Samples = nullptr;
  // #endif
  tr->SetBranchAddress("Channel", &Channel);
  tr->SetBranchAddress("Timestamp", &Timestamp);
  tr->SetBranchAddress("Board", &Board);
  tr->SetBranchAddress("Energy", &Energy);
  tr->SetBranchAddress("EnergyShort", &EnergyShort);
#ifdef WAVES
  tr->SetBranchAddress("Samples", &Samples);
  std::cout << "Branch waves set" << std::endl;
#endif

  for (const std::unique_ptr<digiAnalysis::singleHits> &s : vecOfHits) {
    Channel = s->GetChNum();
    Timestamp = s->GetTimestamp();
    Board = s->GetBoard();
    Energy = s->GetEnergy();
    EnergyShort = s->GetEnergyShort();
  }
}

// Stores hit at position hitIndx (replaces an existing hit, appends at end)
void Analysis::SetSingleHit(ULong64_t hitIndx,
                            std::unique_ptr<singleHits> hit) {
  if (hitIndx < vecOfHits.size()) {
    if (vecOfHits[hitIndx] == nullptr) {
      vecOfHits[hitIndx] = std::move(hit);
    } else {
      std::cout << "Warning in Analysis::SetSingleHit. hitIndx not Empty"
                << std::endl;
      vecOfHits[hitIndx] = std::move(hit);
    }
  } else if (hitIndx == vecOfHits.size()) {
    vecOfHits.push_back(std::move(hit));
  } else {
    std::cout << "Error in Analysis::SetSingleHit. hitIndx "
              << hitIndx - vecOfHits.size() << " out of bounds" << std::endl;
    std::cout << "hit added at end of vector";
    vecOfHits.push_back(std::move(hit));
  }
}

// Deletes the hit at hitNum (frees its memory) and leaves a nullptr there.
// Call ResizeHitsVector() afterwards to remove the empty slots.
void Analysis::DeleteHit(ULong64_t hitNum) {
  if (hitNum < vecOfHits.size()) {
    vecOfHits.push_back(nullptr);
    std::swap(vecOfHits[hitNum], vecOfHits.back());
    vecOfHits.pop_back();
  }
}

// Removes all nullptr entries from vecOfHits
void Analysis::ResizeHitsVector() {
  vecOfHits.erase(std::remove_if(vecOfHits.begin(), vecOfHits.end(),
                                 [](const std::unique_ptr<singleHits> &ptr) {
                                   return ptr == nullptr;
                                 }),
                  vecOfHits.end());
}

std::vector<std::unique_ptr<singleHits>> &Analysis::GetSingleHitsVec() {
  /*
    This returns a reference to vecOfHits in this class.
    Thus vecOfHits and the variable created by using this func are
    "NOT" independent
  */
  return vecOfHits;
}

// Non owning pointers to the hits of one channel (same order as vecOfHits)
std::vector<singleHits *> Analysis::GetSingleHitsVec(ushort channel) {
  std::vector<singleHits *> vecOfHitsChannel;
  vecOfHitsChannel.reserve(vecOfHits.size());

  for (const auto &hit : vecOfHits) {
    if (hit && hit->GetChNum() == channel) {
      vecOfHitsChannel.push_back(hit.get()); // Get the raw pointer
    }
  }
  return vecOfHitsChannel; // Return by value
}

// Moves the hit out of vecOfHits (the slot becomes nullptr)
std::unique_ptr<singleHits> Analysis::GetSingleHit(ULong64_t hitIndx) {
  /*Here the ownership of singleHit transferred*/
  if (hitIndx < vecOfHits.size()) {
    return std::move(vecOfHits[hitIndx]);
  } else {
    std::cout << "err: Analysis::GetSingleHit(ULong64_t hitIndx): hitIndx out "
                 "of range"
              << std::endl;
    return nullptr;
  }
}

// Sorts vecOfHits by a major key and (optionally) a minor key.
// Valid keys: "Energy", "Time", "Channel", "Board", "PSD", "EvalEnergy"
void Analysis::SortHits(const std::string &major, const std::string &minor) {
  // [OPT] The keys are translated to integer codes once. The old comparator
  // (kept below as comment) did up to 12 string comparisons for EVERY
  // comparison of the sort (~ N log N times).
  enum SortKey { kNone, kEnergy, kTime, kChannel, kBoard, kPSD, kEvalEnergy };
  auto toKey = [](const std::string &key) {
    if (key == "Energy")
      return kEnergy;
    if (key == "Time")
      return kTime;
    if (key == "Channel")
      return kChannel;
    if (key == "Board")
      return kBoard;
    if (key == "PSD")
      return kPSD;
#ifdef WAVES
    if (key == "EvalEnergy")
      return kEvalEnergy;
#endif
    return kNone;
  };
  const SortKey majorKey = toKey(major);
  const SortKey minorKey = toKey(minor);
  std::sort(vecOfHits.begin(), vecOfHits.end(),
            [majorKey, minorKey](const std::unique_ptr<singleHits> &a,
                                 const std::unique_ptr<singleHits> &b) {
              // Major sorting (only decides if the values differ)
              switch (majorKey) {
              case kEnergy:
                if (a->GetEnergy() != b->GetEnergy())
                  return a->GetEnergy() < b->GetEnergy();
                break;
              case kTime:
                if (a->GetTimestamp() != b->GetTimestamp())
                  return a->GetTimestamp() < b->GetTimestamp();
                break;
              case kChannel:
                if (a->GetChNum() != b->GetChNum())
                  return a->GetChNum() < b->GetChNum();
                break;
              case kBoard:
                if (a->GetBoard() != b->GetBoard())
                  return a->GetBoard() < b->GetBoard();
                break;
              case kPSD:
                if (a->GetPSD() != b->GetPSD())
                  return a->GetPSD() < b->GetPSD();
                break;
#ifdef WAVES
              case kEvalEnergy:
                if (a->GetEvalEnergy() != b->GetEvalEnergy())
                  return a->GetEvalEnergy() < b->GetEvalEnergy();
                break;
#endif
              default:
                break;
              }
              // Minor sorting if specified
              switch (minorKey) {
              case kEnergy:
                return a->GetEnergy() < b->GetEnergy();
              case kTime:
                return a->GetTimestamp() < b->GetTimestamp();
              case kChannel:
                return a->GetChNum() < b->GetChNum();
              case kBoard:
                return a->GetBoard() < b->GetBoard();
              case kPSD:
                return a->GetPSD() < b->GetPSD();
#ifdef WAVES
              case kEvalEnergy:
                // [FIX] the old code tested `major == "EvalEnergy"` here, so a
                // minor "EvalEnergy" key never had any effect
                return a->GetEvalEnergy() < b->GetEvalEnergy();
#endif
              default:
                break;
              }
              return false; // In case both major and minor criteria are equal
            });
  // Original implementation, kept for reference:
  // std::sort(vecOfHits.begin(), vecOfHits.end(),
  //           [major, minor](const std::unique_ptr<singleHits> &a,
  //                          const std::unique_ptr<singleHits> &b) {
  //             // Major sorting
  //             if (major == "Energy") {
  //               if (a->GetEnergy() != b->GetEnergy())
  //                 return a->GetEnergy() < b->GetEnergy();
  //             } else if (major == "Time") {
  //               if (a->GetTimestamp() != b->GetTimestamp())
  //                 return a->GetTimestamp() < b->GetTimestamp();
  //             } else if (major == "Channel") {
  //               if (a->GetChNum() != b->GetChNum())
  //                 return a->GetChNum() < b->GetChNum();
  //             } else if (major == "Board") {
  //               if (a->GetBoard() != b->GetBoard())
  //                 return a->GetBoard() < b->GetBoard();
  //             } else if (major == "PSD") {
  //               if (a->GetPSD() != b->GetPSD())
  //                 return a->GetPSD() < b->GetPSD();
  //             }
  // #ifdef WAVES
  //             else if (major == "EvalEnergy") {
  //               if (a->GetEvalEnergy() != b->GetEvalEnergy())
  //                 return a->GetEvalEnergy() < b->GetEvalEnergy();
  //             }
  // #endif
  //
  //             // Minor sorting if specified
  //             if (!minor.empty()) {
  //               if (minor == "Energy") {
  //                 return a->GetEnergy() < b->GetEnergy();
  //               } else if (minor == "Time") {
  //                 return a->GetTimestamp() < b->GetTimestamp();
  //               } else if (minor == "Channel") {
  //                 return a->GetChNum() < b->GetChNum();
  //               } else if (minor == "Board") {
  //                 return a->GetBoard() < b->GetBoard();
  //               } else if (minor == "PSD") {
  //                 if (a->GetPSD() != b->GetPSD())
  //                   return a->GetPSD() < b->GetPSD();
  //               }
  //
  // #ifdef WAVES
  //               else if (major == "EvalEnergy") {
  //                 if (a->GetEvalEnergy() != b->GetEvalEnergy())
  //                   return a->GetEvalEnergy() < b->GetEvalEnergy();
  //               }
  //
  // #endif
  //             }
  //             return false; // In case both major and minor criteria are equal
  //           });
}

void Analysis::CreatePairs() {
  /*
  ** Make pairs between any number of channels
  ** Steps:
  ** 1. Segregate the events in increasing order of channel + time
  ** 2. Save the start and stop points of every channel
  ** 3. Start with the event that is first in time.
  ** 4. Find the nearest event among all channels including self
  ** 5. Save into pair if events fall in different channels
  ** 6. Change the start event to the nearest event and redo from Step 3
  */
  int nentries = vecOfHits.size();
  SortHits("Channel", "Time");
  // locate and segregate the channels
  UShort_t numChannels = 0;
  UShort_t currChannel = -1;
  std::vector<UShort_t> channels; // stores the value of channel number
  std::vector<int> chStart; // stores the index of first entry from the channel
  for (int i = 0; i < nentries; i++) {
    if (vecOfHits[i]->GetChNum() != currChannel) {
      currChannel = vecOfHits[i]->GetChNum();
      numChannels += 1;
      channels.push_back(currChannel);
      chStart.push_back(i);
    }
  }
  // Print the results of segregation
  std::cout << "There are " << numChannels << " channels (";
  for (int iter = 0; iter < numChannels; iter++) {
    std::cout << channels[iter] << ", ";
  }
  std::cout << ") in the data." << std::endl;

  for (int iter = 0; iter < numChannels; iter++) {
    std::cout << "Channel " << channels[iter] << " starts at: " << chStart[iter]
              << std::endl;
  }

  bool singleChannel = false;
  if (numChannels == 1)
    singleChannel = true;

  digiAnalysis::Pair coincPair;

  if (singleChannel) {
    for (int iter = 0; iter < nentries - 1; iter++) {
      if (vecOfHits[iter + 1]->GetTimestamp() -
              vecOfHits[iter]->GetTimestamp() <
          PairCoincWindow * 1000) {
        // coincPair.ClearPair();
        // coincPair.SetPair(*vecOfHits[iter].get(), *vecOfHits[iter +
        // 1].get()); vecOfPairs.push_back(std::make_unique<Pair>(coincPair));
        // [OPT] build the pair directly: one deep copy of the two hits
        // (waveforms included) instead of two
        vecOfPairs.push_back(std::make_unique<Pair>(vecOfHits[iter].get(),
                                                    vecOfHits[iter + 1].get()));
      }
    }
  } else {
    int startIndex = -1;
    std::vector<int> currIndex(numChannels, 0);
    int startChannel = -1, stopChannel = -1;
    std::vector<ULong64_t> currTime;
    ULong64_t minTime = std::numeric_limits<ULong64_t>::max();

    // initialize with the smallest start time
    for (int iter = 0; iter < numChannels; iter++) {
      currIndex[iter] = currIndex[iter] + chStart[iter];
      currTime.push_back(vecOfHits[currIndex[iter]]->GetTimestamp());
      if (currTime[iter] < minTime) {
        minTime = vecOfHits[currIndex[iter]]->GetTimestamp();
        startIndex = currIndex[iter];
        startChannel = iter;
      }
    }
    ULong64_t startTime = vecOfHits[startIndex]->GetTimestamp();
    currIndex[startChannel] += 1;
    currTime[startChannel] = vecOfHits[currIndex[startChannel]]->GetTimestamp();

    // now iterativley find the closest event
    bool isEnd = false;
    ULong64_t chTime = 0;
    std::vector<bool> isChEnd(numChannels, false);
    std::vector<ULong64_t> chDelT(numChannels, 0);

    while (!isEnd) {
      chDelT.clear();
      // evaluate the time difference between current event and the next event
      // in each channel
      for (int iterCh = 0; iterCh < numChannels; iterCh++) {
        !isChEnd[iterCh]
            ? chDelT.push_back(currTime[iterCh] - startTime)
            : chDelT.push_back(std::numeric_limits<ULong64_t>::max());
      }
      // find the nearest event
      auto it = std::min_element(chDelT.begin(), chDelT.end());
      minTime = *it;
      stopChannel = std::distance(chDelT.begin(), it);

      // create pair if within the timeframe
      if ((minTime < PairCoincWindow * 1000) and
          (startChannel != stopChannel)) {
        // coincPair.ClearPair();
        // coincPair.SetPair(*vecOfHits[startIndex].get(),
        //                   *vecOfHits[currIndex[stopChannel]].get());
        // vecOfPairs.push_back(std::make_unique<Pair>(coincPair));
        // [OPT] one deep copy instead of two (see above)
        vecOfPairs.push_back(std::make_unique<Pair>(
            vecOfHits[startIndex].get(), vecOfHits[currIndex[stopChannel]].get()));
      }

      // update the entries for next run
      startChannel = stopChannel;
      startIndex = currIndex[stopChannel];
      stopChannel = -1;
      currIndex[startChannel] += 1;
      currIndex[startChannel] < nentries
          ? currTime[startChannel] =
                vecOfHits[currIndex[startChannel]]->GetTimestamp()
          : currTime[startChannel] = std::numeric_limits<ULong64_t>::max();
      startTime = vecOfHits[startIndex]->GetTimestamp();

      // check if channel has finished
      bool endcheck = true;
      for (int iterCh = 0; iterCh < numChannels; iterCh++) {
        if ((iterCh + 1 < numChannels &&
             currIndex[iterCh] == chStart[iterCh + 1]) ||
            currIndex[iterCh] == nentries) {
          isChEnd[iterCh] = true;
        }
        endcheck = endcheck && isChEnd[iterCh];
      }
      isEnd = endcheck;
    }
  }
}

// Replaces vecOfHits by the hits contained in the pairs (first hit in time,
// then second hit in time, for every pair)
void Analysis::FlattenPairs() {
  if (!vecOfHits.empty()) {
    vecOfHits.clear();
    vecOfHits.shrink_to_fit();
  }
  vecOfHits.reserve(2 * vecOfPairs.size()); // [OPT] single allocation
  for (int iter = 0; iter < vecOfPairs.size(); iter++) {
    vecOfHits.push_back(
        std::make_unique<singleHits>(*vecOfPairs[iter]->GetHitPtr(-1)));
    vecOfHits.push_back(
        std::make_unique<singleHits>(*vecOfPairs[iter]->GetHitPtr(-2)));
  }
}

void Analysis::CreatePairs(UShort_t Ch1, UShort_t Ch2) {

  /*
  Make Pairs of singleHits from Ch1 and Ch2 within PairCoincWindow
  iterate over hits in Ch1 and for each hit find the closest hit in Ch2
  */
  if (Ch1 == Ch2) {
    std::cerr << "Error in Analysis::CreatePairs: Ch1 and Ch2 cannot be same"
              << std::endl;
    return;
  }

  std::vector<singleHits *> hitsVectorCh0 = GetSingleHitsVec(Ch1);
  std::vector<singleHits *> hitsVectorCh1 = GetSingleHitsVec(Ch2);

  if (hitsVectorCh0.empty() || hitsVectorCh1.empty()) {
    std::cerr << "Error in Analysis::CreatePairs: One or both channels have "
                 "no hits"
              << std::endl;
    return;
  } else {
    std::cout << "got the vector of channel " << Ch1
              << " from an: " << hitsVectorCh0.size() << std::endl;
    std::cout << "got the vector of channel " << Ch2
              << " from an: " << hitsVectorCh1.size() << std::endl;
  }

  Long64_t i = 0, j = 0;
  Long64_t Ch0Time = hitsVectorCh0[0]->GetTimestamp();
  Long64_t Ch1Time = hitsVectorCh1[0]->GetTimestamp();
  Long64_t TDiffCurr = Ch0Time - Ch1Time;
  Long64_t TDiffMin = 0;
  Pair currPair;

  while (i < hitsVectorCh0.size()) {
    Ch0Time = hitsVectorCh0[i]->GetTimestamp();
    TDiffMin = 100000000000000;
    while (j < hitsVectorCh1.size()) {
      Ch1Time = hitsVectorCh1[j]->GetTimestamp();
      TDiffCurr = Ch1Time - Ch0Time;
      if (fabs(TDiffCurr) < fabs(TDiffMin)) {
        TDiffMin = TDiffCurr;
        j = j + 1;
      } else {
        if (fabs(TDiffMin / 1000) <
            PairCoincWindow) // since the TimeStamp is in ps
        {
          // currPair.ClearPair();
          // currPair.SetPair(*hitsVectorCh0[i], *hitsVectorCh1[j - 1]);
          // vecOfPairs.push_back(std::make_unique<Pair>(currPair));
          // [OPT] one deep copy of the hits instead of two
          vecOfPairs.push_back(
              std::make_unique<Pair>(hitsVectorCh0[i], hitsVectorCh1[j - 1]));
        }
        i = i + 1;
        j = (j >= 2) ? j - 2 : j;
        break;
      }
    }
    if (i >= hitsVectorCh0.size() - 1 or j >= hitsVectorCh1.size() - 1) {
      break;
    }
  }
}

void Analysis::CreatePairs(UShort_t Ch1, UShort_t Ch2, UShort_t CoincWindow) {

  /*
  Make Pairs of singleHits from Ch1 and Ch2 within PairCoincWindow
  iterate over hits in Ch1 and for each hit find the closest hit in Ch2
  */
  if (Ch1 == Ch2) {
    std::cerr << "Error in Analysis::CreatePairs: Ch1 and Ch2 cannot be same"
              << std::endl;
    return;
  }

  std::vector<singleHits *> hitsVectorCh0 = GetSingleHitsVec(Ch1);
  std::vector<singleHits *> hitsVectorCh1 = GetSingleHitsVec(Ch2);

  if (hitsVectorCh0.empty() || hitsVectorCh1.empty()) {
    std::cerr << "Error in Analysis::CreatePairs: One or both channels have "
                 "no hits"
              << std::endl;
    return;
  } else {
    std::cout << "got the vector of channel " << Ch1
              << " from an: " << hitsVectorCh0.size() << std::endl;
    std::cout << "got the vector of channel " << Ch2
              << " from an: " << hitsVectorCh1.size() << std::endl;
  }

  Long64_t i = 0, j = 0;
  Long64_t Ch0Time = hitsVectorCh0[0]->GetTimestamp();
  Long64_t Ch1Time = hitsVectorCh1[0]->GetTimestamp();
  Long64_t TDiffCurr = Ch0Time - Ch1Time;
  Long64_t TDiffMin = 0;
  Pair currPair;

  while (i < hitsVectorCh0.size()) {
    Ch0Time = hitsVectorCh0[i]->GetTimestamp();
    TDiffMin = 100000000000000;
    while (j < hitsVectorCh1.size()) {
      Ch1Time = hitsVectorCh1[j]->GetTimestamp();
      TDiffCurr = Ch1Time - Ch0Time;
      if (fabs(TDiffCurr) < fabs(TDiffMin)) {
        TDiffMin = TDiffCurr;
        j = j + 1;
      } else {
        if (fabs(TDiffMin / 1000) < CoincWindow) // since the TimeStamp is in ps
        {
          // currPair.ClearPair();
          // currPair.SetPair(*hitsVectorCh0[i], *hitsVectorCh1[j - 1]);
          // vecOfPairs.push_back(std::make_unique<Pair>(currPair));
          // [OPT] one deep copy of the hits instead of two
          vecOfPairs.push_back(
              std::make_unique<Pair>(hitsVectorCh0[i], hitsVectorCh1[j - 1]));
        }
        i = i + 1;
        j = (j >= 2) ? j - 2 : j;
        break;
      }
    }
    if (i >= hitsVectorCh0.size() - 1 or j >= hitsVectorCh1.size() - 1) {
      break;
    }
  }
}

std::vector<std::unique_ptr<Pair>> &Analysis::GetPairsVec() {
  return vecOfPairs;
}

/*
TTree *Analysis::GetTreeFromFile(const std::string &filename) {
  TFile *fp = new TFile(filename.c_str(), "READ");
  if (!fp || fp->IsZombie()) {
    std::cerr << "Error opening file: " << filename << std::endl;
    return nullptr;
  }

  TTree *tree = nullptr;
  // Loop over all objects in the file
  TIter next(fp->GetListOfKeys());
  TKey *key;

  // Find the first object that is a TTree
  while ((key = (TKey *)next())) {
    TObject *obj = key->ReadObj();
    if (obj->IsA()->InheritsFrom(TTree::Class())) {
      tree = (TTree *)obj;
      std::cout << "Found tree: " << obj->GetName() << std::endl;
      break; // Exit after finding the first tree
    }
  }

  // If no tree was found
  if (!tree) {
    std::cerr << "No TTree found in the file: " << filename << std::endl;
  }

  return tree;
}*/

Analysis::~Analysis() = default;
} // namespace digiAnalysis