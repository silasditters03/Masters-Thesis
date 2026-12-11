#include <TDirectory.h>
#include <TFile.h>
#include <TKey.h>
#include <TTree.h>
#include <iostream>

void checkDstarTraining(const char* path = "work-dstar-training-test/AO2D.root")
{
  TFile file(path, "READ");
  if (file.IsZombie()) {
    std::cerr << "Cannot open " << path << '\n';
    return;
  }

  Long64_t total = 0;
  Long64_t matched = 0;
  Long64_t unmatched = 0;
  Long64_t other = 0;
  Long64_t matchedNearPeak = 0;
  int tables = 0;

  TIter nextDirectory(file.GetListOfKeys());
  while (auto* dirKey = static_cast<TKey*>(nextDirectory())) {
    auto* directory = file.GetDirectory(dirKey->GetName());
    if (!directory) {
      continue;
    }

    TIter nextTable(directory->GetListOfKeys());
    while (auto* tableKey = static_cast<TKey*>(nextTable())) {
      TTree* tree = nullptr;
      directory->GetObject(tableKey->GetName(), tree);
      if (!tree || !tree->GetBranch("fFlagMcMatchRec") ||
          !tree->GetBranch("fPtSoftPi") || !tree->GetBranch("fMD0") ||
          !tree->GetBranch("fM")) {
        continue;
      }

      ++tables;
      total += tree->GetEntries();
      matched += tree->GetEntries("abs(fFlagMcMatchRec)==1");
      unmatched += tree->GetEntries("fFlagMcMatchRec==0");
      other += tree->GetEntries("abs(fFlagMcMatchRec)>1");
      matchedNearPeak += tree->GetEntries(
        "abs(fFlagMcMatchRec)==1 && (fM-fMD0)>0.143 && (fM-fMD0)<0.148");
    }
  }

  std::cout << "Candidate tables found: " << tables << '\n'
            << "Total rows: " << total << '\n'
            << "Matched D*: " << matched << '\n'
            << "Unmatched: " << unmatched << '\n'
            << "Other MC match categories: " << other << '\n'
            << "Matched D* in 143-148 MeV/c^2 deltaM: "
            << matchedNearPeak << " / " << matched << '\n';
}