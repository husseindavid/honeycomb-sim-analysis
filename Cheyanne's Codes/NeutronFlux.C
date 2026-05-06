//analyzes flux counter, use before CombineTrees, use output root file from simulation macro as argument

#include <iostream>
#include <string>
#include <map>
#include <set>
#include "TFile.h"
#include "TTree.h"


//open root file
void NeutronFlux(const char* filename, double neutronsSent = 50) {
    TFile* file = TFile::Open(filename);
    if (!file || file->IsZombie()) {
        std::cout << "Error: Cannot open file " << filename << std::endl;
        return;
    }
    //get flux counter info
    TTree* flux = (TTree*)file->Get("G4SimDir/mcFluxCounter");
    if (!flux) {
        std::cout << "Error: mcFluxCounter tree not found!" << std::endl;
        return;
    }
    //get branches
    char VolName[1000];
    Double_t VolCopyNo;
    char PName[1000];
    Double_t EventNum;
    Double_t InOut;

    flux->SetBranchAddress("VolName", VolName);
    flux->SetBranchAddress("VolCopyNo", &VolCopyNo);
    flux->SetBranchAddress("PName", PName);
    flux->SetBranchAddress("EventNum", &EventNum);
    flux->SetBranchAddress("InOut", &InOut);

    Long64_t nEntries = flux->GetEntries();
    //get unique events for neutrons through cuBox and Zips
    std::set<Double_t> cuBoxEvents;
    std::map<int, std::set<Double_t>> zipEvents;

    for (Long64_t i = 0; i < nEntries; i++) {
        flux->GetEntry(i);

        if (strcmp(PName, "neutron") != 0) continue; // only neutrons
        if (InOut != 1.0 && InOut != 3.0) continue;  // only entering

        std::string vName(VolName);

        if (vName == "cuBox") {
            cuBoxEvents.insert(EventNum);
        } else if (vName == "Zip") {
            zipEvents[VolCopyNo].insert(EventNum);
        }
    }
    // print results with percentages
    std::cout << "------------------------------------------" << std::endl;
    std::cout << "Total neutrons sent: " << neutronsSent << std::endl;

    std::cout << "cuBox: " << cuBoxEvents.size()
              << " (" << 100.0 * cuBoxEvents.size() / neutronsSent << "%)"
              << std::endl;

    for (int i = 1; i <= 14; i++) {
        int count = zipEvents[i].size();
        std::cout << "Zip copy " << i << ": " << count
                  << " (" << 100.0 * count / neutronsSent << "%)" << std::endl;
    }

    std::cout << "------------------------------------------" << std::endl;
    file->Close();
}