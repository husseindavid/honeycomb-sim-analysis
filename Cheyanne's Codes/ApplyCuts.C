//  applies the three analysis cuts, use the output file from FlattenJagged.C as argument - note the two hardcoded values below that need to be appropriately filled out

#include <set>
#include <vector>
#include <cmath>
#include <tuple>
#include <iostream>

#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TSystem.h"

void ApplyCuts(const char* filename,
               double side_cm = 1.0,
               double max_eV = 100.0) {

  std::cout << "Opening " << filename << "\n";
  TFile *f = TFile::Open(filename);
  if (!f || f->IsZombie()) return;

  TTree *hits = (TTree*)f->Get("hits_tree");
  if (!hits) return;

  Long64_t EventNum;
  Int_t DetNum;
  Double_t X1, Y1, Edep;

  hits->SetBranchAddress("EventNum", &EventNum);
  hits->SetBranchAddress("DetNum", &DetNum);
  hits->SetBranchAddress("X1", &X1);
  hits->SetBranchAddress("Y1", &Y1);
  hits->SetBranchAddress("Edep", &Edep);

  Long64_t nEntries = hits->GetEntries();

  TH1D *h_single = new TH1D("h_single","Single wafer;Energy (eV);Events",200,0,200000);
  TH1D *h_grid   = new TH1D("h_grid","Grid cut;Energy (eV);Events",200,0,200000);
  TH1D *h_energy = new TH1D("h_energy","Energy cut;Energy (eV);Events",200,0,200000);
  TH1D *h_energy_zoom = new TH1D("h_energy_zoom","Energy cut zoom;Energy (eV);Events",200,0,max_eV);

  std::set<Long64_t> survived;

  Long64_t count_single = 0;
  Long64_t count_grid = 0;
  Long64_t count_energy = 0;

  Long64_t mc_events = 100000000; //hardcoded
  Long64_t flux = 60877225; //hardcoded
  Long64_t hit_events = nEntries;

  std::set<int> wafers, cx, cy;
  double totalE = 0;
  Long64_t currentEv = -1;

  //replaced map to avoid memory blow up
  auto process_event = [&](Long64_t ev) {

    if (ev < 0) return;

    if (wafers.size() == 1) {
      count_single++;
      h_single->Fill(totalE);

      if (cx.size() == 1 && cy.size() == 1) {
        count_grid++;
        h_grid->Fill(totalE);

        if (totalE < max_eV) {
          count_energy++;
          h_energy->Fill(totalE);
          h_energy_zoom->Fill(totalE);
          survived.insert(ev);
        }
      }
    }

    wafers.clear();
    cx.clear();
    cy.clear();
    totalE = 0;
  };

  std::cout << "Processing hits...\n";

  for (Long64_t i = 0; i < nEntries; i++) {
    hits->GetEntry(i);

    if (EventNum != currentEv && currentEv >= 0) {
      process_event(currentEv);
    }

    currentEv = EventNum;

    wafers.insert(DetNum);
    cx.insert((int)std::floor(X1 / (side_cm/100.0)));
    cy.insert((int)std::floor(Y1 / (side_cm/100.0)));
    totalE += Edep;
  }

  process_event(currentEv);

  std::cout << "\n=========================== EVENT SURVIVAL ==================================\n";
  std::cout << "Stage               Events        % MC         % Flux\n";
  std::cout << "-------------------------------------------------------------------------------\n";

  std::cout << "MC generated        " << mc_events << "        100        N/A\n";
  std::cout << "Flux through cuBox  " << flux
            << "        " << 100.0 * flux / mc_events
            << "        100\n";
  std::cout << "Produced hits       " << hit_events
            << "        " << 100.0 * hit_events / mc_events
            << "        " << 100.0 * hit_events / flux << "\n";
  std::cout << "Single wafer        " << count_single
            << "        " << 100.0 * count_single / mc_events
            << "        " << 100.0 * count_single / flux << "\n";
  std::cout << "Grid cut            " << count_grid
            << "        " << 100.0 * count_grid / mc_events
            << "        " << 100.0 * count_grid / flux << "\n";
  std::cout << "Energy cut          " << count_energy
            << "        " << 100.0 * count_energy / mc_events
            << "        " << 100.0 * count_energy / flux << "\n";

  TCanvas *c1 = new TCanvas("c1","Single",800,600);
  h_single->SetFillColor(kGray+1);
  h_single->Draw("BAR");

  c1->Update();
  c1->Modified();
  c1->SaveAs("single.png");

  TCanvas *c2 = new TCanvas("c2","Grid",800,600);
  h_grid->SetFillColor(kBlue-9);
  h_grid->Draw("BAR");

  c2->Update();
  c2->Modified();
  c2->SaveAs("grid.png");

  TCanvas *c3 = new TCanvas("c3","Energy",800,600);
  h_energy_zoom->SetFillColor(kRed-9);
  h_energy_zoom->Draw("BAR");

  c3->Update();
  c3->Modified();
  c3->SaveAs("energy.png");

  TCanvas *c4 = new TCanvas("c4","Overlay",800,600);

  h_single->SetTitle("");
  h_grid->SetTitle("");
  h_energy->SetTitle("");
  
  h_single->SetFillColorAlpha(kBlack,0.25);
  h_grid->SetFillColorAlpha(kBlue,0.25);
  h_energy->SetFillColorAlpha(kRed,0.25);

  h_single->Draw("HIST");
  h_grid->Draw("HIST SAME");
  h_energy->Draw("HIST SAME");

  TLegend *leg = new TLegend(0.55,0.15,0.85,0.35);
  leg->AddEntry(h_single, Form("Single wafer (%lld)", count_single), "f");
  leg->AddEntry(h_grid,   Form("Grid (%lld)", count_grid), "f");
  leg->AddEntry(h_energy, Form("Energy (%lld)", count_energy), "f");
  leg->Draw();

  c4->Update();
  c4->Modified();
  c4->SaveAs("overlay.png");

  TH1D *h_neutronE = new TH1D("h_neutronE",
      "Initial neutron energy (surviving events);Neutron KE (eV);Counts",
      200, 0, 1e7);

  TTree *etree = (TTree*)f->Get("event_tree");

  Long64_t EvNum;
  Double_t primE;
  Int_t primType;

  etree->SetBranchAddress("EventNum", &EvNum);
  etree->SetBranchAddress("PrimaryE", &primE);
  etree->SetBranchAddress("PrimaryType", &primType);

  for (Long64_t i = 0; i < etree->GetEntries(); i++) {
    etree->GetEntry(i);

    if (survived.find(EvNum) == survived.end()) continue;
    if (primType != 2112) continue;

    h_neutronE->Fill(primE);
  }

  TCanvas *c5 = new TCanvas("c5","Initial Neutron Energy",800,600);

  h_neutronE->SetLineColor(kMagenta+2);
  h_neutronE->SetFillColorAlpha(kMagenta,0.3);
  h_neutronE->Draw("HIST");

  c5->Update();
  c5->Modified();
  c5->SaveAs("neutron_energy_surviving.png");

  TFile *fcuts = TFile::Open("cuts.root","RECREATE");

  h_single->Write();
  h_grid->Write();
  h_energy->Write();
  h_energy_zoom->Write();

  h_single->SetDirectory(0);
  h_grid->SetDirectory(0);
  h_energy->SetDirectory(0);
  h_energy_zoom->SetDirectory(0);
  
  c1->Write();
  c2->Write();
  c3->Write();
  c4->Write();

  fcuts->Close();

  TFile *fout = TFile::Open("surviving_events.root","RECREATE");

  h_neutronE->Write();
  h_neutronE->SetDirectory(0);
  c5->Write();

  fout->Close();

  std::cout << "\n================ UNDERFLOW / OVERFLOW ==================\n";

  auto printStats = [](TH1D* h, const char* name) {
    std::cout << name << ":\n";
    std::cout << "  Underflow = " << h->GetBinContent(0) << "\n";
    std::cout << "  Overflow  = " << h->GetBinContent(h->GetNbinsX()+1) << "\n";
    std::cout << "  Integral   = " << h->Integral() << "\n\n";
  };

  printStats(h_single,       "Single wafer");
  printStats(h_grid,         "Grid cut");
  printStats(h_energy,       "Energy cut");
  printStats(h_energy_zoom,  "Energy zoom");
  printStats(h_neutronE,     "Neutron energy (survivors)");

  std::cout << "\nSaved surviving_events.root with "
            << survived.size() << " events\n";
  
  gSystem->ProcessEvents();
  f->Close();
}
