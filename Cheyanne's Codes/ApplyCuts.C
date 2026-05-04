//  applies the three analysis cuts, use the output file from FlattenJagged.C as argument

void ApplyCuts(const char* filename,
               double side_cm = 1.0,
               double max_eV = 100.0) {

  TFile *f = TFile::Open(filename);
  if (!f || f->IsZombie()) {
    std::cerr << "Error: cannot open file\n";
    return;
  }

  TTree *t = (TTree*)f->Get("hits_tree");
  if (!t) {
    std::cerr << "Error: cannot find hits_tree\n";
    return;
  }

  Long64_t EventNum;
  Int_t DetNum;
  Double_t X1, Y1, Edep;

  t->SetBranchAddress("EventNum", &EventNum);
  t->SetBranchAddress("DetNum", &DetNum);
  t->SetBranchAddress("X1", &X1);
  t->SetBranchAddress("Y1", &Y1);
  t->SetBranchAddress("Edep", &Edep);

  Long64_t nEntries = t->GetEntries();

  // group hits by event
  std::map<Long64_t, std::vector<std::tuple<int,double,double,double>>> events;

  for (Long64_t i = 0; i < nEntries; i++) {
    t->GetEntry(i);
    events[EventNum].push_back({DetNum, X1, Y1, Edep});
  }

  double side_m = side_cm / 100.0;

  TH1D *h_single = new TH1D("h_single",
      "Single wafer;Energy (eV);Events",
      200, 0, 200000);

  TH1D *h_grid = new TH1D("h_grid",
      "Single wafer + grid;Energy (eV);Events",
      200, 0, 200000);

  TH1D *h_energy = new TH1D("h_energy",
      "Energy cut;Energy (eV);Events",
      200, 0, 200000);

  TH1D *h_energy_zoom = new TH1D("h_energy_zoom",
      "Energy cut (zoom);Energy (eV);Events",
      200, 0, max_eV);

  h_single->SetDirectory(0);
  h_grid->SetDirectory(0);
  h_energy->SetDirectory(0);
  h_energy_zoom->SetDirectory(0);

  Long64_t count_single = 0;
  Long64_t count_grid = 0;
  Long64_t count_energy = 0;

  Long64_t hit_events = events.size();
  Long64_t mc_events = 1000000;

  // event loop
  for (auto &kv : events) {

    auto &hits = kv.second;

    std::set<int> wafers;
    std::set<int> cell_x;
    std::set<int> cell_y;

    double totalE = 0;

    for (auto &h : hits) {

      int det;
      double x, y, e;
      std::tie(det, x, y, e) = h;

      wafers.insert(det);

      cell_x.insert((int)std::floor(x / side_m));
      cell_y.insert((int)std::floor(y / side_m));

      totalE += e;
    }

    // cut 1: single wafer cut
    if (wafers.size() != 1) continue;
    count_single++;
    h_single->Fill(totalE);

    // cut 2: grid cut
    if (!(cell_x.size() == 1 && cell_y.size() == 1)) continue;
    count_grid++;
    h_grid->Fill(totalE);

    // cut 3: energy cut
    if (totalE >= max_eV) continue;
    count_energy++;

    h_energy->Fill(totalE);
    h_energy_zoom->Fill(totalE);
  }

  // survival table
  std::cout << "\n================ EVENT SURVIVAL ================\n";
  std::cout << "Stage               Events         Kept (%)\n";
  std::cout << "--------------------------------------------------\n";

  std::cout << "MC generated        " << mc_events
          << "        100.0\n";

  std::cout << "Produced hits       " << hit_events
          << "         " << 100.0 * hit_events / mc_events << "\n";

  std::cout << "Single wafer        " << count_single
            << "         " << 100.0 * count_single / hit_events << "\n";

  std::cout << "Grid cut            " << count_grid
            << "         " << 100.0 * count_grid / hit_events << "\n";

  std::cout << "Energy cut          " << count_energy
            << "            " << 100.0 * count_energy / hit_events << "\n";

  // canvas 1: single wafer cut
  TCanvas *c1 = new TCanvas("c1","Single Wafer",800,600);
  h_single->SetFillColor(kGray + 1);
  h_single->Draw("BAR");
  c1->Update();
  c1->Modified();
  c1->SaveAs("single_wafer.png");

  // canvas 2: wafer + grid cuts
  TCanvas *c2 = new TCanvas("c2","Grid Cut",800,600);
  h_grid->SetFillColor(kBlue - 9);
  h_grid->Draw("BAR");
  c2->Update();
  c2->Modified();
  c2->SaveAs("grid.png");

  // canvas 3: all three cuts zoomed in to ROI
  TCanvas *c3 = new TCanvas("c3","All 3 Cuts (in ROI)",800,600);
  h_energy_zoom->SetFillColor(kRed - 9);
  h_energy_zoom->Draw("BAR");
  c3->Update();
  c3->Modified();
  c3->SaveAs("energy_ROI.png");

  // canvas 4: overlay
  TCanvas *c4 = new TCanvas("c4","Cut Comparison",800,600);

  h_single->SetTitle("");
  h_grid->SetTitle("");
  h_energy->SetTitle("");

  h_single->SetFillColorAlpha(kBlack, 0.25);
  h_grid->SetFillColorAlpha(kBlue, 0.25);
  h_energy->SetFillColorAlpha(kRed, 0.25);

  h_single->SetLineColor(kBlack);
  h_grid->SetLineColor(kBlue);
  h_energy->SetLineColor(kRed);

  h_single->Draw("HIST");
  h_grid->Draw("HIST SAME");
  h_energy->Draw("HIST SAME");

  TLegend *leg = new TLegend(0.55,0.15,0.85,0.35);
  leg->AddEntry(h_single, Form("Single wafer (%lld)", count_single), "f");
  leg->AddEntry(h_grid,   Form("Grid cut (%lld)", count_grid), "f");
  leg->AddEntry(h_energy, Form("Energy cut (%lld)", count_energy), "f");
  leg->Draw();

  c4->Update();
  c4->Modified();
  c4->SaveAs("overlay.png");

  // save output
  TFile *fout = TFile::Open("applied_cuts.root","RECREATE");

  h_single->Write();
  h_grid->Write();
  h_energy->Write();
  h_energy_zoom->Write();

  fout->Close();
  gSystem->ProcessEvents();
  f->Close();
}