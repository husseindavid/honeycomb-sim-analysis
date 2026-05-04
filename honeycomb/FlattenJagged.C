void FlattenJagged(const char* filename) {

    // flattens jagged arrays from CombineTrees, enter merged output root file as argument when calling the macro

  const char* output_file = "flattened.root";

  TFile *f = TFile::Open(filename);
  if (!f || f->IsZombie()) {
    std::cerr << "Error: Cannot open input file" << std::endl;
    return;
  }

  TTree *t = (TTree*)f->Get("mcmerged");
  if (!t) {
    std::cerr << "Error: Cannot find mcmerged tree" << std::endl;
    f->Close();
    return;
  }

  Double_t event_num;
  Int_t nhits;

  const int MAXHITS = 10000;

  Double_t detNum[MAXHITS];
  Double_t x1[MAXHITS];
  Double_t y1[MAXHITS];
  Double_t edep[MAXHITS];

  t->SetBranchAddress("EventNum", &event_num);
  t->SetBranchAddress("allzips.nhits", &nhits);
  t->SetBranchAddress("allzips.DetNum", detNum);
  t->SetBranchAddress("allzips.X1", x1);
  t->SetBranchAddress("allzips.Y1", y1);
  t->SetBranchAddress("allzips.Edep", edep);

  Long64_t n_events = t->GetEntries();
  std::cout << "Processing " << n_events << " events" << std::endl;

  // debugging by listing first 10 events

  for (int ev = 0; ev < 10 && ev < n_events; ev++) {
  t->GetEntry(ev);

  std::cout << "Event " << ev
            << ": EventNum=" << event_num
            << ", nhits=" << nhits << std::endl;

  if (nhits > 0) {

    if (nhits > MAXHITS) {
      std::cout << "  WARNING: nhits exceeds MAXHITS, skipping print" << std::endl;
      continue;
    }

    for (int j = 0; j < nhits; j++) {
      std::cout << "  Hit " << j
                << ": DetNum=" << (Int_t)detNum[j]
                << ", X1=" << x1[j]
                << ", Y1=" << y1[j]
                << ", Edep=" << edep[j]
                << std::endl;
    }
  }
}


  TFile *fout = TFile::Open(output_file, "RECREATE");

  TTree *event_tree = new TTree("event_tree", "Event-level data");
  Long64_t evt_num_out;
  event_tree->Branch("EventNum", &evt_num_out);

  TTree *hits_tree = new TTree("hits_tree", "Hit-level data");

  Long64_t hit_event_num;
  Int_t hit_det_num;
  Double_t hit_x1, hit_y1, hit_edep;

  hits_tree->Branch("EventNum", &hit_event_num);
  hits_tree->Branch("DetNum", &hit_det_num);
  hits_tree->Branch("X1", &hit_x1);
  hits_tree->Branch("Y1", &hit_y1);
  hits_tree->Branch("Edep", &hit_edep);

  Long64_t total_hits = 0;
  Long64_t progress = std::max(10000LL, n_events / 100);

  for (Long64_t i = 0; i < n_events; i++) {
    t->GetEntry(i);

    if (i % progress == 0 && i > 0) {
      double percent = 100.0 * i / n_events;
      std::cout << "Processing event " << i << " / " << n_events
                << " (" << percent << "%) - hits so far: "
                << total_hits << "\r" << std::flush;
    }

    // event-level info
    evt_num_out = (Long64_t)event_num;
    event_tree->Fill();

    if (nhits <= 0) continue;

    if (nhits > MAXHITS) {
      std::cerr << "WARNING: nhits (" << nhits
                << ") exceeds MAXHITS (" << MAXHITS << ") at event "
                << i << std::endl;
      continue;
    }

    // hits
    for (int j = 0; j < nhits; j++) {
      hit_event_num = (Long64_t)event_num;
      hit_det_num   = (Int_t)detNum[j];
      hit_x1        = x1[j];
      hit_y1        = y1[j];
      hit_edep      = edep[j];

      hits_tree->Fill();
      total_hits++;
    }
  }

  std::cout << "\n\nFlattening complete!" << std::endl;
  std::cout << "Events written: " << n_events << std::endl;
  std::cout << "Total hits written: " << total_hits << std::endl;

  if (n_events > 0) {
    std::cout << "Average hits/event: "
              << (double)total_hits / n_events << std::endl;
  }

  fout->Write();
  fout->Close();
  f->Close();

  std::cout << "\nOutput written to: " << output_file << std::endl;
  std::cout << " - event_tree: " << n_events << " entries" << std::endl;
  std::cout << " - hits_tree: " << total_hits << " entries" << std::endl;
}