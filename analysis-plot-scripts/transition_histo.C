// a


void transition_histo() {
    TTree *E1_d10 = _file0->Get("E1_d10");
    TH1D *h1 = new TH1D("h_E1_pi", "E1 pi; log10(Einstein A coefficient / 1 Hz); Count", 100, -50, 0);
    //TAxis *xaxis = h->GetXaxis();
    //TAxis *yaxis = h->GetYaxis();

    TCanvas c;
    E1_d10->Draw("log10(A)>>h_E1_pi");

    h1->Draw();
}
