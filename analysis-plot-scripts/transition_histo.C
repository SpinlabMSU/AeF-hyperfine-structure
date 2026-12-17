// a

TCanvas *c;
TTree *E1_d10;
TH1D *h1;

char which = 'B';

enum transition_type {
    INVALID,
    ELECTRIC,
    MAGNETIC,
    E=ELECTRIC,
    M=MAGNETIC
};

const char *toString(transition_type typ) {
    if (typ == E) {
        return "E";
    } else if (typ == M) {
        return "M";
    } else {
        return "INVALID";
    }
}

struct transition_multipole {
    transition_type typ;
    int order;
};

TString toString(transition_multipole tm) {
    return TString::Format("%s%d", toString(tm.typ), tm.order);
}

TString toTreeName(transition_multipole tm, int dm) {
    char a[] = "t01";
    char c = a[dm + 1];
    return TString::Format("%s_d%d%c", toString(tm).Data(), tm.order, c);
}

const char *tsn_dm(int dm, bool greek=true) {
    if (greek) {
        if (dm == 0) {
            return "#pi";
        } else if (dm == -1) {
            return "#sigma^-";
        } else if (dm == +1) {
            return "#sigma^+";
        }
    } else {
        if (dm == 0) {
            return "pi";
        } else if (dm == -1) {
            return "sigma-";
        } else if (dm == +1) {
            return "sigma+";
        }
    }
    return "INVALID";
}

TString toString(transition_multipole tm, int dm, bool greek=true) {
    return TString::Format("%s %s", toString(tm).Data(), tsn_dm(dm, greek));
}

void make_histo(transition_multipole tm, int dm) {
    TString sTreeName = toTreeName(tm, dm);
    TString sPlotTitle = toString(tm, dm) + " Einstein B Coefficient Density";
    TString sFileName = "plots/" + toString(tm, dm, false) + ".png";
    TString sHistoName = "h_" + sTreeName;
    std::cout << "Transition Histogram maker, will use tree " << sTreeName.Data() << std::endl;
    std::cout << "Plot title will be " << sPlotTitle.Data() << std::endl;
    std::cout << "Histo name will be " << sHistoName.Data() << std::endl;

    E1_d10 = (TTree *)_file0->Get(sTreeName.Data());// "E1_d10");
    int xmin = -50;//-50;
    int xmax = 0;
    int nBins = 100;
    double x_line = -9999;

    if (which == 'A') {
        xmin = -50;
        xmax = 0;
        nBins = 100;
        x_line = -20;
    } else if (which == 'B') {
        xmin = -50;
        xmax = 30;
        nBins = 160;
        x_line = 5;
    }

    const char *title = sPlotTitle.Data();//"E1 pi Transition rates";
    const char *title_Yaxis = "Count";
    const char *title_Xaxis = "$$\\log10\\left(\\text{Einstein B coefficient} / 1 \\frac{\\mathrm{Hz}}{\\mathrm{J/m^3}}\\right)$$";
    const char *histo_name  = sHistoName.Data();

    TString s = TString::Format("%s;%s;%s", title, title_Xaxis, title_Yaxis);
    h1 = new TH1D(histo_name, s, nBins, xmin, xmax);
    h1->SetLineColor(kBlue);
    h1->SetFillColor(kBlue);
    //TAxis *xaxis = h->GetXaxis();
    //TAxis *yaxis = h->GetYaxis();

    c = new TCanvas();
    TString str = TString::Format("log10(%c)>>%s", which, histo_name);
    E1_d10->Draw(str.Data(), "dE>1");

    h1->Draw("C");

    TLine *l = new TLine(x_line, 0, x_line, h1->GetMaximum());
    l->SetLineColor(kRed);
    l->Draw();

    c->SaveAs(sFileName.Data());
    h1->Write();
    std::cout << "Done with set" << title << std::endl;
}

void transition_histo() {
    transition_multipole tms[] = {
        { E, 1 },
        { M, 1 }
    };
    size_t nTms = sizeof(tms) / sizeof(tms[0]);
    int dms[] = {-1, 0, 1};
    size_t nDms = sizeof(dms) / sizeof(dms[0]);

    TFile out("rbasis_plots.root", "RECREATE");
    gSystem->mkdir("plots");
    for (int iTm = 0; iTm < nTms; iTm++) {
        transition_multipole tm = tms[iTm];
        for (int iDm = 0; iDm < nDms; iDm++) {
            int dm = dms[iDm];
            make_histo(tm, dm);
        }
    }

    out.Close();
}

