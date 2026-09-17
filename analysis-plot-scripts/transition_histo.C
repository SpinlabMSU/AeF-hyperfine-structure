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
    return TString::Format("%s_d%d%d", toString(tm).Data(), tm.order, dm);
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



void transition_histo() {
    transition_multipole tm = { E, 1 };
    int dm = 0;


    TString sTreeName = toTreeName(tm, dm);
    TString sPlotTitle = toString(tm, dm) + " Einstein B Coefficient Density";
    TString sFileName = toString(tm, dm, false) + ".png";
    std::cout << "Transition Histogram maker, will use tree " << sTreeName.Data() << std::endl;
    std::cout << "Plot title will be " << sPlotTitle.Data() << std::endl;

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

    const char *title       = sPlotTitle.Data();//"E1 pi Transition rates";
    const char *title_Yaxis = "Count";
    const char *title_Xaxis = "$$\\log10\\left(\\text{Einstein B coefficient} / 1 \\frac{\\mathrm{Hz}}{\\mathrm{J/m^3}}\\right)$$";

    TString s = TString::Format("%s;%s;%s", title, title_Xaxis, title_Yaxis);
    h1 = new TH1D("h_E1_pi", s, nBins, xmin, xmax);
    h1->SetLineColor(kBlue);
    h1->SetFillColor(kBlue);
    //TAxis *xaxis = h->GetXaxis();
    //TAxis *yaxis = h->GetYaxis();

    c = new TCanvas();
    TString str = TString::Format("log10(%c)>>h_E1_pi", which);
    E1_d10->Draw(str.Data(), "dE>1");

    h1->Draw("C");

    TLine *l = new TLine(x_line, 0, x_line, h1->GetMaximum());
    l->SetLineColor(kRed);
    l->Draw();

    c->SaveAs(sFileName.Data());
}

