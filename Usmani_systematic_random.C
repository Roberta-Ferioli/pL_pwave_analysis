R__LOAD_LIBRARY(/home/laci/Plocha/Fyzika/Kody/Bachelor_thesis_proton_lambda_Usmani/DLM/install/lib/libCATS.so)
R__ADD_INCLUDE_PATH(/home/laci/Plocha/Fyzika/Kody/Bachelor_thesis_proton_lambda_Usmani/DLM/install/include)
R__ADD_INCLUDE_PATH(/home/laci/Plocha/Fyzika/Kody/Bachelor_thesis_proton_lambda_Usmani/DLM/DLM_FemtoTools)
R__ADD_INCLUDE_PATH(/home/laci/Plocha/Fyzika/Kody/Bachelor_thesis_proton_lambda_Usmani/DLM/DLM_RootTools)


#include <iostream>
#include <iomanip>
#include <fstream>
#include <string>
#include <vector>
#include <map>
#include <cmath>
#include <chrono>
#include <algorithm>

#include "TROOT.h"
#include "TTree.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TH1F.h"
#include "TSystem.h"
#include "TH2F.h"
#include "TF1.h"
#include "TMath.h"
#include "TGraph.h"
#include "TChain.h"
#include "TCutG.h"
#include "TPad.h"
#include "TPaveText.h"
#include "TStyle.h"
#include "TCanvas.h"
#include "TMultiGraph.h"
#include "TLine.h"
#include "TLegend.h"
#include "TColor.h"
#include "TString.h"
#include "TRandom.h"
#include "TRandom3.h"
#include "TNamed.h"
#include "TGraphErrors.h"
#include "TBox.h"

#include "CATS.h"
#include "CommonAnaFunctions.h"
#include "DLM_Ck.h"
#include "DLM_CkDecomp.h"
#include "DLM_CkDecomposition.h"
#include "DLM_Histo.h"
#include "DLM_CkModels.h"
#include "DLM_Fitters.h"
#include "DLM_Potentials.h"
#include "DLM_Source.h"
#include "DLM_RootFit.h"
#include "DLM_ResponseMatrix.h"
#include "DLM_RootWrapper.h"


DLM_CkDecomposition* g_theoreticalCF_decomposed = nullptr;

double fit_pol0_func(double *x, double *par)
{
    const double MOM = x[0];
    if (!g_theoreticalCF_decomposed) return 0.0;
    return (par[0])
         * g_theoreticalCF_decomposed->EvalCk(MOM);
}

void SetAxisFonts(TH1* h)
{
    TAxis* axes[2] = {h->GetXaxis(), h->GetYaxis()};
    for (TAxis* ax : axes) {
        ax->SetLabelFont(42);
        ax->SetTitleFont(42);
        ax->SetLabelColor(kBlack);
        ax->SetTitleColor(kBlack);
        ax->SetAxisColor(kBlack);
    }
}

// Data with only statistical uncertainty (error bars), without x-errors
TGraphErrors* MakeStatGraph(TH1* h, double kMax)
{
    TGraphErrors* g = new TGraphErrors();
    int n = 0;
    for (int b = 1; b <= h->GetNbinsX(); b++) {
        const double k = h->GetBinCenter(b);
        if (k > kMax) continue;
        g->SetPoint(n, k, h->GetBinContent(b));
        g->SetPointError(n, 0., h->GetBinError(b));
        n++;
    }
    g->SetMarkerStyle(kFullCircle);
    g->SetMarkerSize(0.9);
    g->SetMarkerColor(kBlack);
    g->SetLineColor(kBlack);
    return g;
}

// Systematics as boxes around points; returns the first box (for the legend)
TBox* DrawSystBoxes(TH1* h, TH1* hSyst, double kMax, double halfWidth)
{
    if (!hSyst) return nullptr;
    TBox* first = nullptr;
    for (int b = 1; b <= h->GetNbinsX(); b++) {
        const double k = h->GetBinCenter(b);
        if (k > kMax) continue;
        const double y = h->GetBinContent(b);
        const double s = hSyst->GetBinError(b);
        TBox* box = new TBox(k - halfWidth, y - s, k + halfWidth, y + s);
        box->SetFillStyle(0);          // empty box, outline only
        box->SetLineColor(kBlack);
        box->SetLineWidth(1);
        box->Draw("same");
        if (!first) first = box;
    }
    return first;
}

struct MTResult {
    std::vector<TGraph*> fit, theory, dec;
    std::vector<double>  eps, chi2, base;     // chi2 = NOT reduced (not divided by NDF)
    TGraph*              gChi2 = nullptr;
};

// One saved variation (only created for the random ones chosen for saving + the default one)
struct VarResult {
    TString               tag;
    double                fitMax = 0.;
    int                   varId = -1, iR = 0, iL = 0, iF = 0;
    double                lambdaSigma0 = 0.;
    std::vector<double>   radii;               // radius used in each mT bin
    std::vector<MTResult> mt;
    std::vector<TCanvas*> canvases;
};

// Draws cFits and cSplit for one mT and one variation (every plotStep-th epsilon is drawn)
void MakeCanvases(VarResult& V, int iMT, double SourceSize, TH1F* data, TH1F* syst,
                  double kShowMax, int plotStep)
{
    const int     mT   = iMT + 1;
    MTResult&     R    = V.mt[iMT];
    const int     nEps = (int)R.fit.size();
    const int     epsColors[6] = {kRed, kBlue, kGreen + 2, kMagenta, kCyan + 1, kOrange + 1};
    const TString sfx  = Form("mT%d_%s", mT, V.tag.Data());
    const double  kfitMin = 0.;

    std::vector<int> sel;
    for (int j = 0; j < nEps; j += plotStep) sel.push_back(j);
    for (size_t s = 0; s < sel.size(); s++) {
        R.fit[sel[s]]->SetLineColor(epsColors[s % 6]);
        R.fit[sel[s]]->SetLineWidth(2);
    }

    // draws fits + baseline lines for selected epsilon values
    auto drawCurves = [&](std::vector<TLine*>* keep) {
        for (int j : sel) {
            R.fit[j]->Draw("L same");
            TLine* lb = new TLine(0, R.base[j], kShowMax, R.base[j]);
            lb->SetLineColor(R.fit[j]->GetLineColor());
            lb->SetLineStyle(2);
            lb->SetLineWidth(2);
            lb->Draw("same");
            if (keep) keep->push_back(lb);
        }
    };

    // ---------------- cFits ----------------
    TCanvas* cFits = new TCanvas(Form("c_Data_and_Fits_%s", sfx.Data()),
                                 Form("Data and pol0 fits, %s (r = %.3f fm)", sfx.Data(), SourceSize), 900, 650);
    cFits->SetGrid();
    cFits->cd();

    TH1F* hAx = (TH1F*)data->Clone(Form("hAxis_%s", sfx.Data()));
    hAx->SetDirectory(0);
    hAx->SetTitle(Form("p-Lambda correlation function, mT%d (r = %.3f fm);k* (MeV/c);C(k*)", mT, SourceSize));
    hAx->GetXaxis()->SetRangeUser(0, kShowMax);

    double yMin = 1e9, yMax = -1e9;
    for (int b = 1; b <= data->GetNbinsX(); b++) {
        if (data->GetBinCenter(b) > kShowMax) continue;
        const double systE = syst ? syst->GetBinError(b) : 0.;
        const double tot   = std::sqrt(std::pow(data->GetBinError(b), 2) + systE * systE);
        yMin = std::min(yMin, data->GetBinContent(b) - tot);
        yMax = std::max(yMax, data->GetBinContent(b) + tot);
    }
    for (int j : sel) {
        for (int p = 0; p < R.fit[j]->GetN(); p++) {
            double kx, ky;
            R.fit[j]->GetPoint(p, kx, ky);
            if (kx > kShowMax) continue;
            yMin = std::min(yMin, ky);
            yMax = std::max(yMax, ky);
        }
    }
    hAx->SetMinimum(yMin - 0.05 * (yMax - yMin));
    hAx->SetMaximum(yMax + 0.10 * (yMax - yMin));
    hAx->Draw("AXIS");

    const double boxHalfWidth = 0.3 * data->GetBinWidth(1);
    TBox*          boxLeg = DrawSystBoxes(data, syst, kShowMax, boxHalfWidth);
    TGraphErrors*  gStat  = MakeStatGraph(data, kShowMax);

    std::vector<TLine*> baseLines;
    drawCurves(&baseLines);
    gStat->Draw("PZ same");

    TLine* l1 = new TLine(kfitMin, hAx->GetMinimum(), kfitMin, hAx->GetMaximum());
    TLine* l2 = new TLine(V.fitMax, hAx->GetMinimum(), V.fitMax, hAx->GetMaximum());
    for (auto* l : {l1, l2}) { l->SetLineStyle(3); l->Draw("same"); }

    TLegend* legFits = new TLegend(0.55, 0.60, 0.89, 0.89);
    legFits->SetBorderSize(0);
    legFits->SetFillStyle(0);
    legFits->AddEntry(gStat, "data (stat.)", "pe");
    if (boxLeg) legFits->AddEntry(boxLeg, "syst.", "l");
    for (int j : sel)
        legFits->AddEntry(R.fit[j], Form("Baseline * Model (#epsilon = %.3f)  (#chi^{2} = %.1f)",
                                         R.eps[j], R.chi2[j]), "l");
    for (size_t s = 0; s < sel.size(); s++)
        legFits->AddEntry(baseLines[s], Form("baseline (#epsilon = %.3f)", R.eps[sel[s]]), "l");
    legFits->Draw();
    V.canvases.push_back(cFits);

    // ---------------- cSplit ----------------
    TCanvas* cSplit = new TCanvas(Form("c_Split_%s", sfx.Data()), Form("Split plots %s", sfx.Data()), 800, 1000);

    TPad* pad1 = new TPad(Form("pad1_%s", sfx.Data()), "pad1", 0.0, 0.5, 1.0, 1.0);
    pad1->SetBottomMargin(0); pad1->SetLeftMargin(0.15); pad1->Draw();
    TPad* pad2 = new TPad(Form("pad2_%s", sfx.Data()), "pad2", 0.0, 0.25, 1.0, 0.5);
    pad2->SetTopMargin(0); pad2->SetBottomMargin(0); pad2->SetLeftMargin(0.15); pad2->Draw();
    TPad* pad3 = new TPad(Form("pad3_%s", sfx.Data()), "pad3", 0.0, 0.0, 1.0, 0.25);
    pad3->SetTopMargin(0); pad3->SetBottomMargin(0.3); pad3->SetLeftMargin(0.15); pad3->Draw();

    // PAD 1
    pad1->cd();
    TH1F* hTop = (TH1F*)hAx->Clone(Form("hTop_%s", sfx.Data()));
    hTop->SetDirectory(0);
    SetAxisFonts(hTop);
    hTop->SetTitle("");
    hTop->GetYaxis()->SetTitle("C(k*)");
    hTop->GetYaxis()->SetTitleSize(0.06);
    hTop->GetYaxis()->SetLabelSize(0.05);
    hTop->GetYaxis()->SetTitleOffset(1.1);
    hTop->Draw("AXIS");
    TBox*         boxLeg1 = DrawSystBoxes(data, syst, kShowMax, boxHalfWidth);
    TGraphErrors* gStat1  = MakeStatGraph(data, kShowMax);
    drawCurves(nullptr);
    gStat1->Draw("PZ same");

    TLegend* legSplit = new TLegend(0.45, 0.6, 0.88, 0.88);
    legSplit->SetBorderSize(1);
    legSplit->AddEntry(gStat1, "p#Lambda data (stat.)", "pe");
    if (boxLeg1) legSplit->AddEntry(boxLeg1, "syst.", "l");
    for (int j : sel) legSplit->AddEntry(R.fit[j], Form("Fit (#epsilon = %.3f)", R.eps[j]), "l");
    legSplit->Draw();

    // PAD 2
    pad2->cd();
    TH1F* hMid = (TH1F*)hAx->Clone(Form("hMid_%s", sfx.Data()));
    hMid->SetDirectory(0);
    SetAxisFonts(hMid);
    hMid->SetTitle("");
    hMid->GetYaxis()->SetRangeUser(0.95, 1.1);
    hMid->GetYaxis()->SetTitle("C(k*)");
    hMid->GetYaxis()->SetTitleSize(0.12);
    hMid->GetYaxis()->SetLabelSize(0.1);
    hMid->GetYaxis()->SetTitleOffset(0.55);
    hMid->GetYaxis()->SetNdivisions(505);
    hMid->Draw("AXIS");
    DrawSystBoxes(data, syst, kShowMax, boxHalfWidth);
    TGraphErrors* gStat2 = MakeStatGraph(data, kShowMax);
    drawCurves(nullptr);
    gStat2->Draw("PZ same");

    // PAD 3: n_sigma (stat + syst)
    pad3->cd();
    pad3->SetTopMargin(0.0);
    pad3->SetBottomMargin(0.40);
    pad3->SetLeftMargin(0.15);
    pad3->SetTickx(1);
    pad3->SetTicky(1);
    bool first = true;
    for (int j : sel) {
        TH1F* hNs = (TH1F*)data->Clone(Form("hNsigma_%s_%d", sfx.Data(), j));
        hNs->SetDirectory(0);
        hNs->GetListOfFunctions()->Clear();
        SetAxisFonts(hNs);
        hNs->SetTitle("");
        for (int b = 1; b <= hNs->GetNbinsX(); b++) {
            const double systE   = syst ? syst->GetBinError(b) : 0.;
            const double dataErr = std::sqrt(std::pow(data->GetBinError(b), 2) + systE * systE);
            double nSig = 0.;
            if (dataErr > 0) nSig = (data->GetBinContent(b) - R.fit[j]->Eval(data->GetBinCenter(b))) / dataErr;
            hNs->SetBinContent(b, nSig);
            hNs->SetBinError(b, 0.);
        }
        hNs->SetMinimum(-3.5);
        hNs->SetMaximum(3.5);
        hNs->SetLineColor(R.fit[j]->GetLineColor());
        hNs->SetLineWidth(2);
        hNs->SetMarkerSize(0);
        if (first) {
            hNs->GetYaxis()->SetTitle("n_{#sigma}");
            hNs->GetYaxis()->SetTitleSize(0.12);
            hNs->GetYaxis()->SetLabelSize(0.10);
            hNs->GetYaxis()->SetTitleOffset(0.55);
            hNs->GetYaxis()->SetNdivisions(505);
            hNs->GetXaxis()->SetTitle("k* (MeV/c)");
            hNs->GetXaxis()->SetTitleSize(0.12);
            hNs->GetXaxis()->SetLabelSize(0.10);
            hNs->GetXaxis()->SetTitleOffset(1.0);
            hNs->Draw("L");
            first = false;
        } else {
            hNs->Draw("L same");
        }
    }
    TLine* lZero  = new TLine(0, 0,  kShowMax, 0);  lZero->SetLineColor(kBlack); lZero->Draw("same");
    TLine* lPlus2 = new TLine(0, 2,  kShowMax, 2);  lPlus2->SetLineStyle(3);     lPlus2->Draw("same");
    TLine* lMin2  = new TLine(0, -2, kShowMax, -2); lMin2->SetLineStyle(3);      lMin2->Draw("same");
    pad3->RedrawAxis();

    V.canvases.push_back(cSplit);
}

// ---------------------------------------------------------------------------------
// chi2 (NOT reduced) vs epsilon for each mT bin separately, with a "chi2_min + 1" line for each mT
// ---------------------------------------------------------------------------------
TCanvas* MakePerMTChi2Canvas(VarResult& v, const int* mTColors, double epsStep)
{
    const int NumMT = (int)v.mt.size();
    TCanvas* c = new TCanvas(Form("c_Chi2_vs_epsilon_perMT_%s", v.tag.Data()), "chi2 vs epsilon for each mT", 900, 650);
    c->SetGrid();
    c->SetLeftMargin(0.12);

    // axis ranges from the data
    double yMax = 0., epsLo = 1e9, epsHi = -1e9;
    for (int m = 0; m < NumMT; m++) {
        TGraph* g = v.mt[m].gChi2;
        if (!g) continue;
        for (int p = 0; p < g->GetN(); p++) {
            double x, y;
            g->GetPoint(p, x, y);
            yMax  = std::max(yMax, y);
            epsLo = std::min(epsLo, x);
            epsHi = std::max(epsHi, x);
        }
    }
    epsLo -= 0.5 * epsStep;
    epsHi += 0.5 * epsStep;

    TH1F* hFrame = new TH1F(Form("hFrame_chi2_perMT_%s", v.tag.Data()), "", 100, epsLo, epsHi);
    hFrame->SetDirectory(0);
    hFrame->SetMinimum(0.);
    hFrame->SetMaximum(yMax * 1.25);
    SetAxisFonts(hFrame);
    hFrame->GetXaxis()->SetTitle("#epsilon");
    hFrame->GetYaxis()->SetTitle("#chi^{2}");
    hFrame->GetYaxis()->SetTitleOffset(1.2);
    hFrame->Draw("AXIS");

    TLegend* leg = new TLegend(0.60, 0.55, 0.89, 0.89);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    for (int m = 0; m < NumMT; m++) {
        TGraph* g = v.mt[m].gChi2;
        if (!g) continue;
        g->SetLineColor(mTColors[m]);
        g->SetLineWidth(2);
        g->Draw("LP same");

        double chi2Min = 1e99;
        for (int p = 0; p < g->GetN(); p++) {
            double x, y;
            g->GetPoint(p, x, y);
            chi2Min = std::min(chi2Min, y);
        }
        TLine* lMin = new TLine(epsLo, chi2Min + 1., epsHi, chi2Min + 1.);
        lMin->SetLineColor(mTColors[m]);
        lMin->SetLineStyle(2);
        lMin->SetLineWidth(1);
        lMin->Draw("same");

        leg->AddEntry(g, Form("mT%d (r = %.3f fm)", m + 1, v.radii[m]), "lp");
    }
    TLine* lDummy = new TLine();
    lDummy->SetLineColor(kGray + 2);
    lDummy->SetLineStyle(2);
    leg->AddEntry(lDummy, "#chi^{2}_{min} + 1 (each mT)", "l");
    leg->Draw();

    return c;
}

// ---------------------------------------------------------------------------------
// Combined chi2 (all 6 mT bins together, NOT reduced) vs epsilon, with the chi2_min + 1 line
// ---------------------------------------------------------------------------------
struct CombinedResult {
    TGraph*  gChi2 = nullptr;
    TCanvas* cChi2 = nullptr;
};

CombinedResult MakeCombinedPlots(const TString& tag, const std::vector<double>& eps,
                                 const std::vector<double>& chi2, int iBest, double epsStep)
{
    CombinedResult out;
    const int nRes = (int)eps.size();

    out.gChi2 = new TGraph(nRes);
    out.gChi2->SetName("Chi2_combined_vs_epsilon");
    double yMax = 0.;
    for (int j = 0; j < nRes; j++) {
        out.gChi2->SetPoint(j, eps[j], chi2[j]);
        yMax = std::max(yMax, chi2[j]);
    }
    out.gChi2->SetLineColor(kBlack);
    out.gChi2->SetMarkerColor(kBlack);
    out.gChi2->SetMarkerStyle(kFullCircle);
    out.gChi2->SetMarkerSize(1.3);
    out.gChi2->SetLineWidth(2);

    const double epsLo = eps.front() - 0.5 * epsStep;
    const double epsHi = eps.back()  + 0.5 * epsStep;

    out.cChi2 = new TCanvas(Form("c_Chi2_combined_vs_epsilon_%s", tag.Data()), "combined chi2 vs epsilon", 900, 650);
    out.cChi2->SetGrid();
    out.cChi2->SetLeftMargin(0.12);
    TH1F* hFrame1 = new TH1F(Form("hFrame_chi2_%s", tag.Data()), "", 100, epsLo, epsHi);
    hFrame1->SetDirectory(0);
    hFrame1->SetMinimum(0.);
    hFrame1->SetMaximum(yMax * 1.25);
    SetAxisFonts(hFrame1);
    hFrame1->GetXaxis()->SetTitle("#epsilon");
    hFrame1->GetYaxis()->SetTitle("#chi^{2}");
    hFrame1->GetYaxis()->SetTitleOffset(1.2);
    hFrame1->Draw("AXIS");

    const double chi2Line = chi2[iBest] + 1.;
    TLine* lMin = new TLine(epsLo, chi2Line, epsHi, chi2Line);
    lMin->SetLineStyle(2); lMin->SetLineWidth(2); lMin->SetLineColor(kRed);
    lMin->Draw("same");
    out.gChi2->Draw("LP same");

    TLegend* legMin = new TLegend(0.50, 0.78, 0.89, 0.89);
    legMin->SetBorderSize(0);
    legMin->SetFillStyle(0);
    legMin->AddEntry(out.gChi2, Form("#chi^{2}  (%s)", tag.Data()), "lp");
    legMin->AddEntry(lMin, Form("#chi^{2}_{min} + 1 = %.2f  (#epsilon_{min} = %.3f)", chi2Line, eps[iBest]), "l");
    legMin->Draw();

    return out;
}

void Usmani_systematic_random(int runIndex = 0)
{
    const int BatchId = 2;   //<<< TOTO MEŇ pri každom novom spustení (1, 2, 3, ...)

    // len beh 0 vypisuje do terminálu, ostatné behy sú ticho
    std::ostream nullStream(nullptr);
    std::ostream& say = (runIndex == 0) ? std::cout : nullStream;

    //------------------------- SETTINGS -------------------------
    TFile* fileCF_pL = TFile::Open("/home/laci/Plocha/Fyzika/Kody/Bachelor_thesis_proton_lambda_Usmani/fOutput.root");
    if (!fileCF_pL || fileCF_pL->IsZombie()) {
        std::cerr << "Error: Failed to open file fOutput.root" << std::endl;
        return;
    }

    const unsigned NumMomBins = 40;
    const double kMin = 0;
    const double kMax = 480;
    const double epsMin  = 0.00;
    const double epsMax  = 0.50;
    const double epsStep = 0.01;     // for a quick time test use e.g. 0.25 (only 3 epsilon values)
    const int    NumEps  = int(std::round((epsMax - epsMin) / epsStep)) + 1;

    const int    NumMT = 6;
    // const double SourceSizes[NumMT] = {1.387, 1.317, 1.258, 1.181, 1.088, 0.964}; // CECA + linear interpolation
    //const double SourceSizes[NumMT] = {1.409, 1.319, 1.339, 1.235, 1.129, 0.995}; // NLO19 3S1
    const double SourceSizes_core[NumMT] = {1.1864, 1.1256, 1.1184, 1.0292, 0.9157, 0.68732}; // Dimitar core sizes

    const int    mTColors[NumMT]    = {kBlack, kRed, kBlue, kGreen + 2, kMagenta, kOrange + 1};

    const double kfitMin  = 0;
    const double kShowMax = 480;
    const int    plotStep = 5;   // in graphs, every 5th epsilon is drawn (1 = all)

    const bool   FixBaseline      = false;   // true = baseline fixovaný, false = voľný ako doteraz
    const double FixedBaselineVal = 1.01;    // sem daj 1.0, 1.05, atď.

    // ---------------- RANDOM VARIATIONS: numbers you can change (PER RUN) ----------------
    const int    NumRadiusSamples = 8;    // how many random radius sets per run (one radius per mT bin in each set)
    const int    NumLambdaSamples = 10;    // how many random lambda_pSigma0 values per run
    const int    NumSavedRun0     = 1;    // how many random variations get their own .root file (only run 0 saves them)
    const int    NumSaved         = (runIndex == 0) ? NumSavedRun0 : 0;
    const UInt_t randomSeed       = 12345 + BatchId * 1000 + runIndex;  // rôzny seed pre každý BatchId aj runIndex

    // ---- used ONLY for the time estimate printed after the fits (see "MEASURED COST" below) ----
    const double targetHours       = 12.;   // how long you want the whole thing to take
    const double parallelSlowdown  = 2.0;   // 10 runs at once are slower than 1 run alone (laptop, hyperthreading, heat)
    const int    NumParallelRuns   = 10;    // how many runs you start in parallel
    const int    NumEpsForEstimate = 51;    // number of epsilon values of the REAL run (so you can test with fewer)

    // radius ~ Gaus(mean = core radius of this mT bin, sigma)
    const double RadiusSigma[NumMT] = {0.041731, 0.020517, 0.042162, 0.035456, 0.041914, 0.03668};

    // lambda_pSigma0 ~ Uniform(min, max); lambda_pL (genuine) = 1 - (all others), so the sum stays constant
    const double lambdaSigma0Min     = 0.1455;
    const double lambdaSigma0Max     = 0.1617;
    const double lambdaSigma0Default = 0.154;

    // fixed lambda parameters (same numbers as before)
    const double lamXim  = 0.085;
    const double lamXi0  = 0.085;
    const double lamFlat = 0.169;
    const double lamFake = 0.046;

    // fit range variation stays as before
    const int    NumFit        = 1;
    //const double fitMaxs[3]    = {160., 180., 200.};
    //const char*  fitTags[3]    = {"LowFitRange", "DefaultFitRange", "HighFitRange"};
    const double fitMaxs [1] = {160.};   // default fit range = 0 - 180 MeV/c
    const char*  fitTags [1] = {"LowFitRange"};   // only one fit range, so the tag is arbitrary
    const int    iFitDefault   = 0;     // 180 MeV/c

    // all random variations = radius sets x lambda values x fit ranges
    const int NumVar       = NumRadiusSamples * NumLambdaSamples * NumFit;
    const int DefaultVarId = NumVar;    // extra slot after the random ones = the default variation
    const int varIdOffset = (BatchId * 10 + runIndex) * (NumVar + 1);   // každý beh dostane vlastný rozsah čísel

    const TString outDir = Form("VariationsRandom_Only160FitRange_DimitarRadii%d_run%d", BatchId, runIndex);

    gStyle->SetPalette(kRainbow);
    gStyle->SetOptStat(0);
    gROOT->SetBatch(kTRUE);
    TH1::AddDirectory(kFALSE);
    gSystem->mkdir(outDir.Data(), kTRUE);

    using Clock = std::chrono::steady_clock;
    const auto tStart = Clock::now();
    auto elapsedSec = [&]() {
        return std::chrono::duration<double>(Clock::now() - tStart).count();
    };
    auto secSince = [](const Clock::time_point& t0) {
        return std::chrono::duration<double>(Clock::now() - t0).count();
    };
    // time spent in the three expensive parts (to find out what is slow)
    double tCats = 0., tDec = 0., tFit = 0.;
    long   nCatsCalls = 0, nDecCalls = 0, nFitCalls = 0;

    // variation id <-> (iR, iL, iF);  iR = 0 and iL = 0 mean "default"
    auto varIdOf = [&](int iR, int iL, int iF) -> int {
        if (iR == 0) return DefaultVarId;
        return ((iR - 1) * NumLambdaSamples + (iL - 1)) * NumFit + iF;
    };
    auto decode = [&](int id, int& iR, int& iL, int& iF) {
        if (id == DefaultVarId) { iR = 0; iL = 0; iF = iFitDefault; return; }
        iF = id % NumFit;
        const int rest = id / NumFit;
        iL = rest % NumLambdaSamples + 1;
        iR = rest / NumLambdaSamples + 1;
    };

    //------------------------- RANDOM NUMBERS (all generated once, here) -------------------------
    TRandom3 rng(randomSeed);

    // radii[0] = default radii (from the array); radii[1..NumRadiusSamples] = random
    std::vector<std::vector<double>> radii(NumRadiusSamples + 1, std::vector<double>(NumMT, 0.));
    for (int m = 0; m < NumMT; m++) radii[0][m] = SourceSizes_core[m];
    long nRedrawn = 0;
    for (int s = 1; s <= NumRadiusSamples; s++) {
        for (int m = 0; m < NumMT; m++) {
            const double mean  = SourceSizes_core[m];
            const double sigma = RadiusSigma[m];
            double r = rng.Gaus(mean, sigma);
            radii[s][m] = r;
        }
    }

    // lamS0[0] = default; lamS0[1..NumLambdaSamples] = random
    std::vector<double> lamS0(NumLambdaSamples + 1, lambdaSigma0Default);
    for (int s = 1; s <= NumLambdaSamples; s++) lamS0[s] = rng.Uniform(lambdaSigma0Min, lambdaSigma0Max);

    // choose which random variations are saved to their own .root file (+ the default one always)
    std::vector<char> isSaved(NumVar + 1, 0);
    isSaved[DefaultVarId] = 1;
    {
        const int nSave = std::min(NumSaved, NumVar);
        int nChosen = 0;
        while (nChosen < nSave) {
            const int id = (int)rng.Integer(NumVar);
            if (isSaved[id]) continue;
            isSaved[id] = 1;
            nChosen++;
        }
    }

    std::map<int, VarResult> saved;
    std::vector<VarResult*>  savedPtr(NumVar + 1, nullptr);
    for (int id = 0; id <= NumVar; id++) {
        if (!isSaved[id]) continue;
        VarResult v;
        v.varId = id;
        decode(id, v.iR, v.iL, v.iF);
        v.lambdaSigma0 = lamS0[v.iL];
        v.radii        = radii[v.iR];
        v.fitMax       = fitMaxs[v.iF];
        v.tag = (id == DefaultVarId) ? TString("Default")
                                     : TString(Form("Var%06d_Rad%04d_Lam%03d_%s", varIdOffset + id, v.iR, v.iL, fitTags[v.iF]));
        v.mt.resize(NumMT);
        saved.emplace(id, v);
    }
    for (auto& kv : saved) savedPtr[kv.first] = &kv.second;

    say << "================ SETUP ================" << std::endl;
    say << " radius samples = " << NumRadiusSamples << ", lambda samples = " << NumLambdaSamples
        << ", fit ranges = " << NumFit << "  ->  " << NumVar << " random variations (+ default)" << std::endl;
    say << " CATS runs: " << (long)NumMT * (NumRadiusSamples + 1) * NumEps
        << ", decomposition runs: " << (long)NumMT * NumEps * (1L + (long)NumRadiusSamples * NumLambdaSamples)
        << std::endl;
    say << " saved variations:";
    for (auto& kv : saved) say << " " << kv.second.tag;
    say << std::endl << "=======================================" << std::endl;

    //------------------------- INPUT FILES -------------------------
    DLM_CommonAnaFunctions AnalysisObject;
    AnalysisObject.SetCatsFilesFolder("/home/laci/Plocha/Fyzika/Kody/Bachelor_thesis_proton_lambda_Usmani/CernBox/CernBox");

    TH2F* hSmearingMatrix = dynamic_cast<TH2F*>(fileCF_pL->Get("h_RESO_pL_MeV"));
    if (!hSmearingMatrix) {
        std::cerr << "Error: Histogram h_RESO_pL_MeV not found in file!" << std::endl;
        fileCF_pL->Close();
        return;
    }

    TFile* fileDecay = TFile::Open("/home/laci/Plocha/Fyzika/Kody/Bachelor_thesis_proton_lambda_Usmani/CernBox/CernBox/DecaySmear/Decay_matrices_2020.root");
    if (!fileDecay || fileDecay->IsZombie()) {
        std::cerr << "Error: Failed to open Decay_matrices_2020.root" << std::endl;
        return;
    }
    TH2F* hRes_pL_pXim   = dynamic_cast<TH2F*>(fileDecay->Get("hRes_pL_pXim"));
    TH2F* hRes_pL_pSigma = dynamic_cast<TH2F*>(fileDecay->Get("hRes_pL_pSigma0"));
    if (!hRes_pL_pXim || !hRes_pL_pSigma) {
        std::cerr << "Error: decay matrices not found in Decay_matrices_2020.root" << std::endl;
        return;
    }

    // ---- load the data for ALL mT bins first (the combined chi2 needs all of them) ----
    std::vector<TH1F*> dataH(NumMT, nullptr), systH(NumMT, nullptr), phaseH(NumMT, nullptr), fitH(NumMT, nullptr);
    for (int iMT = 0; iMT < NumMT; iMT++) {
        const int mT = iMT + 1;
        dataH[iMT]  = dynamic_cast<TH1F*>(fileCF_pL->Get(Form("hReb_mT%d", mT)));
        systH[iMT]  = dynamic_cast<TH1F*>(fileCF_pL->Get(Form("hSyst_mT%d", mT)));
        phaseH[iMT] = dynamic_cast<TH1F*>(fileCF_pL->Get(Form("hMixedEvent_mT%d", mT)));
        if (!dataH[iMT])  { std::cerr << "Error: hReb_mT" << mT << " not found!" << std::endl; return; }
        if (!systH[iMT])  { std::cerr << "Error: hSyst_mT" << mT << " not found (needed for the combined chi2)!" << std::endl; return; }
        if (!phaseH[iMT]) { std::cerr << "Error: hMixedEvent_mT" << mT << " not found!" << std::endl; return; }

        // data used for the fit: error = sqrt(stat^2 + syst^2)
        fitH[iMT] = (TH1F*)dataH[iMT]->Clone(Form("hFitData_mT%d", mT));
        fitH[iMT]->SetDirectory(0);
        for (int b = 1; b <= fitH[iMT]->GetNbinsX(); b++) {
            const double statErr = dataH[iMT]->GetBinError(b);
            const double systErr = systH[iMT]->GetBinError(b);
            fitH[iMT]->SetBinError(b, std::sqrt(statErr * statErr + systErr * systErr));
        }
    }

    // ---- check that all histograms have the same binning ----
    const TH1* hRef = dataH[0];
    const int  nBinsAll = hRef->GetNbinsX();
    for (int iMT = 0; iMT < NumMT; iMT++) {
        const TH1* hs[2] = {dataH[iMT], systH[iMT]};
        for (const TH1* h : hs) {
            bool same = (h->GetNbinsX() == nBinsAll);
            for (int b = 1; same && b <= nBinsAll; b++)
                if (std::fabs(h->GetBinLowEdge(b) - hRef->GetBinLowEdge(b)) > 1e-6 ||
                    std::fabs(h->GetBinWidth(b)   - hRef->GetBinWidth(b))   > 1e-6) same = false;
            if (!same) { std::cerr << "Error: binning mismatch (mT" << iMT + 1 << ")" << std::endl; return; }
        }
    }
    // bins used in the combined chi2 for each fit range: bin centre <= fitMax (same as TH1::Fit)
    std::vector<double> kCenter(nBinsAll + 1, 0.);
    for (int b = 1; b <= nBinsAll; b++) kCenter[b] = hRef->GetBinCenter(b);
    std::vector<std::vector<int>> fitBins(NumFit);
    for (int iF = 0; iF < NumFit; iF++)
        for (int b = 1; b <= nBinsAll; b++)
            if (kCenter[b] <= fitMaxs[iF]) fitBins[iF].push_back(b);

    // ---------------- residual correlations (independent of variations) ----------------
    const double ResidualSourceSizeXi = 0.95;
    CATS AB_pXim;
    AB_pXim.SetMomBins(NumMomBins, kMin, kMax);
    AnalysisObject.SetUpCats_pXim(AB_pXim, "pXim_HALQCDPaper2020", "Gauss");
    AB_pXim.SetAnaSource(0, ResidualSourceSizeXi);
    AB_pXim.SetNotifications(CATS::nError);
    AB_pXim.KillTheCat();
    DLM_Ck Ck_pXim(AB_pXim.GetNumSourcePars(), 0, AB_pXim);
    Ck_pXim.SetCutOff(360, 700);
    Ck_pXim.Update();
    DLM_CkDecomposition CkDec_pXim("pXim", 0, Ck_pXim, NULL);

    const double ResidualSourceSizeXi0 = 0.95;
    CATS AB_pXi0;
    AB_pXi0.SetMomBins(NumMomBins, kMin, kMax);
    AnalysisObject.SetUpCats_pXi0(AB_pXi0, "pXim_HALQCDPaper2020", "Gauss");
    AB_pXi0.SetAnaSource(0, ResidualSourceSizeXi0);
    AB_pXi0.SetNotifications(CATS::nError);
    AB_pXi0.KillTheCat();
    DLM_Ck Ck_pXi0(AB_pXi0.GetNumSourcePars(), 0, AB_pXi0);
    Ck_pXi0.SetCutOff(360, 700);
    Ck_pXi0.Update();
    DLM_CkDecomposition CkDec_pXi0("pXi0", 0, Ck_pXi0, NULL);

    const double ResidualSourceSizeSigma0 = 1.15;
    CATS AB_pS0_Chiral;
    AB_pS0_Chiral.SetMomBins(NumMomBins, kMin, kMax);
    AnalysisObject.SetUpCats_pS0(AB_pS0_Chiral, "Chiral", "Gauss");
    AB_pS0_Chiral.SetAnaSource(0, ResidualSourceSizeSigma0);
    AB_pS0_Chiral.SetNotifications(CATS::nError);
    AB_pS0_Chiral.KillTheCat();
    DLM_Ck Ck_pS0_Chiral(AB_pS0_Chiral.GetNumSourcePars(), 0, AB_pS0_Chiral, NumMomBins, 0, kMax);
    Ck_pS0_Chiral.SetCutOff(240, 700);
    Ck_pS0_Chiral.Update();
    DLM_CkDecomposition CkDec_pS0("pSigma0", 0, Ck_pS0_Chiral, NULL);

    //------------------------- storage for the combined chi2 -------------------------
    // chi2All[varId * NumEps + iEps] = sum over the 6 mT bins; filled step by step while looping over mT
    std::vector<double> chi2All((size_t)(NumVar + 1) * NumEps, 0.);
    std::vector<int>    nPts(NumVar + 1, 0);   // number of data points in the combined chi2 (same for all epsilon)

    const int progressEvery = std::max(1, NumRadiusSamples / 20);

    //============================ LOOP over mT ============================
    for (int iMT = 0; iMT < NumMT; iMT++)
    {
        const int mT = iMT + 1;
        TH1F* CFexp_pL       = dataH[iMT];
        TH1F* CFfit_pL       = fitH[iMT];
        TH1F* hPhaseSpace_pL = phaseH[iMT];

        say << "===== mT" << mT << "  (default r = " << SourceSizes_core[iMT] << " fm)  elapsed "
            << elapsedSec() << " s =====" << std::endl;

        for (auto& kv : saved) {
            TGraph* g = new TGraph();
            g->SetName(Form("Chi2_vs_epsilon_mT%d", mT));
            g->SetMarkerStyle(kFullCircle);
            g->SetMarkerSize(1.3);
            g->SetMarkerColor(mTColors[iMT]);
            g->SetLineColor(mTColors[iMT]);
            kv.second.mt[iMT].gChi2 = g;
        }

         const int progressEvery = std::max(1, NumEps / 20);

        //------------------------ LOOP over epsilon (teraz VONKAJŠÍ) ------------------------
        for (int i = 0; i < NumEps; i++)
        {
            const double epsilon = epsMin + epsStep * i;

            if (i % progressEvery == 0)
                say << "  mT" << mT << ": epsilon " << i+1 << " / " << NumEps
                    << "  (eps = " << epsilon << ")"
                    << "  (elapsed " << elapsedSec() << " s)" << std::endl;

            CATS Kitty;
            Kitty.SetUsmaniEpsilon(epsilon);
            Kitty.SetMomBins(NumMomBins, kMin, kMax);
            Kitty.SetAnaSource(0, 1.2);   // dummy value, will be overwritten in the radius loop
            AnalysisObject.SetUpCats_pL(Kitty, "UsmaniPwaves", "McGauss_ResoTM", 0, 202);
            Kitty.SetNotifications(CATS::nError);
            Kitty.KillTheCat();

            //---------------- LOOP over radius (0 = default, 1..N = random) (teraz VNÚTORNÝ) ----------------
            for (int iR = 0; iR <= NumRadiusSamples; iR++)
            {
                const bool   isDefaultR = (iR == 0);
                const double SourceSize = radii[iR][iMT];

                // p-Lambda (Usmani, S+P): depends only on radius and epsilon
                const auto tc0 = Clock::now();
                Kitty.SetAnaSource(0, SourceSize);
                Kitty.SetNotifications(CATS::nError);
                Kitty.KillTheCat(CATS::kSourceChanged);

                DLM_Ck theoreticalCF(1, 0, Kitty);
                theoreticalCF.SetSourcePar(0, SourceSize);
                theoreticalCF.Update();

                TGraph* theoryBase = new TGraph();
                for (unsigned u = 0; u < NumMomBins; u++) {
                    const double k = Kitty.GetMomentum(u);
                    if (k > kShowMax) continue;
                    theoryBase->SetPoint(theoryBase->GetN(), k, theoreticalCF.Eval(k));
                }
                tCats += secSince(tc0);
                nCatsCalls++;

                // default radius -> only the default lambda; random radius -> the random lambdas
                const int iLbeg = isDefaultR ? 0 : 1;
                const int iLend = isDefaultR ? 0 : NumLambdaSamples;
                // default radius -> only the default fit range; random radius -> all fit ranges
                const int iFbeg = isDefaultR ? iFitDefault : 0;
                const int iFend = isDefaultR ? iFitDefault : NumFit - 1;

                for (int iL = iLbeg; iL <= iLend; iL++)
                {
                    // decomposition: depends on lambda_pSigma0
                    // (lambda_pL = 1 - lamXim - lamXi0 - lamSigma0 - lamFlat - lamFake is computed inside CATS)
                    const auto td0 = Clock::now();
                    DLM_CkDecomposition theoreticalCF_decomposed("theoreticalCF_decomposed", 5, theoreticalCF, hSmearingMatrix);
                    theoreticalCF_decomposed.AddContribution(1, lamXim, DLM_CkDecomposition::cFeedDown, &CkDec_pXim, hRes_pL_pXim);
                    theoreticalCF_decomposed.AddContribution(2, lamXi0, DLM_CkDecomposition::cFeedDown, &CkDec_pXi0, hRes_pL_pXim);
                    theoreticalCF_decomposed.AddContribution(3, lamS0[iL], DLM_CkDecomposition::cFeedDown, &CkDec_pS0, hRes_pL_pSigma);
                    theoreticalCF_decomposed.AddContribution(0, lamFlat, DLM_CkDecomposition::cFeedDown);
                    theoreticalCF_decomposed.AddContribution(4, lamFake, DLM_CkDecomposition::cFake);
                    theoreticalCF_decomposed.Update();
                    theoreticalCF_decomposed.AddPhaseSpace(hPhaseSpace_pL);
                    theoreticalCF_decomposed.AddPhaseSpace(1, hPhaseSpace_pL);
                    theoreticalCF_decomposed.AddPhaseSpace(2, hPhaseSpace_pL);
                    theoreticalCF_decomposed.AddPhaseSpace(3, hPhaseSpace_pL);
                    theoreticalCF_decomposed.Update();

                    TGraph* decBase = new TGraph();
                    for (unsigned u = 0; u < NumMomBins; u++) {
                        const double k = Kitty.GetMomentum(u);
                        if (k > kShowMax) continue;
                        decBase->SetPoint(decBase->GetN(), k, theoreticalCF_decomposed.EvalCk(k));
                    }
                    tDec += secSince(td0);
                    nDecCalls++;

                    for (int iF = iFbeg; iF <= iFend; iF++)
                    {
                        const int    varId  = varIdOf(iR, iL, iF);
                        const double fitMax = fitMaxs[iF];

                        const auto tf0 = Clock::now();
                        TF1* fit = new TF1("fit_pol0", fit_pol0_func, kfitMin, fitMax, 1);
                        if (FixBaseline) {
                            fit->FixParameter(0, FixedBaselineVal);
                        } else {
                            fit->SetParameters(1.);
                        }

                        g_theoreticalCF_decomposed = &theoreticalCF_decomposed;
                        // NOTE: the "+" option was removed: it kept every fit function inside the histogram
                        // (millions of them now). The fit result is exactly the same without it.
                        CFfit_pL->Fit(fit, "RMQ", "", kfitMin, fitMax);

                        TGraph* gFit = new TGraph();
                        for (unsigned u = 0; u < NumMomBins; u++) {
                            const double k = Kitty.GetMomentum(u);
                            gFit->SetPoint(u, k, fit->Eval(k));
                        }
                        g_theoreticalCF_decomposed = nullptr;

                        const double chi2 = fit->GetChisquare();     // NOT reduced
                        const int    ndf  = fit->GetNDF();
                        const double base = fit->GetParameter(0);
                        delete fit;

                        if (i == 0 && (isDefaultR || (iR == 1 && iL == 1)))
                            say << "  check: fitMax = " << fitMax << "  mT" << mT << "  NDF = " << ndf << std::endl;

                        // ---- combined chi2: add this mT bin (same formula as in the CombinedNsigma code) ----
                        double chi2Add = 0.;
                        int    nAdd    = 0;
                        for (int b : fitBins[iF]) {
                            const double err = CFfit_pL->GetBinError(b);   // sqrt(stat^2 + syst^2)
                            if (err <= 0.) continue;
                            const double ns = (CFexp_pL->GetBinContent(b) - gFit->Eval(kCenter[b])) / err;
                            chi2Add += ns * ns;
                            nAdd++;
                        }
                        chi2All[(size_t)varId * NumEps + i] += chi2Add;
                        if (i == 0) nPts[varId] += nAdd;

                        // ---- keep the graphs only for the saved variations ----
                        VarResult* VR = savedPtr[varId];
                        if (VR) {
                            MTResult& R = VR->mt[iMT];
                            gFit->SetName(Form("Fit_pL_mT%d_eps_%.3f", mT, epsilon));
                            TGraph* gTh  = (TGraph*)theoryBase->Clone(Form("BeforeDecompositionTheory_pL_mT%d_eps_%.3f", mT, epsilon));
                            TGraph* gDec = (TGraph*)decBase->Clone(Form("theoreticalCF_decomposed_mT%d_eps_%.3f", mT, epsilon));

                            R.fit.push_back(gFit);
                            R.theory.push_back(gTh);
                            R.dec.push_back(gDec);
                            R.eps.push_back(epsilon);
                            R.chi2.push_back(chi2);
                            R.base.push_back(base);
                            R.gChi2->SetPoint(i, epsilon, chi2);
                        } else {
                            delete gFit;
                        }
                        tFit += secSince(tf0);
                        nFitCalls++;
                    }
                    delete decBase;
                }
                delete theoryBase;
            }
        }
        delete CFfit_pL;
        fitH[iMT] = nullptr;
    }

    say << "===== all fits done, elapsed " << elapsedSec() << " s =====" << std::endl;

    //============================ MEASURED COST + RECOMMENDED SETTINGS ============================
    if (nCatsCalls > 0 && nDecCalls > 0 && nFitCalls > 0) {
        const double A = tCats / nCatsCalls;   // one CATS (one radius, one epsilon)
        const double D = tDec  / nDecCalls;    // one decomposition (one lambda)
        const double F = tFit  / nFitCalls;    // one fit
        const double tAll = tCats + tDec + tFit;
        say << "---- MEASURED COST of one call (this process) ----" << std::endl;
        say << "  CATS (one radius, one epsilon) : " << A << " s   (" << 100. * tCats / tAll << " % of the time)" << std::endl;
        say << "  decomposition (one lambda)     : " << D << " s   (" << 100. * tDec  / tAll << " % of the time)" << std::endl;
        say << "  one fit                        : " << F << " s   (" << 100. * tFit  / tAll << " % of the time)" << std::endl;

        // time per run = NumMT * NumEps * [ (A + D + F) + NumRad * (A + NumLam * (D + 3F)) ] * slowdown
        const double budgetPerUnit = 0.95 * targetHours * 3600. / parallelSlowdown / (NumMT * NumEpsForEstimate);
        say << "---- RECOMMENDED SETTINGS for " << targetHours << " h, " << NumParallelRuns
            << " parallel runs, " << NumEpsForEstimate << " epsilon values (slowdown x" << parallelSlowdown << ") ----" << std::endl;
        const int lamList[8] = {1, 2, 3, 5, 10, 20, 50, 100};
        for (int lam : lamList) {
            const double perRadius = A + lam * (D + 3. * F);
            const int    nRad = std::max(0, (int)std::floor((budgetPerUnit - (A + D + F)) / perRadius));
            say << "  NumLambdaSamples = " << std::setw(3) << lam
                << "  ->  NumRadiusSamples = " << std::setw(4) << nRad << " per run   (all runs: "
                << NumParallelRuns * nRad << " radius sets, "
                << (long)NumParallelRuns * nRad * lam * NumFit << " variations)" << std::endl;
        }
    }

    //============================ BEST EPSILON FOR EVERY VARIATION ============================
    std::vector<int> bestIdx(NumVar + 1, 0);
    for (int id = 0; id <= NumVar; id++) {
        const double* c = &chi2All[(size_t)id * NumEps];
        bestIdx[id] = (int)(std::min_element(c, c + NumEps) - c);   // lowest chi2 (first one if equal)
    }

    TH1D* hBestEps = new TH1D("hBestEps", "Best #epsilon (lowest combined #chi^{2});#epsilon_{best};variations",
                              NumEps, epsMin - 0.5 * epsStep, epsMax + 0.5 * epsStep);
    hBestEps->SetDirectory(0);
    for (int id = 0; id < NumVar; id++) hBestEps->Fill(epsMin + epsStep * bestIdx[id]);

    //============================ SAVE the random variations chosen for saving + default ============================
    TGraph*  gDefChi2 = nullptr;
    TCanvas* cDefChi2 = nullptr;
    const double defBestEps = epsMin + epsStep * bestIdx[DefaultVarId];

    for (auto& kv : saved)
    {
        const int   id = kv.first;
        VarResult&  v  = kv.second;

        for (int iMT = 0; iMT < NumMT; iMT++)
            MakeCanvases(v, iMT, v.radii[iMT], dataH[iMT], systH[iMT], kShowMax, plotStep);

        // chi2 (not reduced) vs epsilon, one curve per mT, each with its own chi2_min + 1 line
        TCanvas* cChi2 = MakePerMTChi2Canvas(v, mTColors, epsStep);

        // combined chi2 (all mT together) vs epsilon + the best epsilon
        std::vector<double> epsVec(NumEps), chi2Vec(NumEps);
        for (int i = 0; i < NumEps; i++) {
            epsVec[i]  = epsMin + epsStep * i;
            chi2Vec[i] = chi2All[(size_t)id * NumEps + i];
        }
        const int ndfComb = nPts[id] - (FixBaseline ? 0 : NumMT);     // 6 free parameters = 6 baselines
        const int iBest   = bestIdx[id];
        CombinedResult cr = MakeCombinedPlots(v.tag, epsVec, chi2Vec, iBest, epsStep);

        TString info = Form("varId=%d;  iRad=%d; iLam=%d; fitMax=%.0f; lambda_pSigma0=%.5f; lambda_pL=%.5f; radii(mT1..mT%d)=",
                            varIdOffset + id, v.iR, v.iL, v.fitMax, v.lambdaSigma0,
                            1. - (lamXim + lamXi0 + lamFlat + lamFake) - v.lambdaSigma0, NumMT);
        for (int m = 0; m < NumMT; m++) info += Form("%.4f ", v.radii[m]);
        info += Form("; eps_best=%.3f; chi2_min=%.2f; NDF=%d", epsVec[iBest], chi2Vec[iBest], ndfComb);
        TNamed* tInfo = new TNamed("VariationInfo", info.Data());

        TFile fOut(Form("%s/%s.root", outDir.Data(), v.tag.Data()), "recreate");
        fOut.cd();
        for (auto* c : v.canvases) c->Write();
        cChi2->Write();
        for (int iMT = 0; iMT < NumMT; iMT++) {
            if (dataH[iMT]) dataH[iMT]->Write();   // hReb_mT*
            if (systH[iMT]) systH[iMT]->Write();   // hSyst_mT*
            MTResult& R = v.mt[iMT];
            if (R.gChi2) R.gChi2->Write();
            for (auto* g : R.fit)    g->Write();
            for (auto* g : R.theory) g->Write();
            for (auto* g : R.dec)    g->Write();
        }
        cr.gChi2->Write();
        cr.cChi2->Write();
        tInfo->Write();
        fOut.Close();
        say << "Written: " << outDir << "/" << v.tag << ".root   (" << info << ")" << std::endl;

        if (id == DefaultVarId) {
            gDefChi2 = (TGraph*)cr.gChi2->Clone("Default_Chi2_combined_vs_epsilon");
            cDefChi2 = cr.cChi2;
        }
    }

    //============================ SUMMARY FILE: histogram of best epsilons + tree ============================
    TCanvas* cBest = new TCanvas("c_BestEpsilon", "Best epsilon distribution", 900, 650);
    cBest->SetGrid();
    cBest->SetLeftMargin(0.12);
    hBestEps->SetFillColor(kAzure - 9);
    hBestEps->SetLineColor(kAzure + 2);
    hBestEps->SetLineWidth(2);
    hBestEps->GetYaxis()->SetTitleOffset(1.3);
    hBestEps->SetMaximum(1.25 * hBestEps->GetMaximum());
    hBestEps->Draw("HIST");
    TLine* lDef = new TLine(defBestEps, 0., defBestEps, hBestEps->GetMaximum());
    lDef->SetLineColor(kRed); lDef->SetLineWidth(2); lDef->SetLineStyle(2);
    lDef->Draw("same");
    TLegend* legBest = new TLegend(0.55, 0.75, 0.89, 0.89);
    legBest->SetBorderSize(0);
    legBest->SetFillStyle(0);
    legBest->AddEntry(hBestEps, Form("%d random variations", NumVar), "f");
    legBest->AddEntry(lDef, Form("default variation (#epsilon_{best} = %.3f)", defBestEps), "l");
    legBest->Draw();

    TNamed* tSettings = new TNamed("Settings",
        Form("run=%d; NumRadiusSamples=%d; NumLambdaSamples=%d; NumFit=%d; NumVar=%d; seed=%u; RadiusSigma=%.4f; " 
             "lambdaSigma0 in [%.4f, %.4f]; default lambdaSigma0=%.4f; eps %.3f..%.3f step %.3f",
             runIndex, NumRadiusSamples, NumLambdaSamples, NumFit, NumVar, randomSeed, RadiusSigma[0],
             lambdaSigma0Min, lambdaSigma0Max, lambdaSigma0Default, epsMin, epsMax, epsStep));
    
    // ---- PROFIL chi2(epsilon): pre kazdy epsilon minimum chi2 cez VSETKY nahodne variacie v tomto behu ----
    // (default variacia sa tu nepocita, tu ide len o tych 640 nahodnych)
    TGraph* gProfileThisRun = new TGraph(NumEps);
    gProfileThisRun->SetName("Chi2Profile_minOverVariations_thisRun");
    for (int i = 0; i < NumEps; i++) {
        double cMin = 1e99;
        for (int id = 0; id < NumVar; id++) {
            const double c = chi2All[(size_t)id * NumEps + i];
            if (c < cMin) cMin = c;
        }
        gProfileThisRun->SetPoint(i, epsMin + epsStep * i, cMin);
    }

    // ---- 2D MAPA: epsilon (bin 0.01) vs chi2 (bin 0.1) pre KAZDU z NumVar*NumEps hodnot ----

    // FIXNY rozsah chi2 osi - musi byt IDENTICKY vo vsetkych behoch, inak sa mapy nebudu dat zratat!
    const double chi2PlotMin = 0.;
    const double chi2PlotMax = 300.;   // uprav podla toho, co ti vypise diagnostika nizsie
    const double chi2BinW    = 0.1;
    const int    nChi2Bins   = (int)std::round((chi2PlotMax - chi2PlotMin) / chi2BinW);

    TH2D* hChi2Map = new TH2D("hChi2Map_thisRun",
        "chi^{2} of all random variations vs epsilon;#epsilon;#chi^{2}",
        NumEps, epsMin - 0.5 * epsStep, epsMax + 0.5 * epsStep,
        nChi2Bins, chi2PlotMin, chi2PlotMax);
    hChi2Map->SetDirectory(0);

    // diagnostika: skontroluj, ci sa vsetky hodnoty zmestili do zvoleneho rozsahu
    double chi2ObsMin = 1e99, chi2ObsMax = -1e99;
    long   nOutOfRange = 0;

    for (int id = 0; id < NumVar; id++) {
        for (int i = 0; i < NumEps; i++) {
            const double eps = epsMin + epsStep * i;
            const double c   = chi2All[(size_t)id * NumEps + i];

            if (c < chi2ObsMin) chi2ObsMin = c;
            if (c > chi2ObsMax) chi2ObsMax = c;
            if (c < chi2PlotMin || c >= chi2PlotMax) nOutOfRange++;

            hChi2Map->Fill(eps, c);
        }
    }

    say << "chi2 mapa: skutocne chi2 v tomto behu je v rozsahu [" << chi2ObsMin << ", " << chi2ObsMax << "]" << std::endl;
    if (nOutOfRange > 0)
        say << "  VAROVANIE: " << nOutOfRange << " hodnot padlo mimo zvoleny rozsah [" 
            << chi2PlotMin << ", " << chi2PlotMax << "] a nebolo zarátaných do mapy! Zvac chi2PlotMax." << std::endl;

    TFile fSum(Form("%s/BestEpsilon_summary.root", outDir.Data()), "recreate");
    fSum.cd();

    // one row per random variation: easy to make other plots later, e.g. tVariations->Draw("epsBest:lambdaSigma0")
    TTree* tree = new TTree("tVariations", "best epsilon for every random variation");
    Int_t    t_varId = 0, t_iRad = 0, t_iLam = 0, t_iFit = 0, t_ndf = 0;
    Double_t t_fitMax = 0., t_lamS0 = 0., t_lamPL = 0., t_epsBest = 0., t_chi2Min = 0., t_chi2Ndf = 0.;
    Double_t t_radius[NumMT];
    Int_t t_run = runIndex;
    tree->Branch("run", &t_run, "run/I");
    tree->Branch("varId",        &t_varId,   "varId/I");
    tree->Branch("iRad",         &t_iRad,    "iRad/I");
    tree->Branch("iLam",         &t_iLam,    "iLam/I");
    tree->Branch("iFit",         &t_iFit,    "iFit/I");
    tree->Branch("fitMax",       &t_fitMax,  "fitMax/D");
    tree->Branch("lambdaSigma0", &t_lamS0,   "lambdaSigma0/D");
    tree->Branch("lambdaPL",     &t_lamPL,   "lambdaPL/D");
    tree->Branch("radius",       t_radius,   Form("radius[%d]/D", NumMT));
    tree->Branch("epsBest",      &t_epsBest, "epsBest/D");
    tree->Branch("chi2Min",      &t_chi2Min, "chi2Min/D");
    tree->Branch("ndf",          &t_ndf,     "ndf/I");
    tree->Branch("chi2ndf",      &t_chi2Ndf, "chi2ndf/D");
    for (int id = 0; id < NumVar; id++) {
        int iR, iL, iF;
        decode(id, iR, iL, iF);
        t_varId   = varIdOffset + id;
        t_iRad    = iR;
        t_iLam    = iL;
        t_iFit    = iF;
        t_fitMax  = fitMaxs[iF];
        t_lamS0   = lamS0[iL];
        t_lamPL   = 1. - (lamXim + lamXi0 + lamFlat + lamFake) - lamS0[iL];
        for (int m = 0; m < NumMT; m++) t_radius[m] = radii[iR][m];
        t_epsBest = epsMin + epsStep * bestIdx[id];
        t_chi2Min = chi2All[(size_t)id * NumEps + bestIdx[id]];
        t_ndf     = nPts[id] - NumMT;
        t_chi2Ndf = (t_ndf > 0 ? t_chi2Min / t_ndf : 0.);
        tree->Fill();
    }

    hBestEps->Write();
    cBest->Write();
    tree->Write();
    gProfileThisRun->Write();
    hChi2Map->Write();
    if (gDefChi2) gDefChi2->Write();   // chi2 vs epsilon of the default variation
    if (cDefChi2) cDefChi2->Write();   // the same with the chi2_min + 1 line
    tSettings->Write();
    fSum.Close();

    say << "Written: " << outDir << "/BestEpsilon_summary.root" << std::endl;
    say << "Default variation: eps_best = " << defBestEps << std::endl;
    say << "Random variations: mean eps_best = " << hBestEps->GetMean()
        << ", RMS = " << hBestEps->GetRMS() << std::endl;
    say << "Total time: " << elapsedSec() << " s" << std::endl;
}