R__LOAD_LIBRARY(/home/laci/Plocha/Fyzika/Kody/Bachelor_thesis_proton_lambda_Usmani/DLM/install/lib/libCATS.so)
R__ADD_INCLUDE_PATH(/home/laci/Plocha/Fyzika/Kody/Bachelor_thesis_proton_lambda_Usmani/DLM/install/include)
R__ADD_INCLUDE_PATH(/home/laci/Plocha/Fyzika/Kody/Bachelor_thesis_proton_lambda_Usmani/DLM/DLM_FemtoTools)
R__ADD_INCLUDE_PATH(/home/laci/Plocha/Fyzika/Kody/Bachelor_thesis_proton_lambda_Usmani/DLM/DLM_RootTools)

#include <iostream>
#include <cmath>
#include <vector>
#include <algorithm>

#include "TROOT.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TH2F.h"
#include "TSystem.h"
#include "TF1.h"
#include "TGraph.h"
#include "TMultiGraph.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLine.h"
#include "TBox.h"
#include "TStyle.h"
#include "TString.h"
#include "TGraphErrors.h"
#include "TAxis.h"

#include "CATS.h"
#include "CommonAnaFunctions.h"
#include "DLM_Ck.h"
#include "DLM_CkDecomposition.h"
#include "DLM_RootWrapper.h"

// =====================================================================================
// Pre kazdy mT bin vykresli TRI veci:
//   1) Model            - samotna teoreticka krivka (Ck), BEZ nasobenia baselinom
//   2) Model x Baseline - teoreticka krivka UZ vynasobena vyfitovanym baselinom,
//                         s datami a nSigma panelom pod tym
//   3) Baseline         - vyfitovana hodnota baseline pre kazdy mT bin
// Neistota epsilonu sa NEKRESLI ako vyplneny pas (to robilo problemy), ale ako CIARY:
//   - prerusovana ciara = stat. neistota (hranice hore/dole)
//   - bodkovana ciara   = stat. + syst. neistota (hranice hore/dole)
//   - plna ciara         = centralna hodnota
// Kresli sa len do 200 MeV/c.
// =====================================================================================

DLM_CkDecomposition* g_theoreticalCF_decomposed = nullptr;

double fit_pol0_func(double* x, double* par)
{
    const double MOM = x[0];
    if (!g_theoreticalCF_decomposed) return 0.0;
    return par[0] * g_theoreticalCF_decomposed->EvalCk(MOM);
}

void SetAxisFonts(TAxis* axX, TAxis* axY)
{
    TAxis* axes[2] = {axX, axY};
    for (TAxis* ax : axes) {
        ax->SetLabelFont(42);
        ax->SetTitleFont(42);
        ax->SetLabelColor(kBlack);
        ax->SetTitleColor(kBlack);
        ax->SetAxisColor(kBlack);
    }
}
void SetAxisFonts(TH1* h) { SetAxisFonts(h->GetXaxis(), h->GetYaxis()); }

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
        box->SetFillStyle(0);
        box->SetLineColor(kBlack);
        box->SetLineWidth(1);
        box->Draw("same");
        if (!first) first = box;
    }
    return first;
}

// Vysledok jedneho vyhodnotenia (jeden radius, jeden epsilon):
struct CurveSet {
    TGraph* modelOnly  = nullptr;  // Ck(k) bez baseline
    TGraph* modelXBase = nullptr;  // baseline * Ck(k)
    double  baseline   = 0.;
};

CurveSet BuildCurves(DLM_CommonAnaFunctions& AnalysisObject,
                     double radius, double epsilon,
                     double lamXim, double lamXi0, double lamSigma0, double lamFlat, double lamFake,
                     DLM_CkDecomposition& CkDec_pXim, TH2F* hRes_pL_pXim,
                     DLM_CkDecomposition& CkDec_pXi0,
                     DLM_CkDecomposition& CkDec_pS0,  TH2F* hRes_pL_pSigma,
                     TH2F* hSmearingMatrix, TH1F* hPhaseSpace_pL,
                     TH1F* dataForFit,
                     unsigned NumMomBins, double kCatsMax, double kMax, double fitMax)
{
    CATS Kitty;
    Kitty.SetMomBins(NumMomBins, 0, kCatsMax);
    Kitty.SetUsmaniEpsilon(epsilon);
    Kitty.SetAnaSource(0, 1.2);   // dummy hodnota - rovnako ako v povodnom kode
    AnalysisObject.SetUpCats_pL(Kitty, "UsmaniPwaves", "McGauss_ResoTM", 0, 202);
    Kitty.SetNotifications(CATS::nError);
    Kitty.KillTheCat();

    Kitty.SetAnaSource(0, radius);
    Kitty.KillTheCat(CATS::kSourceChanged);

    DLM_Ck theoreticalCF(1, 0, Kitty);
    theoreticalCF.SetSourcePar(0, radius);
    theoreticalCF.Update();

    DLM_CkDecomposition theoreticalCF_decomposed("theoreticalCF_decomposed", 5, theoreticalCF, hSmearingMatrix);
    theoreticalCF_decomposed.AddContribution(1, lamXim,    DLM_CkDecomposition::cFeedDown, &CkDec_pXim, hRes_pL_pXim);
    theoreticalCF_decomposed.AddContribution(2, lamXi0,    DLM_CkDecomposition::cFeedDown, &CkDec_pXi0, hRes_pL_pXim);
    theoreticalCF_decomposed.AddContribution(3, lamSigma0, DLM_CkDecomposition::cFeedDown, &CkDec_pS0,  hRes_pL_pSigma);
    theoreticalCF_decomposed.AddContribution(0, lamFlat,   DLM_CkDecomposition::cFeedDown);
    theoreticalCF_decomposed.AddContribution(4, lamFake,   DLM_CkDecomposition::cFake);
    theoreticalCF_decomposed.Update();
    theoreticalCF_decomposed.AddPhaseSpace(hPhaseSpace_pL);
    theoreticalCF_decomposed.AddPhaseSpace(1, hPhaseSpace_pL);
    theoreticalCF_decomposed.AddPhaseSpace(2, hPhaseSpace_pL);
    theoreticalCF_decomposed.AddPhaseSpace(3, hPhaseSpace_pL);
    theoreticalCF_decomposed.Update();

    TF1* fit = new TF1("fit_pol0", fit_pol0_func, 0., fitMax, 1);
    fit->SetParameters(1.);
    g_theoreticalCF_decomposed = &theoreticalCF_decomposed;
    dataForFit->Fit(fit, "RNMQ", "", 0., fitMax);

    CurveSet out;
    out.baseline   = fit->GetParameter(0);
    out.modelOnly  = new TGraph();
    out.modelXBase = new TGraph();
    const int nFine = 200;
    for (int i = 0; i <= nFine; i++) {
        const double k = kMax * i / nFine;
        out.modelOnly->SetPoint(i, k, theoreticalCF_decomposed.EvalCk(k));
        out.modelXBase->SetPoint(i, k, fit->Eval(k));
    }
    g_theoreticalCF_decomposed = nullptr;
    delete fit;
    return out;
}

// Nastavi styl pre jednu z 5 kriviek (central / statLo / statHi / totLo / totHi)
// 0=central(plna,hrubsia), 1=stat(prerusovana), 2=total(bodkovana)
void StyleCurve(TGraph* g, int color, int kind)
{
    g->SetLineColor(color);
    if (kind == 0)      { g->SetLineStyle(1); g->SetLineWidth(2); }
    else if (kind == 1) { g->SetLineStyle(2); g->SetLineWidth(2); }
    else                { g->SetLineStyle(3); g->SetLineWidth(1); }
}

void Usmani_band()
{
    //------------------------- TU NASTAVUJES EPSILON -------------------------
    const double epsCentral  = 0.25;
    const double epsStatUp   = 0.07;
    const double epsStatDown = 0.05;
    const double epsSystUp   = 0.03;
    const double epsSystDown = 0.01;

    const double epsStat_lo = epsCentral - epsStatDown;
    const double epsStat_hi = epsCentral + epsStatUp;
    const double epsTot_lo = epsCentral - std::sqrt(epsStatDown * epsStatDown + epsSystDown * epsSystDown);
    const double epsTot_hi = epsCentral + std::sqrt(epsStatUp   * epsStatUp   + epsSystUp   * epsSystUp);

    //------------------------- SETTINGS -------------------------
    TFile* fileCF_pL = TFile::Open("/home/laci/Plocha/Fyzika/Kody/Bachelor_thesis_proton_lambda_Usmani/fOutput.root");
    if (!fileCF_pL || fileCF_pL->IsZombie()) {
        std::cerr << "Error: Failed to open file fOutput.root" << std::endl;
        return;
    }

    const unsigned NumMomBins = 60;
    const double   kCatsMax   = 240.;
    const double   kShowMax   = 200.;
    const double   fitMax     = 200.;

    const int NumMT = 6;
    const double SourceSizes_core[NumMT] = {1.1864, 1.1256, 1.1184, 1.0292, 0.9157, 0.68732};
    const int    mTColors[NumMT] = {kBlack, kRed, kBlue, kGreen + 2, kMagenta, kOrange + 1};

    const double lamXim        = 0.085;
    const double lamXi0        = 0.085;
    const double lamFlat       = 0.169;
    const double lamFake       = 0.046;
    const double lambdaSigma0  = 0.154;

    gStyle->SetOptStat(0);
    gROOT->SetBatch(kTRUE);
    TH1::AddDirectory(kFALSE);
    const TString outDir = "Bachelor_thesis_proton_lambda_Usmani";
    gSystem->mkdir(outDir.Data(), kTRUE);

    //------------------------- VSTUPNE SUBORY -------------------------
    DLM_CommonAnaFunctions AnalysisObject;
    AnalysisObject.SetCatsFilesFolder("/home/laci/Plocha/Fyzika/Kody/Bachelor_thesis_proton_lambda_Usmani/CernBox/CernBox");

    TH2F* hSmearingMatrix = dynamic_cast<TH2F*>(fileCF_pL->Get("h_RESO_pL_MeV"));
    if (!hSmearingMatrix) { std::cerr << "Error: h_RESO_pL_MeV not found!" << std::endl; return; }

    TFile* fileDecay = TFile::Open("/home/laci/Plocha/Fyzika/Kody/Bachelor_thesis_proton_lambda_Usmani/CernBox/CernBox/DecaySmear/Decay_matrices_2020.root");
    if (!fileDecay || fileDecay->IsZombie()) { std::cerr << "Error: Failed to open Decay_matrices_2020.root" << std::endl; return; }
    TH2F* hRes_pL_pXim   = dynamic_cast<TH2F*>(fileDecay->Get("hRes_pL_pXim"));
    TH2F* hRes_pL_pSigma = dynamic_cast<TH2F*>(fileDecay->Get("hRes_pL_pSigma0"));
    if (!hRes_pL_pXim || !hRes_pL_pSigma) { std::cerr << "Error: decay matrices not found!" << std::endl; return; }

    std::vector<TH1F*> dataH(NumMT, nullptr), systH(NumMT, nullptr), phaseH(NumMT, nullptr), fitH(NumMT, nullptr);
    for (int iMT = 0; iMT < NumMT; iMT++) {
        const int mT = iMT + 1;
        dataH[iMT]  = dynamic_cast<TH1F*>(fileCF_pL->Get(Form("hReb_mT%d", mT)));
        systH[iMT]  = dynamic_cast<TH1F*>(fileCF_pL->Get(Form("hSyst_mT%d", mT)));
        phaseH[iMT] = dynamic_cast<TH1F*>(fileCF_pL->Get(Form("hMixedEvent_mT%d", mT)));
        if (!dataH[iMT] || !systH[iMT] || !phaseH[iMT]) {
            std::cerr << "Error: histograms for mT" << mT << " not found!" << std::endl;
            return;
        }
        fitH[iMT] = (TH1F*)dataH[iMT]->Clone(Form("hFitData_mT%d", mT));
        fitH[iMT]->SetDirectory(0);
        for (int b = 1; b <= fitH[iMT]->GetNbinsX(); b++) {
            const double statErr = dataH[iMT]->GetBinError(b);
            const double systErr = systH[iMT]->GetBinError(b);
            fitH[iMT]->SetBinError(b, std::sqrt(statErr * statErr + systErr * systErr));
        }
    }

    CATS AB_pXim;
    AB_pXim.SetMomBins(NumMomBins, 0, kCatsMax);
    AnalysisObject.SetUpCats_pXim(AB_pXim, "pXim_HALQCDPaper2020", "Gauss");
    AB_pXim.SetAnaSource(0, 0.95);
    AB_pXim.SetNotifications(CATS::nError);
    AB_pXim.KillTheCat();
    DLM_Ck Ck_pXim(AB_pXim.GetNumSourcePars(), 0, AB_pXim);
    Ck_pXim.SetCutOff(360, 700);
    Ck_pXim.Update();
    DLM_CkDecomposition CkDec_pXim("pXim", 0, Ck_pXim, NULL);

    CATS AB_pXi0;
    AB_pXi0.SetMomBins(NumMomBins, 0, kCatsMax);
    AnalysisObject.SetUpCats_pXi0(AB_pXi0, "pXim_HALQCDPaper2020", "Gauss");
    AB_pXi0.SetAnaSource(0, 0.95);
    AB_pXi0.SetNotifications(CATS::nError);
    AB_pXi0.KillTheCat();
    DLM_Ck Ck_pXi0(AB_pXi0.GetNumSourcePars(), 0, AB_pXi0);
    Ck_pXi0.SetCutOff(360, 700);
    Ck_pXi0.Update();
    DLM_CkDecomposition CkDec_pXi0("pXi0", 0, Ck_pXi0, NULL);

    CATS AB_pS0_Chiral;
    AB_pS0_Chiral.SetMomBins(NumMomBins, 0, kCatsMax);
    AnalysisObject.SetUpCats_pS0(AB_pS0_Chiral, "Chiral", "Gauss");
    AB_pS0_Chiral.SetAnaSource(0, 1.15);
    AB_pS0_Chiral.SetNotifications(CATS::nError);
    AB_pS0_Chiral.KillTheCat();
    DLM_Ck Ck_pS0_Chiral(AB_pS0_Chiral.GetNumSourcePars(), 0, AB_pS0_Chiral, NumMomBins, 0, kCatsMax);
    Ck_pS0_Chiral.SetCutOff(240, 700);
    Ck_pS0_Chiral.Update();
    DLM_CkDecomposition CkDec_pS0("pSigma0", 0, Ck_pS0_Chiral, NULL);

    TFile fOut(Form("%s/Band_plots.root", outDir.Data()), "recreate");

    std::vector<double> baseCentral(NumMT), baseStatLo(NumMT), baseStatHi(NumMT), baseTotLo(NumMT), baseTotHi(NumMT);

    //============================ PRE KAZDY mT BIN ============================
    for (int iMT = 0; iMT < NumMT; iMT++) {
        const int    mT     = iMT + 1;
        const double radius = SourceSizes_core[iMT];
        std::cout << "mT" << mT << " (r = " << radius << " fm) ..." << std::endl;

        auto curve = [&](double eps) {
            return BuildCurves(AnalysisObject, radius, eps,
                               lamXim, lamXi0, lambdaSigma0, lamFlat, lamFake,
                               CkDec_pXim, hRes_pL_pXim, CkDec_pXi0, CkDec_pS0, hRes_pL_pSigma,
                               hSmearingMatrix, phaseH[iMT], fitH[iMT],
                               NumMomBins, kCatsMax, kShowMax, fitMax);
        };

        CurveSet csCentral = curve(epsCentral);
        CurveSet csStatLo  = curve(epsStat_lo);
        CurveSet csStatHi  = curve(epsStat_hi);
        CurveSet csTotLo   = curve(epsTot_lo);
        CurveSet csTotHi   = curve(epsTot_hi);

        baseCentral[iMT] = csCentral.baseline;
        baseStatLo[iMT]  = csStatLo.baseline;
        baseStatHi[iMT]  = csStatHi.baseline;
        baseTotLo[iMT]   = csTotLo.baseline;
        baseTotHi[iMT]   = csTotHi.baseline;

        std::cout << "  [diag] mT" << mT << "  baseline: central=" << csCentral.baseline
                  << " statLo=" << csStatLo.baseline << " statHi=" << csStatHi.baseline
                  << " totLo=" << csTotLo.baseline << " totHi=" << csTotHi.baseline << std::endl;

        const int col = mTColors[iMT];
        const TString sfx = Form("mT%d", mT);

        StyleCurve(csCentral.modelOnly, col, 0);
        StyleCurve(csStatLo.modelOnly,  col, 1);
        StyleCurve(csStatHi.modelOnly,  col, 1);
        StyleCurve(csTotLo.modelOnly,   col, 2);
        StyleCurve(csTotHi.modelOnly,   col, 2);

        StyleCurve(csCentral.modelXBase, col, 0);
        StyleCurve(csStatLo.modelXBase,  col, 1);
        StyleCurve(csStatHi.modelXBase,  col, 1);
        StyleCurve(csTotLo.modelXBase,   col, 2);
        StyleCurve(csTotHi.modelXBase,   col, 2);

        //==================== 1) MODEL (bez baseline) ====================
        {
            TCanvas* cM = new TCanvas("c_model_" + sfx, "Model, " + sfx, 900, 650);
            cM->SetGrid();
            cM->SetLeftMargin(0.13);
            cM->cd();

            TMultiGraph* mg = new TMultiGraph("mg_model_" + sfx,
                Form("Model (without baseline), mT%d (r = %.3f fm);k* (MeV/c);C(k*)", mT, radius));
            mg->Add(csTotLo.modelOnly,  "L");
            mg->Add(csTotHi.modelOnly,  "L");
            mg->Add(csStatLo.modelOnly, "L");
            mg->Add(csStatHi.modelOnly, "L");
            mg->Add(csCentral.modelOnly, "L");
            mg->Draw("A");
            mg->GetXaxis()->SetLimits(0, kShowMax);
            SetAxisFonts(mg->GetXaxis(), mg->GetYaxis());
            cM->Modified();
            cM->Update();

            TLegend* legM = new TLegend(0.50, 0.65, 0.89, 0.89);
            legM->SetBorderSize(0);
            legM->SetFillStyle(0);
            legM->AddEntry(csCentral.modelOnly, Form("model, #epsilon = %.3f", epsCentral), "l");
            legM->AddEntry(csStatLo.modelOnly, "stat. uncertainty #epsilon", "l");
            legM->AddEntry(csTotLo.modelOnly,  "stat. #oplus syst. uncertainty #epsilon", "l");
            legM->Draw();

            fOut.cd();
            cM->Write();
            csCentral.modelOnly->Write(Form("Model_Central_mT%d", mT));
            csStatLo.modelOnly->Write(Form("Model_StatLo_mT%d", mT));
            csStatHi.modelOnly->Write(Form("Model_StatHi_mT%d", mT));
            csTotLo.modelOnly->Write(Form("Model_TotLo_mT%d", mT));
            csTotHi.modelOnly->Write(Form("Model_TotHi_mT%d", mT));
        }

        //==================== 2) MODEL x BASELINE (s datami + nSigma) ====================
        {
            TGraph* gCentral = csCentral.modelXBase;

            TCanvas* c = new TCanvas("c_modelxbaseline_" + sfx, "Model x Baseline, " + sfx, 800, 900);
            TPad* pad1 = new TPad("pad1_" + sfx, "pad1", 0.0, 0.30, 1.0, 1.0);
            pad1->SetBottomMargin(0.015); pad1->SetLeftMargin(0.15); pad1->SetGrid(); pad1->Draw();
            TPad* pad2 = new TPad("pad2_" + sfx, "pad2", 0.0, 0.0, 1.0, 0.30);
            pad2->SetTopMargin(0.03); pad2->SetBottomMargin(0.35); pad2->SetLeftMargin(0.15); pad2->SetGrid(); pad2->Draw();

            pad1->cd();
            TH1F* hAx = (TH1F*)dataH[iMT]->Clone("hAxis_" + sfx);
            hAx->SetDirectory(0);
            hAx->SetTitle(Form("Model x Baseline, mT%d (r = %.3f fm);;C(k*)", mT, radius));
            hAx->GetXaxis()->SetRangeUser(0, kShowMax);
            hAx->GetXaxis()->SetLabelSize(0);
            hAx->GetYaxis()->SetTitleSize(0.06);
            hAx->GetYaxis()->SetLabelSize(0.05);
            hAx->GetYaxis()->SetTitleOffset(1.1);

            double yMin = 1e9, yMax = -1e9;
            for (int b = 1; b <= dataH[iMT]->GetNbinsX(); b++) {
                if (dataH[iMT]->GetBinCenter(b) > kShowMax) continue;
                const double systE = systH[iMT]->GetBinError(b);
                const double tot   = std::sqrt(std::pow(dataH[iMT]->GetBinError(b), 2) + systE * systE);
                yMin = std::min(yMin, dataH[iMT]->GetBinContent(b) - tot);
                yMax = std::max(yMax, dataH[iMT]->GetBinContent(b) + tot);
            }
            for (TGraph* g : {csTotLo.modelXBase, csTotHi.modelXBase, csStatLo.modelXBase, csStatHi.modelXBase, (TGraph*)gCentral}) {
                for (int i = 0; i < g->GetN(); i++) {
                    double x, y; g->GetPoint(i, x, y);
                    if (x > kShowMax || !std::isfinite(y)) continue;
                    yMin = std::min(yMin, y); yMax = std::max(yMax, y);
                }
            }
            if (!(yMax > yMin)) { yMin = 0.8; yMax = 1.2; }
            hAx->SetMinimum(yMin - 0.05 * (yMax - yMin));
            hAx->SetMaximum(yMax + 0.10 * (yMax - yMin));
            SetAxisFonts(hAx);
            hAx->Draw("AXIS");

            csTotLo.modelXBase->Draw("L same");
            csTotHi.modelXBase->Draw("L same");
            csStatLo.modelXBase->Draw("L same");
            csStatHi.modelXBase->Draw("L same");
            gCentral->Draw("L same");

            const double boxHalfWidth = 0.3 * dataH[iMT]->GetBinWidth(1);
            TBox* boxLeg = DrawSystBoxes(dataH[iMT], systH[iMT], kShowMax, boxHalfWidth);
            TGraphErrors* gStat = MakeStatGraph(dataH[iMT], kShowMax);
            gStat->Draw("PZ same");

            TLegend* leg = new TLegend(0.50, 0.55, 0.89, 0.89);
            leg->SetBorderSize(0);
            leg->SetFillStyle(0);
            leg->AddEntry(gStat, "data (stat.)", "pe");
            if (boxLeg) leg->AddEntry(boxLeg, "data (syst.)", "l");
            leg->AddEntry(gCentral, Form("model #times baseline, #epsilon = %.3f", epsCentral), "l");
            leg->AddEntry(csStatLo.modelXBase, "stat. uncertainty #epsilon", "l");
            leg->AddEntry(csTotLo.modelXBase,  "stat. #oplus syst. uncertainty #epsilon", "l");
            leg->Draw();

            pad2->cd();

            // pomocna lambda: nSigma krivka pre lubovolny modelXBase graf
            auto makeNs = [&](TGraph* gModel) {
                TGraph* g = new TGraph();
                int n = 0;
                for (int b = 1; b <= dataH[iMT]->GetNbinsX(); b++) {
                    const double kCtr = dataH[iMT]->GetBinCenter(b);
                    if (kCtr > kShowMax) continue;
                    const double systE   = systH[iMT]->GetBinError(b);
                    const double dataErr = std::sqrt(std::pow(dataH[iMT]->GetBinError(b), 2) + systE * systE);
                    double nSig = 0.;
                    if (dataErr > 0) nSig = (dataH[iMT]->GetBinContent(b) - gModel->Eval(kCtr)) / dataErr;
                    g->SetPoint(n++, kCtr, nSig);
                }
                return g;
            };

            TGraph* nsCentral = makeNs(gCentral);
            TGraph* nsStatLo  = makeNs(csStatLo.modelXBase);
            TGraph* nsStatHi  = makeNs(csStatHi.modelXBase);
            TGraph* nsTotLo   = makeNs(csTotLo.modelXBase);
            TGraph* nsTotHi   = makeNs(csTotHi.modelXBase);

            // vyplneny pas medzi total hranicami
            TGraph* nsBand = new TGraph();
            const int nPts = nsTotHi->GetN();
            for (int i = 0; i < nPts; i++) {
                double x, yHi; nsTotHi->GetPoint(i, x, yHi);
                nsBand->SetPoint(i, x, yHi);
            }
            for (int i = nPts - 1; i >= 0; i--) {
                double x, yLo; nsTotLo->GetPoint(i, x, yLo);
                nsBand->SetPoint(2 * nPts - 1 - i, x, yLo);
            }
            nsBand->SetFillColor(col);
            nsBand->SetFillStyle(3004);      // hatch; alebo 1001 pre plny pas
            nsBand->SetLineColorAlpha(col, 0.0);
            nsBand->SetLineWidth(0);

            // osy
            TH1F* hNs = (TH1F*)dataH[iMT]->Clone("hNsigma_" + sfx);
            hNs->SetDirectory(0);
            hNs->GetListOfFunctions()->Clear();
            hNs->SetTitle("");
            hNs->GetXaxis()->SetRangeUser(0, kShowMax);
            hNs->SetMinimum(-3.5);
            hNs->SetMaximum(3.5);
            SetAxisFonts(hNs);
            hNs->GetYaxis()->SetTitle("n_{#sigma}");
            hNs->GetYaxis()->SetTitleSize(0.14);
            hNs->GetYaxis()->SetLabelSize(0.12);
            hNs->GetYaxis()->SetTitleOffset(0.45);
            hNs->GetYaxis()->SetNdivisions(505);
            hNs->GetXaxis()->SetTitle("k* (MeV/c)");
            hNs->GetXaxis()->SetTitleSize(0.14);
            hNs->GetXaxis()->SetLabelSize(0.12);
            hNs->GetXaxis()->SetTitleOffset(1.1);
            hNs->Draw("AXIS");

            nsBand->Draw("F same");                       // pas (total)
            nsStatLo->Draw("L same");                     // prerusovane ciary (stat)
            nsStatHi->Draw("L same");
            StyleCurve(nsStatLo, col, 1);
            StyleCurve(nsStatHi, col, 1);
            StyleCurve(nsCentral, col, 0);
            nsCentral->Draw("L same");

            TLine* lZero  = new TLine(0, 0,  kShowMax, 0);  lZero->SetLineColor(kBlack); lZero->Draw("same");
            TLine* lPlus2 = new TLine(0, 2,  kShowMax, 2);  lPlus2->SetLineStyle(3);     lPlus2->Draw("same");
            TLine* lMin2  = new TLine(0, -2, kShowMax, -2); lMin2->SetLineStyle(3);      lMin2->Draw("same");
            pad2->RedrawAxis();

            c->cd();
            fOut.cd();
            c->Write();
            gCentral->Write(Form("ModelXBaseline_Central_mT%d", mT));
            csStatLo.modelXBase->Write(Form("ModelXBaseline_StatLo_mT%d", mT));
            csStatHi.modelXBase->Write(Form("ModelXBaseline_StatHi_mT%d", mT));
            csTotLo.modelXBase->Write(Form("ModelXBaseline_TotLo_mT%d", mT));
            csTotHi.modelXBase->Write(Form("ModelXBaseline_TotHi_mT%d", mT));
        }
    }

    //==================== 3) BASELINE naprieč vsetkymi mT binmi ====================
    {
        auto makeVsMT = [&](std::vector<double>& vals) {
            TGraph* g = new TGraph(NumMT);
            for (int i = 0; i < NumMT; i++) g->SetPoint(i, i + 1, vals[i]);
            return g;
        };
        TGraph* gCentralVsMT = makeVsMT(baseCentral);
        TGraph* gStatLoVsMT  = makeVsMT(baseStatLo);
        TGraph* gStatHiVsMT  = makeVsMT(baseStatHi);
        TGraph* gTotLoVsMT   = makeVsMT(baseTotLo);
        TGraph* gTotHiVsMT   = makeVsMT(baseTotHi);

        const int col = kBlack;
        StyleCurve(gCentralVsMT, col, 0);
        StyleCurve(gStatLoVsMT,  col, 1);
        StyleCurve(gStatHiVsMT,  col, 1);
        StyleCurve(gTotLoVsMT,   col, 2);
        StyleCurve(gTotHiVsMT,   col, 2);
        gCentralVsMT->SetMarkerStyle(kFullCircle);
        gCentralVsMT->SetMarkerColor(col);

        TCanvas* cB = new TCanvas("c_baseline_summary", "Baseline pre kazdy mT bin", 900, 650);
        cB->SetGrid();
        cB->SetLeftMargin(0.13);
        cB->cd();

        TMultiGraph* mgB = new TMultiGraph("mg_baseline", "Vyfitovany baseline pre kazdy mT bin;mT bin;baseline");
        mgB->Add(gTotLoVsMT,  "L");
        mgB->Add(gTotHiVsMT,  "L");
        mgB->Add(gStatLoVsMT, "L");
        mgB->Add(gStatHiVsMT, "L");
        mgB->Add(gCentralVsMT, "PL");
        mgB->Draw("A");
        mgB->GetXaxis()->SetLimits(0.5, NumMT + 0.5);
        SetAxisFonts(mgB->GetXaxis(), mgB->GetYaxis());
        cB->Modified();
        cB->Update();

        TLegend* legB = new TLegend(0.50, 0.70, 0.89, 0.89);
        legB->SetBorderSize(0);
        legB->SetFillStyle(0);
        legB->AddEntry(gCentralVsMT, Form("baseline, #epsilon = %.3f", epsCentral), "pl");
        legB->AddEntry(gStatLoVsMT, "stat. uncertainty #epsilon", "l");
        legB->AddEntry(gTotLoVsMT,  "stat. #oplus syst. uncertainty #epsilon", "l");
        legB->Draw();

        fOut.cd();
        cB->Write();
        gCentralVsMT->Write("Baseline_Central_vsMT");
        gStatLoVsMT->Write("Baseline_StatLo_vsMT");
        gStatHiVsMT->Write("Baseline_StatHi_vsMT");
        gTotLoVsMT->Write("Baseline_TotLo_vsMT");
        gTotHiVsMT->Write("Baseline_TotHi_vsMT");
    }

    fOut.Close();
    std::cout << "Hotovo. Vysledok (Model, Model x Baseline, Baseline) je v ROOT subore: "
              << outDir << "/Band_plots.root" << std::endl;
}