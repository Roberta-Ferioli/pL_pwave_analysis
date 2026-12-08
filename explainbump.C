R__LOAD_LIBRARY(/home/laci/Plocha/Fyzika/Kody/Bachelor_thesis_proton_lambda_Usmani/DLM/install/lib/libCATS.so)
R__ADD_INCLUDE_PATH(/home/laci/Plocha/Fyzika/Kody/Bachelor_thesis_proton_lambda_Usmani/DLM/install/include)
R__ADD_INCLUDE_PATH(/home/laci/Plocha/Fyzika/Kody/Bachelor_thesis_proton_lambda_Usmani/DLM/DLM_FemtoTools)
R__ADD_INCLUDE_PATH(/home/laci/Plocha/Fyzika/Kody/Bachelor_thesis_proton_lambda_Usmani/DLM/DLM_RootTools)

#include "CATS.h"
#include "DLM_Ck.h"
#include "DLM_CkDecomposition.h"
#include "CommonAnaFunctions.h"
#include "TFile.h"
#include "TH1.h"
#include "TH2.h"
#include "TGraph.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLine.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TString.h"
#include "TROOT.h"
#include <iostream>
#include <cmath>
#include <vector>

//================================================================
// Normalizacia histogramu na danom k* intervale
//================================================================
void NormalizeHist(TH1* hist, double kmin, double kmax) {
    int binMin = hist->FindBin(kmin);
    int binMax = hist->FindBin(kmax);
    double integral = hist->Integral(binMin, binMax, "width");
    if (integral != 0) {
        hist->Scale(1.0 / integral);
    }
}

void explainbump() {

    // Batch mod - ziadne okno sa nevykresli, vsetko sa iba uklada do root suboru
    gROOT->SetBatch(kTRUE);

    //============================================================
    // 1) NACITANIE VSTUPNYCH SUBOROV
    //============================================================
    TString path = "/home/laci/Plocha/Fyzika/Kody/Bachelor_thesis_proton_lambda_Usmani/";
    TString fileOutputName = path + "fOutput.root";
    TString fileFinalName  = path + "ME_pL_for_the_PS.root";

    TFile* fOut   = TFile::Open(fileOutputName, "READ");
    TFile* fFinal = TFile::Open(fileFinalName, "READ");
    if (!fOut || fOut->IsZombie() || !fFinal || fFinal->IsZombie()) {
        std::cout << "Nepodarilo sa otvorit vstupne subory!" << std::endl;
        return;
    }

    // ---------- smearing/resolution matica pre genuine p-Lambda ----------
    TH2F* hSmearingMatrix = dynamic_cast<TH2F*>(fOut->Get("h_RESO_pL_MeV"));
    if (!hSmearingMatrix) {
        std::cerr << "Error: h_RESO_pL_MeV nenajdeny v subore!" << std::endl;
        fOut->Close(); fFinal->Close();
        return;
    }

    // ---------- decay (feeddown) smearing matice ----------
    TFile* fileDecay = TFile::Open(path + "CernBox/CernBox/DecaySmear/Decay_matrices_2020.root");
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
    // Poznamka: samostatna matica pre p-Xi0 nie je k dispozicii -> pouzivame hRes_pL_pXim pre OBE (Xi-, Xi0).

    // ---------- ME (celkove) - normalizovana KOPIA ----------
    TH1* hME_raw = (TH1*)fFinal->Get("hMEmultFinal_SUM");
    if (!hME_raw) { std::cout << "hMEmultFinal_SUM nenajdeny" << std::endl; return; }
    TH1* hME_norm = (TH1*)hME_raw->Clone("hME_norm");
    NormalizeHist(hME_norm, hME_norm->GetXaxis()->GetXmin(), 995);

    // ---------- mT-zavisle vahy c_i ----------
    const int nmT = 6;
    double coef[nmT] = {0.1160, 0.1051, 0.1094, 0.1176, 0.0000, 0.5519};

    // ---------- experimentalne C_i a ME_i pre kazdy mT bin ----------
    TH1* hC[nmT];
    TH1* hMEi_raw[nmT];
    TH1* hMEi_norm[nmT];

    for (int i = 0; i < nmT; i++) {
        hC[i]       = (TH1*)fOut->Get(Form("hReb_mT%d", i + 1));
        hMEi_raw[i] = (TH1*)fOut->Get(Form("hMixedEvent_mT%d", i + 1));

        if (!hC[i] || !hMEi_raw[i]) {
            std::cout << "Chyba histogram pre mT" << i + 1 << std::endl;
            return;
        }

        hMEi_norm[i] = (TH1*)hMEi_raw[i]->Clone(Form("hMixedEvent_mT%d_norm", i + 1));
        NormalizeHist(hMEi_norm[i], hMEi_norm[i]->GetXaxis()->GetXmin(), hMEi_norm[i]->GetXaxis()->GetXmax());
    }

    int nBinsC   = hC[0]->GetNbinsX();
    double kMin  = hC[0]->GetXaxis()->GetXmin();
    double kMax  = hC[0]->GetXaxis()->GetXmax();
    const unsigned NumMomBins = (unsigned)nBinsC;

    //============================================================
    // 2) EXPERIMENTALNA KOMBINACIA (nezmenene)
    //============================================================
    TH1* hCfinal = (TH1*)hC[0]->Clone("hC_final_exp");
    hCfinal->Reset("ICES");
    hCfinal->SetTitle("C_{exp}(k*) = #sum_{i} c_{i} #upoint [ME_{i,norm}(k*)/ME_{norm}(k*)] #upoint C_{i}(k*)");

    for (int b = 1; b <= nBinsC; b++) {
        double kstar = hC[0]->GetXaxis()->GetBinCenter(b);
        double weightedSum = 0., weightedErr2 = 0.;
        int binMEnorm = hME_norm->FindBin(kstar);
        double MEnormVal = hME_norm->GetBinContent(binMEnorm);

        for (int i = 0; i < nmT; i++) {
            int binMEi = hMEi_norm[i]->FindBin(kstar);
            double MEiNormVal = hMEi_norm[i]->GetBinContent(binMEi);
            double ratio = (MEnormVal != 0) ? (MEiNormVal / MEnormVal) : 0.;
            double w = ratio * coef[i];
            double Cval = hC[i]->GetBinContent(b);
            double Cerr = hC[i]->GetBinError(b);
            weightedSum  += w * Cval;
            weightedErr2 += w * w * Cerr * Cerr;
        }
        hCfinal->SetBinContent(b, weightedSum);
        hCfinal->SetBinError(b, std::sqrt(weightedErr2));
    }

    //============================================================
    // 3) TEORETICKY MODEL cez DLM_CkDecomposition
    //    (genuine + feeddown + flat + fake sa kombinuju a smearuju
    //     PRIAMO vnutri DLM_CkDecomposition, nie rucne)
    //============================================================

    // ---------- lambda parametre (lambda_pSigma0 FIXNA na centralnu hodnotu) ----------
    const double lambdaSigma0Default = 0.154;
    const double lamXim  = 0.085;
    const double lamXi0  = 0.085;
    const double lamFlat = 0.169;
    const double lamFake = 0.046;
    // lambda pre genuine (theoreticalCF) je implicitne 1 - sum(ostatnych) vnutri DLM_CkDecomposition

    // ---------- stredne hodnoty core radius pre kazdy mT bin [fm] ----------
    const double SourceSizes_core[nmT] = {1.1864, 1.1256, 1.1184, 1.0292, 0.9157, 0.68732};

    DLM_CommonAnaFunctions AnalysisObject;
    AnalysisObject.SetCatsFilesFolder(path + "CernBox/CernBox");

    // ---------- residualne korelacie (nezavisle od mT), zabalene ako DLM_CkDecomposition ----------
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

    // ---------- genuine p-Lambda, zvlast pre kazdy mT bin, zabalene do DLM_CkDecomposition ----------
    CATS*                 Kitty_mT[nmT];
    DLM_Ck*               Ck_pL_mT[nmT];
    DLM_CkDecomposition*  CkDec_pL_mT[nmT];

    for (int i = 0; i < nmT; i++) {
        double radius = SourceSizes_core[i];

        Kitty_mT[i] = new CATS();
        Kitty_mT[i]->SetUsmaniEpsilon(0.25);
        Kitty_mT[i]->SetMomBins(NumMomBins, kMin, kMax);
        Kitty_mT[i]->SetAnaSource(0, radius);
        AnalysisObject.SetUpCats_pL(*Kitty_mT[i], "UsmaniPwaves", "McGauss_ResoTM", 0, 202);
        Kitty_mT[i]->SetNotifications(CATS::nError);
        Kitty_mT[i]->KillTheCat();

        Ck_pL_mT[i] = new DLM_Ck(Kitty_mT[i]->GetNumSourcePars(), 0, *Kitty_mT[i]);
        Ck_pL_mT[i]->Update();

        // presne ta istá struktura ako v referencnom kode, len s hlavnou genuine krivkou pre tento mT bin
        CkDec_pL_mT[i] = new DLM_CkDecomposition(Form("theoreticalCF_decomposed_mT%d", i + 1),
                                                  5, *Ck_pL_mT[i], hSmearingMatrix);

        CkDec_pL_mT[i]->AddContribution(1, lamXim,              DLM_CkDecomposition::cFeedDown, &CkDec_pXim, hRes_pL_pXim);
        CkDec_pL_mT[i]->AddContribution(2, lamXi0,              DLM_CkDecomposition::cFeedDown, &CkDec_pXi0, hRes_pL_pXim);
        CkDec_pL_mT[i]->AddContribution(3, lambdaSigma0Default, DLM_CkDecomposition::cFeedDown, &CkDec_pS0,  hRes_pL_pSigma);
        CkDec_pL_mT[i]->AddContribution(0, lamFlat,             DLM_CkDecomposition::cFeedDown);
        CkDec_pL_mT[i]->AddContribution(4, lamFake,             DLM_CkDecomposition::cFake);
        CkDec_pL_mT[i]->Update();

        // fazovy priestor = mixed-event histogram PRE TENTO mT bin (nie externy subor)
        TH1F* hPhaseSpace_mT = dynamic_cast<TH1F*>(hMEi_raw[i]);
        if (hPhaseSpace_mT) {
            CkDec_pL_mT[i]->AddPhaseSpace(hPhaseSpace_mT);
            CkDec_pL_mT[i]->AddPhaseSpace(1, hPhaseSpace_mT);
            CkDec_pL_mT[i]->AddPhaseSpace(2, hPhaseSpace_mT);
            CkDec_pL_mT[i]->AddPhaseSpace(3, hPhaseSpace_mT);
            CkDec_pL_mT[i]->Update();
        } else {
            std::cerr << "Upozornenie: hMixedEvent_mT" << i + 1
                       << " sa nepodarilo pretypovat na TH1F -> AddPhaseSpace preskoceny pre tento mT bin." << std::endl;
        }
    }

    //------------------------------------------------------------
    // Funkcia C_model(k*) = sum_i c_i*(ME_i/ME)(k*) * CkDec_pL_mT[i].EvalCk(k*)
    // (genuine+feeddown+flat+fake uz je skombinovane a smearnute vnutri EvalCk)
    //------------------------------------------------------------
    auto EvalModel = [&](double kstar) -> double {
        int binMEnorm = hME_norm->FindBin(kstar);
        double MEnormVal = hME_norm->GetBinContent(binMEnorm);
        double Cmodel = 0.;
        for (int i = 0; i < nmT; i++) {
            int binMEi = hMEi_norm[i]->FindBin(kstar);
            double MEiNormVal = hMEi_norm[i]->GetBinContent(binMEi);
            double ratio_i = (MEnormVal != 0) ? (MEiNormVal / MEnormVal) : 0.;
            Cmodel += coef[i] * ratio_i * CkDec_pL_mT[i]->EvalCk(kstar);
        }
        return Cmodel;
    };

    //------------------------------------------------------------
    // MODEL ako KRIVKA (TGraph, ziadne chybove usecky), nativne CATS k* body, "surova" normalizacia
    //------------------------------------------------------------
    TGraph* gModel = new TGraph();
    gModel->SetName("gCfinal_model");
    gModel->SetTitle("C_{model}(k*)");
    for (unsigned u = 0; u < NumMomBins; u++) {
        const double kstar = Kitty_mT[0]->GetMomentum(u);
        if (kstar < kMin || kstar > kMax) continue;
        gModel->SetPoint(gModel->GetN(), kstar, EvalModel(kstar));
    }
    gModel->SetLineColor(kGray + 2);
    gModel->SetLineStyle(2);
    gModel->SetLineWidth(2);
    gModel->SetMarkerSize(0);

    // diagnosticke krivky modelu pre kazdy mT bin (tiez ako TGraph, bez chyb)
    TGraph* gModel_mT[nmT];
    for (int i = 0; i < nmT; i++) {
        gModel_mT[i] = new TGraph();
        gModel_mT[i]->SetName(Form("gCmodel_mT%d", i + 1));
        for (unsigned u = 0; u < NumMomBins; u++) {
            const double kstar = Kitty_mT[i]->GetMomentum(u);
            if (kstar < kMin || kstar > kMax) continue;
            gModel_mT[i]->SetPoint(gModel_mT[i]->GetN(), kstar, CkDec_pL_mT[i]->EvalCk(kstar));
        }
    }

    //------------------------------------------------------------
    // POL0 FIT: baseline-normalizacia modelu na data, fitovane v rozsahu 0 - 200 MeV/c
    // (tvar krivky je pevny z EvalModel, fituje sa len multiplikativna konstanta "baseline")
    //------------------------------------------------------------
    const double fitMaxPol0 = 200.;
    TF1* fitPol0 = new TF1("fitPol0",
        [&](double* x, double* par) { return par[0] * EvalModel(x[0]); },
        kMin, fitMaxPol0, 1);
    fitPol0->SetParName(0, "baseline");
    fitPol0->SetParameter(0, 1.0);

    hCfinal->Fit(fitPol0, "RMQ", "", kMin, fitMaxPol0);

    const double baseline    = fitPol0->GetParameter(0);
    const double baselineErr = fitPol0->GetParError(0);
    const double chi2Pol0    = fitPol0->GetChisquare();
    const int    ndfPol0     = fitPol0->GetNDF();

    std::cout << "Pol0 fit modelu na data (0-" << fitMaxPol0 << " MeV/c): baseline = "
               << baseline << " +/- " << baselineErr
               << "   chi2/NDF = " << chi2Pol0 << "/" << ndfPol0 << std::endl;

    // baseline-skalovana model krivka cez cely rozsah (na vizualne porovnanie)
    TGraph* gModelFitted = new TGraph();
    gModelFitted->SetName("gCfinal_model_pol0fit");
    gModelFitted->SetTitle(Form("baseline #upoint C_{model}(k*), baseline = %.4f", baseline));
    for (unsigned u = 0; u < NumMomBins; u++) {
        const double kstar = Kitty_mT[0]->GetMomentum(u);
        if (kstar < kMin || kstar > kMax) continue;
        gModelFitted->SetPoint(gModelFitted->GetN(), kstar, baseline * EvalModel(kstar));
    }
    gModelFitted->SetLineColor(kRed + 1);
    gModelFitted->SetLineWidth(2);
    gModelFitted->SetMarkerSize(0);

    //------------------------------------------------------------
    // n_sigma medzi experimentom a BASELINE-FITOVANYM modelom, na binningu experimentalnych dat
    //------------------------------------------------------------
    TH1F* hNsigma = (TH1F*)hCfinal->Clone("hNsigma_exp_vs_model");
    hNsigma->Reset("ICES");
    hNsigma->GetListOfFunctions()->Clear(); // odstrani zdedeny TF1 (fitPol0) zdedeny z Clone(), nech sa nekresli v n_sigma pade
    hNsigma->SetTitle("");
    for (int b = 1; b <= nBinsC; b++) {
        double kstar   = hCfinal->GetXaxis()->GetBinCenter(b);
        double dataVal = hCfinal->GetBinContent(b);
        double dataErr = hCfinal->GetBinError(b);
        double modelVal = baseline * EvalModel(kstar);
        double nSig = (dataErr > 0) ? (dataVal - modelVal) / dataErr : 0.;
        hNsigma->SetBinContent(b, nSig);
        hNsigma->SetBinError(b, 0.);
    }

    //============================================================
    // 4) CANVAS S POROVNANIM (hore C(k*), dole n_sigma) - iba do suboru
    //============================================================
    TCanvas* cCompare = new TCanvas("cCompare", "Experiment vs Model", 900, 800);

    TPad* padTop = new TPad("padTop", "padTop", 0.0, 0.30, 1.0, 1.0);
    padTop->SetBottomMargin(0.02);
    padTop->Draw();
    TPad* padBot = new TPad("padBot", "padBot", 0.0, 0.0, 1.0, 0.30);
    padBot->SetTopMargin(0.02);
    padBot->SetBottomMargin(0.35);
    padBot->Draw();

    padTop->cd();
    hCfinal->SetLineColor(kBlack);
    hCfinal->SetMarkerStyle(20);
    hCfinal->SetMarkerColor(kBlack);
    hCfinal->SetTitle("Porovnanie experimentu a modelu");
    hCfinal->GetXaxis()->SetLabelSize(0);
    hCfinal->GetXaxis()->SetTitle("");
    hCfinal->GetYaxis()->SetTitle("C(k*)");
    hCfinal->Draw("PE");
    gModel->Draw("L SAME");
    gModelFitted->Draw("L SAME");

    TLine* lFitMax = new TLine(fitMaxPol0, hCfinal->GetMinimum(), fitMaxPol0, hCfinal->GetMaximum());
    lFitMax->SetLineStyle(3);
    lFitMax->SetLineColor(kGray + 1);
    lFitMax->Draw("same");

    TLegend* leg = new TLegend(0.47, 0.62, 0.88, 0.88);
    leg->AddEntry(hCfinal,      "Experimentalne C(k*)", "pe");
    leg->AddEntry(gModel,       "Model C(k*) (bez baseline)", "l");
    leg->AddEntry(gModelFitted, Form("Model, pol0 fit 0-%.0f MeV/c", fitMaxPol0), "l");
    leg->Draw();

    TLatex lat;
    lat.SetNDC();
    lat.SetTextSize(0.035);
    lat.DrawLatex(0.47, 0.57, Form("baseline = %.4f #pm %.4f", baseline, baselineErr));
    lat.DrawLatex(0.47, 0.52, Form("#chi^{2}/NDF = %.1f / %d", chi2Pol0, ndfPol0));

    padBot->cd();
    hNsigma->GetYaxis()->SetTitle("n_{#sigma}");
    hNsigma->GetXaxis()->SetTitle("k* (MeV/c)");
    hNsigma->GetYaxis()->SetNdivisions(505);
    hNsigma->GetYaxis()->SetTitleSize(0.10);
    hNsigma->GetYaxis()->SetLabelSize(0.09);
    hNsigma->GetYaxis()->SetTitleOffset(0.5);
    hNsigma->GetXaxis()->SetTitleSize(0.10);
    hNsigma->GetXaxis()->SetLabelSize(0.09);
    hNsigma->SetMinimum(-5.);
    hNsigma->SetMaximum(5.);
    hNsigma->SetLineColor(kBlack);
    hNsigma->SetLineWidth(2);
    hNsigma->SetMarkerSize(0);
    hNsigma->Draw("L");

    TLine* lZero = new TLine(kMin, 0., kMax, 0.);
    lZero->SetLineColor(kGray + 2);
    lZero->Draw("same");
    TLine* lPlus2 = new TLine(kMin, 2., kMax, 2.);
    lPlus2->SetLineStyle(2);
    lPlus2->Draw("same");
    TLine* lMin2 = new TLine(kMin, -2., kMax, -2.);
    lMin2->SetLineStyle(2);
    lMin2->Draw("same");
    TLine* lFitMaxBot = new TLine(fitMaxPol0, -5., fitMaxPol0, 5.);
    lFitMaxBot->SetLineStyle(3);
    lFitMaxBot->SetLineColor(kGray + 1);
    lFitMaxBot->Draw("same");

    //============================================================
    // 5) ULOZENIE (histogramy + krivky + fit + canvas s porovnanim do jedneho root suboru)
    //============================================================
    TFile* fRes = new TFile(path + "CorrelationFunction_result.root", "RECREATE");
    hCfinal->Write();
    gModel->Write();
    gModelFitted->Write();
    fitPol0->Write();
    hNsigma->Write();
    hME_raw->Write();
    hME_norm->Write();
    for (int i = 0; i < nmT; i++) {
        hMEi_raw[i]->Write();
        hMEi_norm[i]->Write();
        gModel_mT[i]->Write();
    }
    cCompare->Write();
    fRes->Close();

    fOut->Close();
    fFinal->Close();
    fileDecay->Close();

    std::cout << "Hotovo -> CorrelationFunction_result.root (experiment + model krivka + pol0 fit (0-" << fitMaxPol0
               << " MeV/c) + n_sigma panel)." << std::endl;
}