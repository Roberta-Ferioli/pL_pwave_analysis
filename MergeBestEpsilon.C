#include <iostream>
#include <vector>
#include <algorithm>

#include "TROOT.h"
#include "TSystem.h"
#include "TSystemDirectory.h"
#include "TSystemFile.h"
#include "TList.h"
#include "TChain.h"
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TProfile.h"
#include "TGraph.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TString.h"

// ---------------------------------------------------------------------------------
// Merges "Chi2Profile_minOverVariations_thisRun" from ALL run directories
// into a single global profile: for each epsilon, it takes the smallest chi2
// from all runs (point-wise minimum).
// ---------------------------------------------------------------------------------
TGraph* BuildGlobalChi2Profile(TH2D*& hChi2MapOut, const char* pattern = "VariationsRandom_Only160FitRange_DimitarRadii")
{
    TGraph* gGlobal = nullptr;
    hChi2MapOut = nullptr;
    int nFound = 0;

    TSystemDirectory dir(".", ".");
    TList* entries = dir.GetListOfFiles();
    if (!entries) {
        std::cerr << "Error: failed to read directory contents." << std::endl;
        return nullptr;
    }

    TIter next(entries);
    TSystemFile* entry;
    while ((entry = (TSystemFile*)next())) {
        TString name = entry->GetName();
        if (!entry->IsDirectory() || !name.Contains(pattern)) continue;

        TString path = name + "/BestEpsilon_summary.root";
        if (gSystem->AccessPathName(path.Data()) != 0) continue;

        TFile* f = TFile::Open(path.Data(), "READ");
        if (!f || f->IsZombie()) continue;

        TGraph* g = dynamic_cast<TGraph*>(f->Get("Chi2Profile_minOverVariations_thisRun"));
        if (g) {
            if (!gGlobal) {
                gGlobal = (TGraph*)g->Clone("Chi2Profile_global");
            } else {
                const int n = std::min(gGlobal->GetN(), g->GetN());
                for (int i = 0; i < n; i++) {
                    double xg, yg, xl, yl;
                    gGlobal->GetPoint(i, xg, yg);
                    g->GetPoint(i, xl, yl);
                    if (yl < yg) gGlobal->SetPoint(i, xg, yl);
                }
            }
            nFound++;
        }

        TH2D* h = dynamic_cast<TH2D*>(f->Get("hChi2Map_thisRun"));
        if (h) {
            if (!hChi2MapOut) { hChi2MapOut = (TH2D*)h->Clone("hChi2Map_global"); hChi2MapOut->SetDirectory(0); }
            else hChi2MapOut->Add(h);
        }
        f->Close();
    }

    std::cout << "Merged chi2 profile from " << nFound << " runs." << std::endl;
    if (!gGlobal) std::cerr << "Warning: no profile 'Chi2Profile_minOverVariations_thisRun' found." << std::endl;
    if (!hChi2MapOut) std::cerr << "Warning: no 'hChi2Map_thisRun' histogram found." << std::endl;
    return gGlobal;
}

// ---------------------------------------------------------------------------------
// Finds the minimum and the uncertainty interval for a given nSigma
// (chi2_min + nSigma^2) from a chi2(epsilon) curve (TGraph) by linear interpolation.
// ---------------------------------------------------------------------------------
struct ProfileResult {
    double epsBest = 0.;
    double chi2Min = 1e99;
    double epsLo   = -1.;
    double epsHi   = -1.;
};

ProfileResult AnalyzeChi2Profile(TGraph* g, double nSigma = 1.0)
{
    ProfileResult res;
    if (!g || g->GetN() < 2) {
        std::cerr << "Error: profile is empty or has less than 2 points." << std::endl;
        return res;
    }

    const int n = g->GetN();
    for (int i = 0; i < n; i++) {
        double x, y;
        g->GetPoint(i, x, y);
        if (y < res.chi2Min) { res.chi2Min = y; res.epsBest = x; }
    }

    const double target = res.chi2Min + nSigma * nSigma;

    for (int i = 0; i < n - 1; i++) {
        double x1, y1, x2, y2;
        g->GetPoint(i, x1, y1);
        g->GetPoint(i + 1, x2, y2);
        if ((y1 - target) * (y2 - target) < 0) {
            const double xCross = x1 + (target - y1) / (y2 - y1) * (x2 - x1);
            if (x2 <= res.epsBest) res.epsLo = xCross;
            if (x1 >= res.epsBest) res.epsHi = xCross;
        }
    }

    std::cout << "epsilon_best = " << res.epsBest << ",  chi2_min = " << res.chi2Min << std::endl;
    std::cout << nSigma << " sigma interval: [" << res.epsLo << ", " << res.epsHi << "]" << std::endl;
    return res;
}

// ---------------------------------------------------------------------------------
// Same as above, but for a TProfile (mean chi2 per epsilon bin). Skips empty bins.
// ---------------------------------------------------------------------------------
ProfileResult AnalyzeMeanChi2Profile(TProfile* p, double nSigma = 1.0)
{
    ProfileResult res;
    if (!p || p->GetNbinsX() < 2) {
        std::cerr << "Error: mean profile is empty or has less than 2 bins." << std::endl;
        return res;
    }

    const int n = p->GetNbinsX();
    std::vector<double> x, y;
    x.reserve(n); y.reserve(n);

    for (int b = 1; b <= n; b++) {
        if (p->GetBinEntries(b) <= 0) continue;
        const double xc = p->GetBinCenter(b);
        const double yc = p->GetBinContent(b);
        x.push_back(xc);
        y.push_back(yc);
        if (yc < res.chi2Min) { res.chi2Min = yc; res.epsBest = xc; }
    }

    if (x.size() < 2) {
        std::cerr << "Error: not enough non-empty bins in mean profile." << std::endl;
        return res;
    }

    const double target = res.chi2Min + nSigma * nSigma;
    for (size_t i = 0; i + 1 < x.size(); i++) {
        if ((y[i] - target) * (y[i + 1] - target) < 0) {
            const double xCross = x[i] + (target - y[i]) / (y[i + 1] - y[i]) * (x[i + 1] - x[i]);
            if (x[i + 1] <= res.epsBest) res.epsLo = xCross;
            if (x[i] >= res.epsBest) res.epsHi = xCross;
        }
    }

    std::cout << "Mean chi2 profile: epsilon_best = " << res.epsBest << ", mean chi2_min = " << res.chi2Min << std::endl;
    std::cout << nSigma << " sigma interval (mean profile): [" << res.epsLo << ", " << res.epsHi << "]" << std::endl;
    return res;
}

// ---------------------------------------------------------------------------------
// MAIN FUNCTION
// ---------------------------------------------------------------------------------
void MergeBestEpsilon(double nSigmaHist = 1.0, double nSigmaProfile = 1.0, double chi2BinWidthTarget = 1.0,
                                   double nSigmaMean = 1.0, double nSigmaMedian = 1.0)
{
    // Pattern pre adresare tejto rodiny variacii (160 fit range)
    const char* kDirPattern = "VariationsRandom_Only160FitRange_DimitarRadii";

    const double epsMin  = 0.00;
    const double epsMax  = 0.50;
    const double epsStep = 0.01;
    const int    nBins   = int(std::round((epsMax - epsMin) / epsStep)) + 1;

    gStyle->SetOptStat(0);
    gROOT->SetBatch(kTRUE);

    //=========================================================================
    // PART A: histogram of "best epsilon of each variation", with sigma-cut
    //=========================================================================
    TChain ch("tVariations");
    ch.Add(Form("%s*_run*/BestEpsilon_summary.root", kDirPattern));
    const Long64_t nEntries = ch.GetEntries();
    std::cout << "Number of variations across all runs: " << nEntries << std::endl;
    if (nEntries == 0) {
        std::cerr << "Error: no data. Are you in the right directory and are the runs complete?" << std::endl;
        return;
    }

    const double chi2AllMin = ch.GetMinimum("chi2Min");
    const double chi2Cut    = chi2AllMin + nSigmaHist * nSigmaHist;
    std::cout << "chi2_all_min (from tVariations) = " << chi2AllMin
               << "  ->  " << nSigmaHist << " sigma cut: chi2Min <= " << chi2Cut << std::endl;

    TH1D* hAll = new TH1D("hAll",
        Form("Best #epsilon (only #chi^{2} #leq #chi^{2}_{min} + %.0f, %.1f#sigma);#epsilon_{best};variations",
             nSigmaHist * nSigmaHist, nSigmaHist),
        nBins, epsMin - 0.5 * epsStep, epsMax + 0.5 * epsStep);
    const TString cut = Form("chi2Min <= %.10f", chi2Cut);
    ch.Draw("epsBest>>hAll", cut.Data(), "goff");

    const Long64_t nPassed = (Long64_t)hAll->GetEntries();
    std::cout << "Variations passing the cut: " << nPassed << " / " << nEntries << std::endl;

    //=========================================================================
    // PART B: default variation (only for drawing the red line)
    //=========================================================================
    double defBestEps = -1.;
    {
        // Najdeme prvy priecinok zodpovedajuci kDirPattern (rovnaky sposob ako
        // v BuildGlobalChi2Profile), a v nom skusime "Default.root", prip. ako
        // zalozny variant "BestEpsilon_summary.root".
        TSystemDirectory dir0(".", ".");
        TList* entries0 = dir0.GetListOfFiles();
        TFile* f0 = nullptr;

        if (entries0) {
            TIter next0(entries0);
            TSystemFile* entry0;
            while ((entry0 = (TSystemFile*)next0())) {
                TString name0 = entry0->GetName();
                if (!entry0->IsDirectory() || !name0.Contains(kDirPattern)) continue;

                TString pathDefault = name0 + "/Default.root";
                TString pathSummary = name0 + "/BestEpsilon_summary.root";

                if (gSystem->AccessPathName(pathDefault.Data()) == 0) {
                    f0 = TFile::Open(pathDefault.Data(), "READ");
                } else if (gSystem->AccessPathName(pathSummary.Data()) == 0) {
                    f0 = TFile::Open(pathSummary.Data(), "READ");
                }

                if (f0 && !f0->IsZombie()) break;
                if (f0) { f0->Close(); f0 = nullptr; }
            }
        }

        if (f0 && !f0->IsZombie()) {
            TGraph* g = dynamic_cast<TGraph*>(f0->Get("Default_Chi2_combined_vs_epsilon"));
            if (g) {
                double bestChi2 = 1e99;
                for (int i = 0; i < g->GetN(); i++) {
                    double x, y;
                    g->GetPoint(i, x, y);
                    if (y < bestChi2) { bestChi2 = y; defBestEps = x; }
                }
            }
            f0->Close();
        }
    }
    if (defBestEps < 0.) std::cerr << "Warning: default variation not found, red line will be missing." << std::endl;

    //=========================================================================
    // PART C: global chi2 profile (minimum over all variations for each epsilon)
    // + global chi2 map, optionally rebinned
    //=========================================================================
    TH2D*   hChi2MapGlobal = nullptr;
    TGraph* gProfile = BuildGlobalChi2Profile(hChi2MapGlobal, kDirPattern);
    ProfileResult prof;
    if (gProfile) {
        gProfile->SetName("Chi2Profile_global");
        gProfile->SetLineColor(kBlack);
        gProfile->SetMarkerColor(kBlack);
        gProfile->SetMarkerStyle(kFullCircle);
        gProfile->SetMarkerSize(0.8);
        gProfile->SetLineWidth(2);
        prof = AnalyzeChi2Profile(gProfile, nSigmaProfile);
    }

    if (hChi2MapGlobal) {
        const Long64_t totalEntries = (Long64_t)hChi2MapGlobal->GetEntries();
        std::cout << "hChi2MapGlobal: " << totalEntries << " entries total ("
                   << (double)totalEntries / nBins << " per epsilon bin)." << std::endl;

        // ---- REBINOVANIE y-osi (chi2) na pozadovanu sirku binu, bez noveho behu ----
        const double chi2BinWidthOrig = hChi2MapGlobal->GetYaxis()->GetBinWidth(1);
        const double ratio  = chi2BinWidthTarget / chi2BinWidthOrig;
        const int    nGroup = (int)std::round(ratio);

        if (nGroup < 1) {
            std::cerr << "Warning: chi2BinWidthTarget (" << chi2BinWidthTarget
                       << ") je mensie nez povodny bin (" << chi2BinWidthOrig
                       << "), rebinovanie preskakujem." << std::endl;
        } else if (std::fabs(nGroup - ratio) > 1e-6) {
            std::cerr << "Warning: chi2BinWidthTarget (" << chi2BinWidthTarget
                       << ") nie je celociselny nasobok povodneho binu (" << chi2BinWidthOrig
                       << "). Pouzivam najblizsie cele cislo skupin = " << nGroup
                       << " -> efektivna sirka = " << nGroup * chi2BinWidthOrig << std::endl;
        }

        if (nGroup > 1) {
            const int nYBinsOrig = hChi2MapGlobal->GetNbinsY();
            if (nYBinsOrig % nGroup != 0)
                std::cerr << "Warning: " << nYBinsOrig << " povodnych y-binov sa nedeli celociselne cez "
                           << nGroup << " -> posledne biny ROOT jednoducho oreze." << std::endl;

            TH2D* hChi2MapRebinned = (TH2D*)hChi2MapGlobal->RebinY(nGroup, "hChi2Map_global_rebinned");
            hChi2MapRebinned->SetDirectory(0);
            std::cout << "Rebinovana mapa: povodny bin " << chi2BinWidthOrig
                       << " -> novy bin " << hChi2MapRebinned->GetYaxis()->GetBinWidth(1)
                       << ",  entries = " << hChi2MapRebinned->GetEntries() << std::endl;

            hChi2MapGlobal = hChi2MapRebinned;
        }
    }

    //=========================================================================
    // PART D: priemer chi2 pre kazde epsilon (z hChi2MapGlobal, uz prip. rebinovanej)
    //=========================================================================
    TProfile* pChi2MeanVsEps = nullptr;
    if (hChi2MapGlobal) {
        pChi2MeanVsEps = hChi2MapGlobal->ProfileX("pChi2MeanVsEps", 1, -1, "s");
        pChi2MeanVsEps->SetDirectory(0);
        pChi2MeanVsEps->SetTitle("Mean #chi^{2} vs #epsilon;#epsilon;mean #chi^{2}");
        pChi2MeanVsEps->SetLineColor(kBlack);
        pChi2MeanVsEps->SetMarkerColor(kBlack);
        pChi2MeanVsEps->SetMarkerStyle(kFullCircle);
        pChi2MeanVsEps->SetMarkerSize(0.8);
        pChi2MeanVsEps->SetLineWidth(2);
    } else {
        std::cerr << "Warning: hChi2MapGlobal neexistuje, priemer chi2 vs epsilon sa nevytvori." << std::endl;
    }

    ProfileResult profMean;
    if (pChi2MeanVsEps) {
        profMean = AnalyzeMeanChi2Profile(pChi2MeanVsEps, nSigmaMean);
    }

    //=========================================================================
    // PART E: median chi2 pre kazde epsilon (z hChi2MapGlobal)
    //=========================================================================
    TGraph* gChi2Median = nullptr;
    if (hChi2MapGlobal) {
        gChi2Median = new TGraph();
        gChi2Median->SetName("gChi2Median");
        int np = 0;

        const int nXBins = hChi2MapGlobal->GetNbinsX();
        for (int bx = 1; bx <= nXBins; bx++) {
            TH1D* hCol = hChi2MapGlobal->ProjectionY(Form("hCol_%d", bx), bx, bx);
            if (hCol->GetEntries() <= 0) { delete hCol; continue; }

            double q = 0.5;
            double medianVal = 0.;
            hCol->GetQuantiles(1, &medianVal, &q);

            gChi2Median->SetPoint(np++, hChi2MapGlobal->GetXaxis()->GetBinCenter(bx), medianVal);
            delete hCol;
        }

        gChi2Median->SetTitle("Median #chi^{2} vs #epsilon;#epsilon;median #chi^{2}");
        gChi2Median->SetLineColor(kBlack);
        gChi2Median->SetMarkerColor(kBlack);
        gChi2Median->SetMarkerStyle(kFullCircle);
        gChi2Median->SetMarkerSize(0.8);
        gChi2Median->SetLineWidth(2);
    }

    ProfileResult profMedian;
    if (gChi2Median && gChi2Median->GetN() >= 2) {
        profMedian = AnalyzeChi2Profile(gChi2Median, nSigmaMedian);
    }

    //=========================================================================
    // PLOT 1: histogram of best epsilons (Part A + B)
    //=========================================================================
    TCanvas* c1 = new TCanvas("c_BestEpsilon_all", "Best epsilon distribution (all runs, chi2 cut)", 900, 650);
    c1->SetGrid();
    c1->SetLeftMargin(0.12);
    hAll->SetFillColor(kAzure - 9);
    hAll->SetLineColor(kAzure + 2);
    hAll->SetLineWidth(2);
    hAll->GetYaxis()->SetTitleOffset(1.3);
    hAll->SetMaximum(1.25 * hAll->GetMaximum());
    hAll->Draw("HIST");

    TLegend* leg1 = new TLegend(0.48, 0.70, 0.89, 0.89);
    leg1->SetBorderSize(0);
    leg1->SetFillStyle(0);
    leg1->AddEntry(hAll, Form("%lld / %lld variations (%.1f#sigma cut)", nPassed, nEntries, nSigmaHist), "f");
    if (defBestEps >= 0.) {
        TLine* lDef = new TLine(defBestEps, 0., defBestEps, hAll->GetMaximum());
        lDef->SetLineColor(kRed);
        lDef->SetLineWidth(2);
        lDef->SetLineStyle(2);
        lDef->Draw("same");
        leg1->AddEntry(lDef, Form("default variation (#epsilon_{best} = %.3f)", defBestEps), "l");
    }
    leg1->Draw();

    //=========================================================================
    // PLOT 2: chi2 vs epsilon profile (minimum over all variations) + sigma band
    //=========================================================================
    TCanvas* c2 = nullptr;
    if (gProfile) {
        c2 = new TCanvas("c_Chi2Profile", "Global chi2 profile vs epsilon", 900, 650);
        c2->SetGrid();
        c2->SetLeftMargin(0.12);
        gProfile->SetTitle("Min #chi^{2} over all random variations, vs #epsilon;#epsilon;#chi^{2}_{min}(#epsilon)");
        gProfile->Draw("ALP");
        c2->Update();

        const double target = prof.chi2Min + nSigmaProfile * nSigmaProfile;
        const double xLo = gProfile->GetPointX(0), xHi = gProfile->GetPointX(gProfile->GetN() - 1);
        const double yLo = gPad->GetUymin(), yHi = gPad->GetUymax();

        TLine* lTarget = new TLine(xLo, target, xHi, target);
        lTarget->SetLineColor(kRed);
        lTarget->SetLineStyle(2);
        lTarget->SetLineWidth(2);
        lTarget->Draw("same");

        TLine* lBest = new TLine(prof.epsBest, yLo, prof.epsBest, yHi);
        lBest->SetLineColor(kBlue);
        lBest->SetLineStyle(3);
        lBest->SetLineWidth(2);
        lBest->Draw("same");

        TLegend* leg2 = new TLegend(0.45, 0.70, 0.89, 0.89);
        leg2->SetBorderSize(0);
        leg2->SetFillStyle(0);
        leg2->AddEntry(gProfile, Form("min #chi^{2} over %lld variations", nEntries), "lp");
        leg2->AddEntry(lBest, Form("#epsilon_{best} = %.3f", prof.epsBest), "l");
        leg2->AddEntry(lTarget, Form("#chi^{2}_{min} + %.0f  (%.1f#sigma)", nSigmaProfile * nSigmaProfile, nSigmaProfile), "l");
        if (prof.epsLo >= 0. && prof.epsHi >= 0.)
            leg2->AddEntry((TObject*)nullptr, Form("interval: [%.3f, %.3f]", prof.epsLo, prof.epsHi), "");
        leg2->Draw();
    }

    //=========================================================================
    // PLOT 3: priemer chi2 vs epsilon, s minimom a +1 ciarou (bez chybovych usecek)
    //=========================================================================
    TCanvas* c3 = nullptr;
    if (pChi2MeanVsEps) {
        c3 = new TCanvas("c_Chi2Mean", "Mean chi2 vs epsilon", 900, 650);
        c3->SetGrid();
        c3->SetLeftMargin(0.12);
        pChi2MeanVsEps->Draw();
        c3->Update();

        const double target = profMean.chi2Min + nSigmaMean * nSigmaMean;
        const double xLo = pChi2MeanVsEps->GetXaxis()->GetXmin();
        const double xHi = pChi2MeanVsEps->GetXaxis()->GetXmax();
        const double yLo = gPad->GetUymin();
        const double yHi = gPad->GetUymax();

        TLine* lTargetMean = new TLine(xLo, target, xHi, target);
        lTargetMean->SetLineColor(kRed);
        lTargetMean->SetLineStyle(2);
        lTargetMean->SetLineWidth(2);
        lTargetMean->Draw("same");

        TLine* lBestMean = new TLine(profMean.epsBest, yLo, profMean.epsBest, yHi);
        lBestMean->SetLineColor(kBlue);
        lBestMean->SetLineStyle(3);
        lBestMean->SetLineWidth(2);
        lBestMean->Draw("same");

        TLegend* leg3 = new TLegend(0.42, 0.68, 0.89, 0.89);
        leg3->SetBorderSize(0);
        leg3->SetFillStyle(0);
        leg3->AddEntry(pChi2MeanVsEps, Form("mean #chi^{2} over %lld variations", nEntries), "l");
        leg3->AddEntry(lBestMean, Form("#epsilon_{best} = %.3f", profMean.epsBest), "l");
        leg3->AddEntry(lTargetMean, Form("mean #chi^{2}_{min} + %.0f  (%.1f#sigma)",
                                          nSigmaMean * nSigmaMean, nSigmaMean), "l");
        if (profMean.epsLo >= 0. && profMean.epsHi >= 0.)
            leg3->AddEntry((TObject*)nullptr, Form("interval: [%.3f, %.3f]", profMean.epsLo, profMean.epsHi), "");
        leg3->Draw();
    }

    //=========================================================================
    // PLOT 4: median chi2 vs epsilon, s minimom a +1 ciarou
    //=========================================================================
    TCanvas* c4 = nullptr;
    if (gChi2Median && gChi2Median->GetN() >= 2) {
        c4 = new TCanvas("c_Chi2Median", "Median chi2 vs epsilon", 900, 650);
        c4->SetGrid();
        c4->SetLeftMargin(0.12);
        gChi2Median->Draw("APL");
        c4->Update();

        const double target = profMedian.chi2Min + nSigmaMedian * nSigmaMedian;
        const double xLo = gChi2Median->GetXaxis()->GetXmin();
        const double xHi = gChi2Median->GetXaxis()->GetXmax();
        const double yLo = gPad->GetUymin();
        const double yHi = gPad->GetUymax();

        TLine* lTargetMedian = new TLine(xLo, target, xHi, target);
        lTargetMedian->SetLineColor(kRed);
        lTargetMedian->SetLineStyle(2);
        lTargetMedian->SetLineWidth(2);
        lTargetMedian->Draw("same");

        TLine* lBestMedian = new TLine(profMedian.epsBest, yLo, profMedian.epsBest, yHi);
        lBestMedian->SetLineColor(kBlue);
        lBestMedian->SetLineStyle(3);
        lBestMedian->SetLineWidth(2);
        lBestMedian->Draw("same");

        TLegend* leg4 = new TLegend(0.42, 0.68, 0.89, 0.89);
        leg4->SetBorderSize(0);
        leg4->SetFillStyle(0);
        leg4->AddEntry(gChi2Median, Form("median #chi^{2} over %lld variations", nEntries), "lp");
        leg4->AddEntry(lBestMedian, Form("#epsilon_{best} = %.3f", profMedian.epsBest), "l");
        leg4->AddEntry(lTargetMedian, Form("median #chi^{2}_{min} + %.0f  (%.1f#sigma)",
                                            nSigmaMedian * nSigmaMedian, nSigmaMedian), "l");
        if (profMedian.epsLo >= 0. && profMedian.epsHi >= 0.)
            leg4->AddEntry((TObject*)nullptr, Form("interval: [%.3f, %.3f]", profMedian.epsLo, profMedian.epsHi), "");
        leg4->Draw();
    }

    //=========================================================================
    // SAVING
    //=========================================================================
    TFile fOut(Form("%s_all.root", kDirPattern), "RECREATE");
    fOut.cd();
    if (hChi2MapGlobal) hChi2MapGlobal->Write();
    hAll->Write();
    c1->Write();
    if (gProfile) gProfile->Write();
    if (c2) c2->Write();
    if (pChi2MeanVsEps) pChi2MeanVsEps->Write();
    if (c3) c3->Write();
    if (gChi2Median) gChi2Median->Write();
    if (c4) c4->Write();
    fOut.Close();

    std::cout << "----------------------------------------" << std::endl;
    std::cout << "Default variation: eps_best = " << defBestEps << std::endl;
    std::cout << "Cut runs (histogram): mean eps_best = " << hAll->GetMean()
               << ", RMS = " << hAll->GetRMS() << std::endl;
    if (gProfile) {
        std::cout << "Global profile (min): eps_best = " << prof.epsBest
                   << ", " << nSigmaProfile << " sigma interval = [" << prof.epsLo << ", " << prof.epsHi << "]" << std::endl;
    }
    if (pChi2MeanVsEps) {
        std::cout << "Mean chi2 profile: eps_best = " << profMean.epsBest
                   << ", " << nSigmaMean << " sigma interval = ["
                   << profMean.epsLo << ", " << profMean.epsHi << "]" << std::endl;
    }
    if (gChi2Median && gChi2Median->GetN() >= 2) {
        std::cout << "Median chi2 profile: eps_best = " << profMedian.epsBest
                   << ", " << nSigmaMedian << " sigma interval = ["
                   << profMedian.epsLo << ", " << profMedian.epsHi << "]" << std::endl;
    }
    std::cout << "Saved to: " << Form("%s_all.root", kDirPattern) << std::endl;
}