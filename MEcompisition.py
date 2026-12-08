from ROOT import TFile, TCanvas, TPaveText,TGraph, TGraphErrors, TLegend, TH1D
from ROOT import RooCrystalBall, RooRealVar, RooArgList, RooDataHist, RooFit, RooAddPdf, RooGaussian,RooHistPdf, RooArgSet
from ROOT import kRed, kBlue, kGreen, kBlack, kOrange,kAzure, kMagenta,kViolet
import numpy as np
import pandas as pd

def load_data():
    infile_tot_ME="/home/feriorob/data/pLambda_pwave/ME_pL_for_the_PS.root"
    infile_mt_ME="/home/feriorob/data/pLambda_pwave/fOutput.root"
    
    f_tot=TFile(infile_tot_ME)
    f_mt=TFile(infile_mt_ME)
    h_totME = f_tot.Get("hMEmultFinal_SUM")
    h_mt1= f_mt.Get("hMixedEvent_mT1")
    h_mt2= f_mt.Get("hMixedEvent_mT2")
    h_mt3= f_mt.Get("hMixedEvent_mT3")
    h_mt4= f_mt.Get("hMixedEvent_mT4")
    h_mt5= f_mt.Get("hMixedEvent_mT5")
    h_mt6= f_mt.Get("hMixedEvent_mT6")
    
    for h in [h_totME,h_mt1,h_mt2,h_mt3,h_mt4,h_mt5,h_mt6]:
        h.SetDirectory(0)
    f_tot.Close()
    f_mt.Close()
    
    return h_totME, h_mt1,h_mt2,h_mt3,h_mt4,h_mt5,h_mt6


def resample(h,ref,name):
    hn=TH1D(name,name,ref.GetNbinsX(),ref.GetXaxis().GetXmin(),ref.GetXaxis().GetXmax())
    hn.Sumw2()
    for i in range(1,ref.GetNbinsX()+1):
        j=h.GetXaxis().FindBin(ref.GetXaxis().GetBinCenter(i))
        if 1<=j<=h.GetNbinsX():
            hn.SetBinContent(i,h.GetBinContent(j))
            hn.SetBinError(i,h.GetBinError(j))
    return hn


def FitMEDeco(hTot,h1,h2,h3,h4,h5,h6):
    hTot=resample(hTot,h1,"hTot_c")
    x=RooRealVar("kstar","k*",0.0,1000.0)
    histoTot=RooDataHist("histoTot","histoTot",RooArgList(x),hTot)
    histo1=RooDataHist("histo1","histo1",RooArgList(x),h1)
    histo2=RooDataHist("histo2","histo2",RooArgList(x),h2)
    histo3=RooDataHist("histo3","histo3",RooArgList(x),h3)
    histo4=RooDataHist("histo4","histo4",RooArgList(x),h4)
    histo5=RooDataHist("histo5","histo5",RooArgList(x),h5)
    histo6=RooDataHist("histo6","histo6",RooArgList(x),h6)
    
    h1pdf=RooHistPdf("h1pdf","h1pdf",RooArgSet(x),histo1)
    h2pdf=RooHistPdf("h2pdf","h2pdf",RooArgSet(x),histo2)
    h3pdf=RooHistPdf("h3pdf","h3pdf",RooArgSet(x),histo3)
    h4pdf=RooHistPdf("h4pdf","h4pdf",RooArgSet(x),histo4)
    h5pdf=RooHistPdf("h5pdf","h5pdf",RooArgSet(x),histo5)
    h6pdf=RooHistPdf("h6pdf","h6pdf",RooArgSet(x),histo6)

    fr1=RooRealVar("fraction1","fraction1",0.1,0.0,1.0)
    fr2=RooRealVar("fraction2","fraction2",0.1,0.0,1.0)
    fr3=RooRealVar("fraction3","fraction3",0.1,0.0,1.0)
    fr4=RooRealVar("fraction4","fraction4",0.1,0.0,1.0)
    fr5=RooRealVar("fraction5","fraction5",0.1,0.0,1.0)

    modelTot=RooAddPdf("modelTot","modelTot",[h1pdf,h2pdf,h3pdf,h4pdf,h5pdf,h6pdf],[fr1,fr2,fr3,fr4,fr5])
    modelTot.fitTo(histoTot,PrintLevel=-1,SumW2Error=True)
    
    titlelable = "Fit of the total ME with the sum of the 6 mT bins"
    xframe = x.frame(Title=titlelable)
    histoTot.plotOn(xframe,RooFit.Name("Total ME"))
    modelTot.plotOn(xframe,RooFit.Name("Fit of the total ME"),RooFit.LineColor(kRed),RooFit.LineWidth(2))
    modelTot.plotOn(xframe,RooFit.Name("mt1"),RooFit.LineColor(kBlue),RooFit.LineWidth(2),RooFit.Components("h1pdf"),RooFit.LineStyle(2))
    modelTot.plotOn(xframe,RooFit.Name("mt2"),RooFit.LineColor(kGreen),RooFit.LineWidth(2),RooFit.Components("h2pdf"),RooFit.LineStyle(2))
    modelTot.plotOn(xframe,RooFit.Name("mt3"),RooFit.LineColor(kOrange),RooFit.LineWidth(2),RooFit.Components("h3pdf"),RooFit.LineStyle(2))
    modelTot.plotOn(xframe,RooFit.Name("mt4"),RooFit.LineColor(kViolet+6),RooFit.LineWidth(2),RooFit.Components("h4pdf"),RooFit.LineStyle(2))
    modelTot.plotOn(xframe,RooFit.Name("mt5"),RooFit.LineColor(kAzure+6),RooFit.LineWidth(2),RooFit.Components("h5pdf"),RooFit.LineStyle(2))
    modelTot.plotOn(xframe,RooFit.Name("mt6"),RooFit.LineColor(kMagenta),RooFit.LineWidth(2),RooFit.Components("h6pdf"),RooFit.LineStyle(2))
    modelTot.paramOn(xframe,RooFit.Layout(0.6,0.9,0.9))
    
    outFile = TFile("/home/feriorob/pL_pwave_analysis/ME_decomposition_fit.root","Recreate")
    outFile.cd()
    
    canvas= TCanvas(titlelable, titlelable, 800, 600)
    canvas.cd()
    xframe.Draw("same")
    xframe.GetXaxis().SetTitle("k* (GeV/c)")
    xframe.GetYaxis().SetTitle("Counts")
    leg=TLegend(0.15,0.55,0.45,0.88)
    leg.AddEntry(xframe.findObject("Total ME"),"Total ME","lep")
    leg.AddEntry(xframe.findObject("Fit of the total ME"),"Fit of the total ME","l")
    for i in range(1,7):
        leg.AddEntry(xframe.findObject(f"mt{i}"),f"mT{i}","l")
    leg.Draw()
    canvas.Write()
    
    outFile.Close()
    

if __name__=='__main__':
    print("Starting the analysis of the ME decomposition")
    h_totME, h_mt1,h_mt2,h_mt3,h_mt4,h_mt5,h_mt6=load_data()
    FitMEDeco(h_totME, h_mt1,h_mt2,h_mt3,h_mt4,h_mt5,h_mt6)
    print("Analysis completed and results saved in the output file.")
    
