#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TCanvas.h>
#include <TString.h>
#include <TStyle.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMatrixD.h>

#include <iostream>
#include <vector>
#include <algorithm>
#include <cmath>
#include <TColor.h>

R__LOAD_LIBRARY(/home/isakov/RooUnfold/build/libRooUnfold.so)

#include "RooUnfoldResponse.h"
#include "RooUnfoldBayes.h"

#include "RooUnfoldSvd.h"

struct centr
{
    centr(int C1, int C2) : c1(C1), c2(C2) {}
    int c1;
    int c2;
};


TH1D* rebin1D(const TH1* hIn, const std::vector<double>& bins, const TString& newName) {
    int nBins = bins.size() - 1;
    TH1D* hOut = new TH1D(newName, hIn->GetTitle(), nBins, bins.data());
    hOut->SetDirectory(nullptr);
    hOut->Sumw2();

    for (int i = 1; i <= hIn->GetNbinsX(); ++i) {
        double center = hIn->GetBinCenter(i);
        double content = hIn->GetBinContent(i);
        double error = hIn->GetBinError(i);

        int outBin = hOut->FindBin(center);
        if (outBin >= 1 && outBin <= nBins) {
            double oldContent = hOut->GetBinContent(outBin);
            double oldErr2 = hOut->GetBinError(outBin) * hOut->GetBinError(outBin);
            hOut->SetBinContent(outBin, oldContent + content);
            hOut->SetBinError(outBin, std::sqrt(oldErr2 + error * error));
        }
    }
    return hOut;
}


TH2D* rebin2D(const TH2* hIn, const std::vector<double>& xBins, const std::vector<double>& yBins, const TString& newName) {
    int nBinsX = xBins.size() - 1;
    int nBinsY = yBins.size() - 1;
    TH2D* hOut = new TH2D(newName, hIn->GetTitle(), nBinsX, xBins.data(), nBinsY, yBins.data());
    hOut->SetDirectory(nullptr);
    hOut->Sumw2();

    for (int ix = 1; ix <= hIn->GetNbinsX(); ++ix) {
        double xCenter = hIn->GetXaxis()->GetBinCenter(ix);
        for (int iy = 1; iy <= hIn->GetNbinsY(); ++iy) {
            double yCenter = hIn->GetYaxis()->GetBinCenter(iy);
            double content = hIn->GetBinContent(ix, iy);
            double error = hIn->GetBinError(ix, iy);

            int outX = hOut->GetXaxis()->FindBin(xCenter);
            int outY = hOut->GetYaxis()->FindBin(yCenter);

            if (outX >= 1 && outX <= nBinsX && outY >= 1 && outY <= nBinsY) {
                double oldContent = hOut->GetBinContent(outX, outY);
                double oldErr2 = hOut->GetBinError(outX, outY) * hOut->GetBinError(outX, outY);
                hOut->SetBinContent(outX, outY, oldContent + content);
                hOut->SetBinError(outX, outY, std::sqrt(oldErr2 + error * error));
            }
        }
    }
    return hOut;
}


TH2D* getPearsonMatrix(const TMatrixD& cov, const std::vector<double>& bins, const TString& name, const TString& title) {
    int nBins = bins.size() - 1;
    TH2D* hCorr = new TH2D(name, title, nBins, bins.data(), nBins, bins.data());
    hCorr->SetDirectory(nullptr);

    for (int i = 0; i < nBins; ++i) {
        double varI = cov(i, i);
        for (int j = 0; j < nBins; ++j) {
            double varJ = cov(j, j);
            double covIJ = cov(i, j);

            double corr = 0.0;
            if (varI > 0.0 && varJ > 0.0) {
                corr = covIJ / std::sqrt(varI * varJ);
            }
            
            // TH2D biny jsou indexované od 1
            hCorr->SetBinContent(i + 1, j + 1, corr);
        }
    }
    return hCorr;
}


// Vypočítá relativní odchylku z jedné variace: (valVar - valDef) / valDef
TH1D* getRelSysSingle(const TH1D* hDef, const TH1D* hVar, const TString& name, const TString& title) {
    TH1D* hSys = (TH1D*) hDef->Clone(name);
    hSys->Reset();
    hSys->SetTitle(title + ";p_{T,part} (GeV/c);Relative uncertainty");

    if (!hVar) return hSys;

    for (int b = 1; b <= hDef->GetNbinsX(); ++b) {
        double valDef = hDef->GetBinContent(b);
        if (valDef <= 0) continue;

        double valVar = hVar->GetBinContent(b);
        double diff   = std::abs(valVar - valDef) / valDef;

        hSys->SetBinContent(b, diff);
        hSys->SetBinError(b, 0.0);
    }
    return hSys;
}


// Vypočítá relativní odchylku ze dvou variací: (valVar - valDef) / valDef a bere maximum z nich
TH1D* getRelSysDouble(const TH1D* hDef, const TH1D* hVar1, const TH1D* hVar2, const TString& name, const TString& title) {
    TH1D* hSys = (TH1D*) hDef->Clone(name);
    hSys->Reset();
    hSys->SetTitle(title + ";p_{T,part} (GeV/c);Relative uncertainty");

    for (int b = 1; b <= hDef->GetNbinsX(); ++b) {
        double valDef = hDef->GetBinContent(b);
        if (valDef <= 0) continue;

        double diff1 = (hVar1) ? std::abs(hVar1->GetBinContent(b) - valDef) / valDef : 0.0;
        double diff2 = (hVar2) ? std::abs(hVar2->GetBinContent(b) - valDef) / valDef : 0.0;

        double maxDiff = std::max(diff1, diff2);
        hSys->SetBinContent(b, maxDiff);
        hSys->SetBinError(b, 0.0);
    }
    return hSys;
}



TH1D* resampleHistogramAsPDF(const TH1D* hSource, 
                             const std::vector<double>& targetBins, 
                             const TString& newName, 
                             Long64_t nSamples = 1000000) 
{
    if (!hSource) return nullptr;

    int nTargetBins = targetBins.size() - 1;
    TH1D* hTarget = new TH1D(newName, hSource->GetTitle(), nTargetBins, targetBins.data());
    hTarget->SetDirectory(nullptr);
    hTarget->Sumw2();

    // clone deltarecoil for new binning and resampling
    TH1D* hPdf = (TH1D*) hSource->Clone(newName + "_pdf_tmp");
    hPdf->SetDirectory(nullptr);

    for (int b = 1; b <= hPdf->GetNbinsX(); ++b) {
        if (hPdf->GetBinContent(b) < 0.0) {
            hPdf->SetBinContent(b, 0.0);
        }
    }

    double totalIntegral = hPdf->Integral();
    if (totalIntegral <= 0.0) {
        delete hPdf;
        return hTarget;
    }

    // Set Seed for reproducibility;
    // TH1::GetRandom() automaticky respektuje proměnnou šířku binů (vzorkuje rovnoměrně uvnitř každého binu)
    TRandom3 rng(67);
    for (Long64_t i = 0; i < nSamples; ++i) {
        double val = hPdf->GetRandom(&rng);
        hTarget->Fill(val);
    }

    // Scale back to the original yield (number of jets)
    hTarget->Scale(totalIntegral / static_cast<double>(nSamples));
    for (int b = 1; b <= hTarget->GetNbinsX(); ++b) {
        hTarget->SetBinError(b, 0.0);
    }

    delete hPdf;
    return hTarget;
}



// Defaultní binování
const std::vector<double> jetPtMeas = {5, 10, 15, 20, 25, 30, 45, 60, 80};
const std::vector<double> jetPtTrue = {0, 5, 10, 20, 30, 45, 60, 80, 100};

// Alternativní binování pro systematickou chybu (posunuté vnitřní hranice o +1 GeV, zachovaný celkový rozsah)
const std::vector<double> jetPtMeasAlt = {5, 11, 16, 21, 26, 31, 46, 61, 80};
const std::vector<double> jetPtTrueAlt = {0, 6, 11, 21, 31, 46, 61, 81, 100};

//const std::vector<double> jetPtMeas = {5, 11, 16, 21, 26, 31, 46, 61, 80};   //Shifted by +1 GeV



//const std::vector<double> jetPtMeas = {5, 7.5, 10, 12.5, 15, 17.5, 20, 22.5, 25, 27.5, 30, 37.5, 45, 52.5, 60, 70, 80};
//const std::vector<double> jetPtTrue = {0, 2.5, 5, 7.5, 10, 15, 20, 25, 30, 37.5, 45, 52.5, 60, 70, 80, 90, 100};


std::vector<centr> cent;
    cent.push_back(centr(0, 10));
    cent.push_back(centr(20, 40));
    cent.push_back(centr(50, 100));


int minIter = 1;
int maxIter = 10;
int bestIter = 5;

int colors[] = {kBlue, kRed, kGreen, kMagenta, kOrange, kCyan, kViolet, kPink, kYellow, kGray};

void processDataUnfolding(const TString& dataFile, 
                          const TString& matrixFile, 
                          const TString& histPrefix = "deltaRecoil", 
                          const TString& outFile = "UnfoldedResults.root",
                          const TH1* hCustomPrior = nullptr,
                          const std::vector<double>& customPtMeas = jetPtMeas,
                          const std::vector<double>& customPtTrue = jetPtTrue) 
{
    gStyle->SetOptStat(0);

    ////////////////////////////////INPUT FILES////////////////////////////////////////
    TFile* fMatrix = TFile::Open(matrixFile, "READ");
    if (!fMatrix || fMatrix->IsZombie()) {
        std::cerr << "Chyba: Nelze otevrit soubor s maticemi: " << matrixFile << std::endl;
        return;
    }

    TFile* fData = TFile::Open(dataFile, "READ");
    if (!fData || fData->IsZombie()) {
        std::cerr << "Chyba: Nelze otevrit datovy soubor: " << dataFile << std::endl;
        fMatrix->Close();
        return;
    }

    TFile* fOutUnfolding = TFile::Open(outFile, "RECREATE");
    if (!fOutUnfolding || fOutUnfolding->IsZombie()) {
        std::cerr << "Chyba: Nelze vytvorit vystupni soubor: " << outFile << std::endl;
        fMatrix->Close();
        fData->Close();
        return;
    }

    TFile* fPrior = TFile::Open("ppAnalysisResults.root", "READ");
    if (!fPrior || fPrior->IsZombie()) {
        std::cerr << "Chyba: Nelze otevrit datovy soubor: ppAnalysisResults.root" << std::endl;
        fOutUnfolding->Close();
        fData->Close();
        fMatrix->Close();
        return;
    }

    TH1D* hTruthPrior_in = (TH1D*)fPrior->Get("recoil-jets/hPartLevelInclusiveJetsPt");
    if (!hTruthPrior_in) {
        std::cerr << "Chyba: Nelze nacist hPartLevelInclusiveJetsPt" << std::endl;
        fPrior->Close();
        fOutUnfolding->Close();
        fData->Close();
        fMatrix->Close();
        return;
    }
    TH1D* hTruthPrior = rebin1D(hTruthPrior_in, customPtTrue, "hTruthPrior_in_rebinned");


    ///////////////////////////////CENTRALITY LOOP////////////////////////////////////

    for (size_t i = 0; i < cent.size(); ++i) {
        int c1 = cent[i].c1;
        int c2 = cent[i].c2;

        std::cout << "\n=======================================================" << std::endl;
        std::cout << "=== Processing centrality: " << c1 << "-" << c2 << "% ===" << std::endl;
        std::cout << "=======================================================" << std::endl;

        TH2* hFullRM_in = nullptr; 
        fMatrix->GetObject(Form("hFullRM_counts_%d_%d", c1, c2), hFullRM_in);
        if (!hFullRM_in || hFullRM_in->Integral() <= 0) {
            std::cout << "Varování: Matice hFullRM_counts_" << c1 << "_" << c2 << " je prázdná nebo nebyla nalezena! Přeskakuji." << std::endl;
            continue;
        }

        TH1* hMeasured_in = nullptr;
        fData->GetObject(Form("%s_%d_%d", histPrefix.Data(), c1, c2), hMeasured_in);
        if (!hMeasured_in || hMeasured_in->Integral() <= 0) {
            std::cout << "Varování: Měřené spektrum " << histPrefix << "_" << c1 << "_" << c2 << " je prázdné nebo nebylo nalezeno! Přeskakuji." << std::endl;
            continue;
        }

        //////////////////////////////////REBINNING////////////////////////////////////

        TH2D* hFullRM   = rebin2D(hFullRM_in, customPtMeas, customPtTrue, Form("hFullRM_counts_rebinned_%d_%d", c1, c2));
        TH1D* hMeasured = rebin1D(hMeasured_in, customPtMeas, Form("hMeasured_rebinned_%d_%d", c1, c2));

        /////////////////////////PREPARATION FOR UNFOLDING////////////////////////////////////

        TH1D* hRaw = hFullRM->ProjectionX(Form("hRaw_%d_%d", c1, c2));
        hTruthPrior->SetDirectory(nullptr);
        hRaw->SetDirectory(nullptr);

        RooUnfoldResponse response(
            hRaw,
            hTruthPrior,
            hFullRM,
            Form("response_%d_%d", c1, c2),
            Form("Response object %d-%d%%", c1, c2)
        );

        fOutUnfolding->cd();
        hMeasured->Write(Form("hMeasuredRaw_%d_%d", c1, c2));
        hFullRM->Write(Form("hFullRM_counts_%d_%d", c1, c2));
        hTruthPrior->Write(Form("hTruthPrior_%d_%d", c1, c2));
        response.Write();

        std::vector<TH1D*> unfoldedHistograms;

        //////////////////////////////////UNFOLDING LOOP////////////////////////////////////
        for (int iter = minIter; iter <= maxIter; ++iter) {
            RooUnfoldBayes unfold(&response, hMeasured, iter);

            TH1D* hUnfolded = (TH1D*) unfold.Hunfold(RooUnfolding::kCovariance);
            if (!hUnfolded) continue;

            hUnfolded->SetName(Form("hUnfoldedRaw_%d_%d_iter%d", c1, c2, iter));
            unfoldedHistograms.push_back(hUnfolded);

            fOutUnfolding->cd();
            hUnfolded->Write();

            if (iter == bestIter) {
                TMatrixD cov = unfold.Eunfold(RooUnfolding::kCovariance);
                TH2D* hPearson = getPearsonMatrix(cov, customPtTrue, Form("hPearson_%d_%d_iter%d", c1, c2, iter), "Pearson Matrix");
                hPearson->Write();
            }
        }

        ////////////////////////////////DRAW RESULTS////////////////////////////////////

        TCanvas* cvs1 = new TCanvas(
            Form("canvas_unfolded_spectra_%d_%d", c1, c2),
            Form("Unfolded spectrum %d-%d%%", c1, c2),
            800, 600
        );
        cvs1->SetRightMargin(0.13);
        cvs1->SetLogy();

        TLegend* leg1 = new TLegend(0.65, 0.70, 0.85, 0.88);
        leg1->SetBorderSize(0);
        leg1->SetFillStyle(0);

        for (size_t j = 0; j < unfoldedHistograms.size(); ++j) {
            unfoldedHistograms[j]->SetLineColor(colors[j % 8]);
            unfoldedHistograms[j]->SetLineWidth(1);

            if (j == 0) {
                unfoldedHistograms[j]->SetMinimum(1e-4);
                unfoldedHistograms[j]->SetMaximum(1.0);
                unfoldedHistograms[j]->SetTitle(Form("Unfolded Spectrum (%d-%d%%);p_{T,part} (GeV/c);N_{jets}", c1, c2));
                unfoldedHistograms[j]->Draw("E"); 
            } else {
                unfoldedHistograms[j]->Draw("E SAME"); 
            }

            leg1->AddEntry(unfoldedHistograms[j], Form("Iterace %zu", j + minIter), "l");
        }
        leg1->Draw("SAME");
        cvs1->Update();
        
        fOutUnfolding->cd();
        cvs1->Write();
    }

    delete hTruthPrior;
    fPrior->Close();
    fOutUnfolding->Close();
    fMatrix->Close();
    fData->Close();
}


void processRefoldingTest(const TString& unfoldedFile = "UnfoldedResults_DeltaRecoil.root",
                          const TString& outFile = "RefoldingTestResults.root") 
{
    gStyle->SetOptStat(0);

    TFile* fIn = TFile::Open(unfoldedFile, "READ");
    if (!fIn || fIn->IsZombie()) {
        std::cerr << "Chyba: Nelze otevrit soubor s unfolded vysledky: " << unfoldedFile << std::endl;
        return;
    }

    TFile* fOut = TFile::Open(outFile, "RECREATE");
    if (!fOut || fOut->IsZombie()) {
        std::cerr << "Chyba: Nelze vytvorit vystupni soubor: " << outFile << std::endl;
        fIn->Close();
        return;
    }

    for (size_t i = 0; i < cent.size(); ++i) {
        int c1 = cent[i].c1;
        int c2 = cent[i].c2;

        std::cout << "\n=== Running Refolding Test for centrality: " << c1 << "-" << c2 << "% ===" << std::endl;

        TH1D* hMeasured = nullptr;
        RooUnfoldResponse* response = nullptr;

        fIn->GetObject(Form("hMeasuredRaw_%d_%d", c1, c2), hMeasured);
        fIn->GetObject(Form("response_%d_%d", c1, c2), response);

        if (!hMeasured || !response) {
            std::cerr << "  Varování: Měřené spektrum nebo response pro " << c1 << "-" << c2 
                      << "nenalezeno! Přeskakuji." << std::endl;
            continue;
        }

        std::vector<TH1D*> ratioHistograms;

        for (int iter = minIter; iter <= maxIter; ++iter) {
            TH1D* hUnfolded = nullptr;
            fIn->GetObject(Form("hUnfoldedRaw_%d_%d_iter%d", c1, c2, iter), hUnfolded);

            if (!hUnfolded) {
                std::cout << "  Varování: hUnfolded pro iteraci " << iter << " nenalezen." << std::endl;
                continue;
            }

            TH1D* hRefolded = (TH1D*) response->ApplyToTruth(hUnfolded, Form("hRefolded_%d_%d_iter%d", c1, c2, iter));
            
            if (hRefolded) {
                hRefolded->SetDirectory(nullptr);

                
                TH1D* hRatioFoldedMeasured = (TH1D*) hRefolded->Clone(Form("hRatioFoldedMeasured_%d_%d_iter%d", c1, c2, iter));
                hRatioFoldedMeasured->SetDirectory(nullptr);
                hRatioFoldedMeasured->Divide(hMeasured);
                hRatioFoldedMeasured->SetTitle(Form("Refolding test (%d-%d%%);p_{T,meas} (GeV/c);Folded / Measured", c1, c2));

                ratioHistograms.push_back(hRatioFoldedMeasured);

                
                fOut->cd();
                hRatioFoldedMeasured->Write();

                delete hRefolded;
            }
        }

        if (!ratioHistograms.empty()) {
            TCanvas* cvsRatio = new TCanvas(Form("canvas_refolding_ratio_%d_%d", c1, c2), 
                                           Form("Refolding Ratio %d-%d%%", c1, c2), 800, 600);
            TLegend* leg = new TLegend(0.65, 0.70, 0.88, 0.88);
            leg->SetBorderSize(0);
            leg->SetFillStyle(0);

            for (size_t j = 0; j < ratioHistograms.size(); ++j) {
                ratioHistograms[j]->SetLineColor(colors[j % 8]);
                ratioHistograms[j]->SetLineWidth(2);
                ratioHistograms[j]->SetMinimum(0.5);
                ratioHistograms[j]->SetMaximum(1.5);

                if (j == 0) {
                    ratioHistograms[j]->Draw();
                } else {
                    ratioHistograms[j]->Draw("SAME");
                }

                leg->AddEntry(ratioHistograms[j], Form("Iterace %zu", j + minIter), "l");
            }

            TLine* lineOne = new TLine(jetPtMeas.front(), 1.0, jetPtMeas.back(), 1.0);
            lineOne->SetLineStyle(2);
            lineOne->SetLineColor(kBlack);
            lineOne->Draw("SAME");

            leg->Draw("SAME");

            fOut->cd();
            cvsRatio->Write();
            //delete cvsRatio;
        }
    }

    fOut->Close();
    fIn->Close();
    std::cout << "\nRefolding test completed. Output saved to: " << outFile << std::endl;
}



void processClosureTest(const TString& unfoldedFile = "UnfoldedResults_DeltaRecoil.root",
                        const TString& outFile = "ClosureTestResults.root") 
{
    gStyle->SetOptStat(0);

    TFile* fIn = TFile::Open(unfoldedFile, "READ");
    if (!fIn || fIn->IsZombie()) {
        std::cerr << "Chyba: Nelze otevrit soubor s unfolded vysledky: " << unfoldedFile << std::endl;
        return;
    }

    TFile* fOut = TFile::Open(outFile, "RECREATE");
    if (!fOut || fOut->IsZombie()) {
        std::cerr << "Chyba: Nelze vytvorit vystupni soubor: " << outFile << std::endl;
        fIn->Close();
        return;
    }

    for (size_t i = 0; i < cent.size(); ++i) {
        int c1 = cent[i].c1;
        int c2 = cent[i].c2;

        std::cout << "\n=== Running Closure Test for centrality: " << c1 << "-" << c2 << "% ===" << std::endl;

        RooUnfoldResponse* response = nullptr;
        TH2D* hFullRM = nullptr;

        fIn->GetObject(Form("response_%d_%d", c1, c2), response);
        fIn->GetObject(Form("hFullRM_counts_%d_%d", c1, c2), hFullRM);

        if (!response || !hFullRM) {
            std::cerr << "  Varování: Response nebo RM pro " << c1 << "-" << c2 
                      << "% nenalezeno! Přeskakuji." << std::endl;
            continue;
        }



        TH1D* hTruthPrior = hFullRM->ProjectionY(Form("hTruthPrior_closure_%d_%d", c1, c2));
        hTruthPrior->SetDirectory(nullptr);

        std::vector<TH1D*> ratioClosureTestHistograms;

        
        for (int iter = minIter; iter <= maxIter; ++iter) {

            
            TH1D* hFolded = (TH1D*) response->ApplyToTruth(hTruthPrior, Form("hFolded_%d_%d_iter%d", c1, c2, iter));

            if (hFolded) {
                TH1D* hFoldedCopy = (TH1D*) hFolded->Clone(Form("hFoldedCopy_%d_%d_iter%d", c1, c2, iter));
                hFoldedCopy->SetDirectory(nullptr);

                
                RooUnfoldBayes unfoldClosure(response, hFoldedCopy, iter);
                TH1D* hUnfoldedFolded = (TH1D*) unfoldClosure.Hunfold(RooUnfolding::kCovariance);
                
                if (hUnfoldedFolded) {
                    std::cout << "  Closure test: Unfolded folded spectrum for iteration " << iter << " created." << std::endl;
                    
                    TH1D* hRatioClosure = (TH1D*) hUnfoldedFolded->Clone(Form("hRatioClosure_%d_%d_iter%d", c1, c2, iter));
                    hRatioClosure->SetDirectory(nullptr);
                    
                    hRatioClosure->Divide(hTruthPrior);
                    hRatioClosure->SetTitle(Form("Closure test (%d-%d%%);p_{T,part} (GeV/c);Unfolded Folded / Truth", c1, c2));
                    hRatioClosure->SetLineColor(colors[(iter - minIter) % 8]);
                    hRatioClosure->SetLineWidth(2);

                    ratioClosureTestHistograms.push_back(hRatioClosure);

                    fOut->cd();
                    hRatioClosure->Write();
                    hUnfoldedFolded->SetName(Form("hUnfoldedFolded_%d_%d_iter%d", c1, c2, iter));
                    hUnfoldedFolded->Write();
                }

                fOut->cd();
                hFoldedCopy->Write();

                delete hFolded;
                delete hFoldedCopy;
            }
        }




        if (!ratioClosureTestHistograms.empty()) {
            TCanvas* cvsClosure = new TCanvas(Form("canvas_closure_ratio_%d_%d", c1, c2), 
                                             Form("Closure Test Ratio %d-%d%%", c1, c2), 800, 600);
            TLegend* leg = new TLegend(0.65, 0.70, 0.88, 0.88);
            leg->SetBorderSize(0);
            leg->SetFillStyle(0);

            for (size_t j = 0; j < ratioClosureTestHistograms.size(); ++j) {
                ratioClosureTestHistograms[j]->SetMinimum(0.5);
                ratioClosureTestHistograms[j]->SetMaximum(1.5);

                if (j == 0) {
                    ratioClosureTestHistograms[j]->Draw("HIST");
                } else {
                    ratioClosureTestHistograms[j]->Draw("HIST SAME");
                }

                leg->AddEntry(ratioClosureTestHistograms[j], Form("Iterace %zu", j + minIter), "l");
            }

            
            TLine* lineOne = new TLine(jetPtTrue.front(), 1.0, jetPtTrue.back(), 1.0);
            lineOne->SetLineStyle(2);
            lineOne->SetLineColor(kBlack);
            lineOne->Draw("SAME");

            leg->Draw("SAME");

            fOut->cd();
            cvsClosure->Write();
            //delete cvsClosure;
        }

        delete hTruthPrior;
    }

    fOut->Close();
    fIn->Close();
    std::cout << "\nClosure test completed. Results saved to: " << outFile << std::endl;
}





void processCentralityRatio(
    int c1_cent = 0, int c2_cent = 10, int bestIterCent = 4,
    int c1_periph = 50, int c2_periph = 100, int bestIterPeriph = 4,
    const TString& unfoldedFile = "UnfoldedResults_DeltaRecoil.root",
    const TString& outFile = "CentralToPeripheralRatio.root") 
{
    gStyle->SetOptStat(0);

    TFile* fIn = TFile::Open(unfoldedFile, "READ");
    if (!fIn || fIn->IsZombie()) {
        std::cerr << "Chyba: Nelze otevrit soubor s unfolded vysledky: " << unfoldedFile << std::endl;
        return;
    }


    TH1D* hCentral = nullptr;
    TH1D* hPeripheral = nullptr;

    fIn->GetObject(Form("hUnfoldedRaw_%d_%d_iter%d", c1_cent, c2_cent, bestIterCent), hCentral);
    fIn->GetObject(Form("hUnfoldedRaw_%d_%d_iter%d", c1_periph, c2_periph, bestIterPeriph), hPeripheral);

    if (!hCentral || !hPeripheral) {
        std::cerr << "Chyba: Nenalezeny unfolded histogramy pro zadanou kombinaci!" << std::endl;
        std::cerr << "  Central:  hUnfoldedRaw_" << c1_cent << "_" << c2_cent << "_iter" << bestIterCent 
                  << " (Found: " << (hCentral ? "YES" : "NO") << ")" << std::endl;
        std::cerr << "  Peripheral: hUnfoldedRaw_" << c1_periph << "_" << c2_periph << "_iter" << bestIterPeriph 
                  << " (Found: " << (hPeripheral ? "YES" : "NO") << ")" << std::endl;
        fIn->Close();
        return;
    }

    TFile* fOut = TFile::Open(outFile, "RECREATE");
    if (!fOut || fOut->IsZombie()) {
        std::cerr << "Chyba: Nelze vytvorit vystupni soubor: " << outFile << std::endl;
        fIn->Close();
        return;
    }

    /*
    std::cout << "\n=== Calculating Central / Peripheral Ratio (I_AA) ===" << std::endl;
    std::cout << Form("  Central:    %d-%d%% (iter %d)", c1_cent, c2_cent, bestIterCent) << std::endl;
    std::cout << Form("  Peripheral: %d-%d%% (iter %d)", c1_periph, c2_periph, bestIterPeriph) << std::endl;
    */

    


    TH1D* hRatio = (TH1D*) hCentral->Clone(Form("hRatio_%d_%d_to_%d_%d", c1_cent, c2_cent, c1_periph, c2_periph));
    hRatio->SetDirectory(nullptr);
    hRatio->Divide(hPeripheral);

    TString titleRatio = Form("Unfolded Yield Ratio (%d-%d%% / %d-%d%%);p_{T,part} (GeV/c);Central / Peripheral", 
                              c1_cent, c2_cent, c1_periph, c2_periph);
    hRatio->SetTitle(titleRatio);



    hRatio->SetMarkerStyle(20);
    hRatio->SetMarkerSize(1);
    hRatio->SetMarkerColor(kBlue+1);
    hRatio->SetLineColor(kBlue+1);
    hRatio->SetLineWidth(1);
    hRatio->SetMinimum(0.0);
    hRatio->SetMaximum(2.0);

    
    TCanvas* cvsRatio = new TCanvas("canvas_centrality_ratio", "Central / Peripheral Ratio", 800, 600);
    cvsRatio->SetGridy();

    hRatio->Draw("E1 P");

    
    double xMin = hRatio->GetXaxis()->GetXmin();
    double xMax = hRatio->GetXaxis()->GetXmax();
    TLine* lineOne = new TLine(xMin, 1.0, xMax, 1.0);
    lineOne->SetLineStyle(2);
    lineOne->SetLineColor(kRed+1);
    lineOne->SetLineWidth(2);
    lineOne->Draw("SAME");

    TLegend* leg = new TLegend(0.18, 0.75, 0.55, 0.88);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->AddEntry(hRatio, Form("Ratio (%d-%d%% [i=%d] / %d-%d%% [i=%d])", 
                               c1_cent, c2_cent, bestIterCent, c1_periph, c2_periph, bestIterPeriph), "pe");
    leg->Draw("SAME");

    
    fOut->cd();
    hRatio->Write();
    hCentral->Write(Form("hCentralUsed_%d_%d_iter%d", c1_cent, c2_cent, bestIterCent));
    hPeripheral->Write(Form("hPeripheralUsed_%d_%d_iter%d", c1_periph, c2_periph, bestIterPeriph));
    cvsRatio->Write();

    //delete cvsRatio;
    fOut->Close();
    fIn->Close();

    std::cout << "Ratio calculated and saved to: " << outFile << std::endl;
}




void processSvdUnfoldingAndCompare(
    int kRegSVD = 7,
    int bestBayesIter = 5,
    const TString& dataFile = "RawDeltaRecoil.root",
    const TString& matrixFile = "TotalResponseMatrices.root",
    const TString& bayesFile = "UnfoldedResults_DeltaRecoil.root",
    const TString& histPrefix = "deltaRecoil",
    const TString& outFile = "SVD_vs_Bayes_Comparison.root") 





{
    gStyle->SetOptStat(0);

    TFile* fMatrix = TFile::Open(matrixFile, "READ");
    TFile* fData   = TFile::Open(dataFile, "READ");
    TFile* fBayes  = TFile::Open(bayesFile, "READ");
    TFile* fPrior = TFile::Open("ppAnalysisResults.root", "READ");

    if (!fMatrix || fMatrix->IsZombie() || !fData || fData->IsZombie()) {
        std::cerr << "Chyba: Nelze otevrit maticovy nebo datovy soubor!" << std::endl;
        return;
    }
    if (!fBayes || fBayes->IsZombie()) {
        std::cerr << "Varování: Soubor s Bayesovským unfoldingem " << bayesFile << " nebyl nalezen!" << std::endl;
    }

    TFile* fOut = TFile::Open(outFile, "RECREATE");
    if (!fOut || fOut->IsZombie()) {
        std::cerr << "Chyba: Nelze vytvorit vystupni soubor: " << outFile << std::endl;
        return;
    }

    TH1D* hTruthPrior_in = nullptr; 

    hTruthPrior_in = (TH1D*)fPrior->Get("recoil-jets/hPartLevelInclusiveJetsPt");
    if(!hTruthPrior_in){ cout <<"--------------------------"<<endl;

        return;
        }
    TH1D* hTruthPrior = rebin1D(hTruthPrior_in, jetPtTrue,"hTruthPrior_in_rebinned");


    std::cout << "\n=======================================================" << std::endl;
    std::cout << "=== Running SVD Unfolding and Bayes Comparison ===" << std::endl;
    std::cout << "=======================================================" << std::endl;

    for (size_t i = 0; i < cent.size(); ++i) {
        int c1 = cent[i].c1;
        int c2 = cent[i].c2;

        std::cout << "\n--- Centrality " << c1 << "-" << c2 << "% ---" << std::endl;

        TH2* hFullRM_in = nullptr;
        TH1* hMeasured_in = nullptr;

        fMatrix->GetObject(Form("hFullRM_counts_%d_%d", c1, c2), hFullRM_in);
        fData->GetObject(Form("%s_%d_%d", histPrefix.Data(), c1, c2), hMeasured_in);

        if (!hFullRM_in || !hMeasured_in) {
            std::cerr << "  Varování: Vstupní matice nebo měřené spektrum pro " << c1 << "-" << c2 << "% chybí! Přeskakuji." << std::endl;
            continue;
        }

        TH2D* hFullRM   = rebin2D(hFullRM_in, jetPtMeas, jetPtTrue, Form("hFullRM_svd_rebinned_%d_%d", c1, c2));
        TH1D* hMeasured = rebin1D(hMeasured_in, jetPtMeas, Form("hMeasured_svd_rebinned_%d_%d", c1, c2));

        TH1D* hRaw        = hFullRM->ProjectionX(Form("hRaw_svd_%d_%d", c1, c2));
        hTruthPrior->SetDirectory(nullptr);
        hRaw->SetDirectory(nullptr);

        RooUnfoldResponse response(hRaw, hTruthPrior, hFullRM, Form("response_svd_%d_%d", c1, c2), "");


        /////////////////////////////////////////// Přímý výpočet vektoru d_i (Höcker-Kartvelishvili) pomocí TDecompSVD
        int nBinsMeas = hMeasured->GetNbinsX();
        int nBinsTrue = hTruthPrior->GetNbinsX();

        TMatrixD A_tilde(nBinsMeas, nBinsTrue);
        TVectorD b_tilde(nBinsMeas);

        for (int iBin = 1; iBin <= nBinsMeas; ++iBin) {
            double err = hMeasured->GetBinError(iBin);
            double val = hMeasured->GetBinContent(iBin);
            
            if (err > 0) {
                b_tilde[iBin - 1] = val / err;
                for (int jBin = 1; jBin <= nBinsTrue; ++jBin) {
                    //hFullRM: X = measured, Y = truth
                    A_tilde(iBin - 1, jBin - 1) = hFullRM->GetBinContent(iBin, jBin) / err;
                }
            } else {
                b_tilde[iBin - 1] = 0.0;
                for (int jBin = 1; jBin <= nBinsTrue; ++jBin) {
                    A_tilde(iBin - 1, jBin - 1) = 0.0;
                }
            }
        }

        TDecompSVD svd(A_tilde);
        TMatrixD U = svd.GetU();
        TMatrixD Ut(TMatrixD::kTransposed, U);
        TVectorD d_vec = Ut * b_tilde;

        int nRank = d_vec.GetNrows();
        TH1D* hDvecClone = new TH1D(Form("hDvec_%d_%d", c1, c2), 
                                    Form("SVD d_{i} vector (%d-%d%%);Rank i;|d_{i}|", c1, c2), 
                                    nRank, 0.5, nRank + 0.5);

        std::cout << "  d_i vektor (" << c1 << "-" << c2 << "%): ";
        for (int r = 0; r < nRank; ++r) {
            std::cout << Form("d_%d=%.2f  ", r + 1, d_vec[r]);
            hDvecClone->SetBinContent(r + 1, std::abs(d_vec[r]));
            hDvecClone->SetBinError(r + 1, 1.0); // Chyba na d_i po normalizaci je jednotková (1 sigma)
        }
        std::cout << std::endl;

        fOut->cd();
        hDvecClone->Write();

        TCanvas* cDvec = new TCanvas(Form("canvas_dvec_%d_%d", c1, c2), 
                                     Form("SVD d_i vector %d-%d%%", c1, c2), 700, 500);
        cDvec->SetLogy();
        cDvec->SetGridy();

        hDvecClone->SetMarkerStyle(20);
        hDvecClone->SetMarkerColor(kBlue+1);
        hDvecClone->SetLineColor(kBlue+1);
        hDvecClone->SetLineWidth(2);
        hDvecClone->SetMinimum(0.05);
        hDvecClone->Draw("P E1");

        TLine* lineThreshold = new TLine(0.5, 1.0, nRank + 0.5, 1.0);
        lineThreshold->SetLineStyle(2);
        lineThreshold->SetLineColor(kRed);
        lineThreshold->SetLineWidth(2);
        lineThreshold->Draw("SAME");

        fOut->cd();
        cDvec->Write();





        
        std::vector<TH1D*> svdHistograms;
        int maxK = std::min((int)jetPtMeas.size() - 1, 12);

        for (int k = 1; k <= maxK; ++k) {
            RooUnfoldSvd unfoldSvd(&response, hMeasured, k);
            TH1D* hUnfoldedSVD = (TH1D*) unfoldSvd.Hunfold(RooUnfolding::kCovariance);
            if (!hUnfoldedSVD) continue;

            hUnfoldedSVD->SetName(Form("hUnfoldedSVD_%d_%d_k%d", c1, c2, k));
            hUnfoldedSVD->SetTitle(Form("SVD Unfolded (%d-%d%%, k=%d);p_{T,part} (GeV/c);N_{jets}", c1, c2, k));
            
            fOut->cd();
            hUnfoldedSVD->Write();
            svdHistograms.push_back(hUnfoldedSVD);
        }

        
        TH1D* hUnfoldedBayes = nullptr;
        if (fBayes && !fBayes->IsZombie()) {
            fBayes->GetObject(Form("hUnfoldedRaw_%d_%d_iter%d", c1, c2, bestBayesIter), hUnfoldedBayes);
        }

        
        if (!hUnfoldedBayes) {
            cout << "  Bayes unfolded histogram for iteration " << bestBayesIter << " not found in " << bayesFile << ". Performing direct Bayes unfolding." << std::endl;
            RooUnfoldBayes unfoldBayes(&response, hMeasured, bestBayesIter);
            hUnfoldedBayes = (TH1D*) unfoldBayes.Hunfold(RooUnfolding::kCovariance);
            if (hUnfoldedBayes) {
                hUnfoldedBayes->SetName(Form("hUnfoldedBayes_direct_%d_%d_iter%d", c1, c2, bestBayesIter));
            }
        }

        
        TH1D* hUnfoldedSvdBest = nullptr;
        fOut->GetObject(Form("hUnfoldedSVD_%d_%d_k%d", c1, c2, kRegSVD), hUnfoldedSvdBest);

        TH1D* hRatioSvdBayes = nullptr;
        if (hUnfoldedSvdBest && hUnfoldedBayes) {
            hRatioSvdBayes = (TH1D*) hUnfoldedSvdBest->Clone(Form("hRatioSvdBayes_%d_%d_k%d_vs_iter%d", c1, c2, kRegSVD, bestBayesIter));
            hRatioSvdBayes->SetDirectory(nullptr);
            hRatioSvdBayes->Divide(hUnfoldedBayes);
            hRatioSvdBayes->SetTitle(Form("SVD (k=%d) / Bayes (iter=%d) Ratio (%d-%d%%);p_{T,part} (GeV/c);SVD / Bayes", 
                                           kRegSVD, bestBayesIter, c1, c2));

            hRatioSvdBayes->SetMarkerStyle(21);
            hRatioSvdBayes->SetMarkerSize(1.1);
            hRatioSvdBayes->SetMarkerColor(kMagenta+2);
            hRatioSvdBayes->SetLineColor(kMagenta+2);
            hRatioSvdBayes->SetLineWidth(2);
            hRatioSvdBayes->SetMinimum(0.5);
            hRatioSvdBayes->SetMaximum(1.5);

            fOut->cd();
            hRatioSvdBayes->Write();
        }

        
        TCanvas* cCompare = new TCanvas(Form("canvas_svd_vs_bayes_%d_%d", c1, c2), 
                                        Form("SVD vs Bayes %d-%d%%", c1, c2), 800, 700);
        
        TPad* pad1 = new TPad("pad1", "Pad Spectra", 0.0, 0.35, 1.0, 1.0);
        TPad* pad2 = new TPad("pad2", "Pad Ratio",   0.0, 0.0,  1.0, 0.35);
        pad1->SetBottomMargin(0.02);
        pad2->SetTopMargin(0.02);
        pad2->SetBottomMargin(0.25);
        pad1->SetLogy();
        pad1->Draw();
        pad2->Draw();

        // Horni pad: Spektra
        pad1->cd();
        TLegend* leg = new TLegend(0.60, 0.55, 0.88, 0.88);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);

        if (hUnfoldedBayes) {
            hUnfoldedBayes->SetLineColor(kRed+1);
            hUnfoldedBayes->SetLineWidth(1);
            hUnfoldedBayes->SetMarkerStyle(20);
            hUnfoldedBayes->SetMarkerColor(kRed+1);
            hUnfoldedBayes->Draw();
            leg->AddEntry(hUnfoldedBayes, Form("Bayes (iter %d)", bestBayesIter), "pe");
        }

        for (size_t j = 0; j < svdHistograms.size(); ++j) {
            svdHistograms[j]->SetLineColor(colors[j % 8]);
            svdHistograms[j]->SetLineWidth(1);
            svdHistograms[j]->Draw(j == 0 && !hUnfoldedBayes ? "E SAME" : "SAME");
            leg->AddEntry(svdHistograms[j], Form("SVD (k = %zu)", j + 1), "l");
        }
        leg->Draw("SAME");

        // Dolni pad: Ratio SVD / Bayes
        pad2->cd();
        pad2->SetGridy();
        if (hRatioSvdBayes) {
            hRatioSvdBayes->GetXaxis()->SetTitleSize(0.08);
            hRatioSvdBayes->GetXaxis()->SetLabelSize(0.07);
            hRatioSvdBayes->GetYaxis()->SetTitleSize(0.07);
            hRatioSvdBayes->GetYaxis()->SetLabelSize(0.06);
            hRatioSvdBayes->GetYaxis()->SetTitleOffset(0.6);
            hRatioSvdBayes->Draw("E1 P");

            TLine* lineOne = new TLine(jetPtTrue.front(), 1.0, jetPtTrue.back(), 1.0);
            lineOne->SetLineStyle(2);
            lineOne->SetLineColor(kBlack);
            lineOne->SetLineWidth(1);
            lineOne->Draw("SAME");
        }

        fOut->cd();
        cCompare->Write();
    }

    //fOut->Close();
    //fMatrix->Close();
    //fData->Close();
    //if (fBayes) fBayes->Close();

    std::cout << "SVD Unfolding comparison completed. Results saved to: " << outFile << std::endl;
}




void processSystematicUncertainties(
    int kRegSvd = 4,
    int bestBayesIter = 4,
    const TString& defaultFile = "UnfoldedResults_DeltaRecoil.root",
    const TString& svdFile     = "SVD_vs_Bayes_Comparison.root",
    const TString& priorFile   = "UnfoldedResults_DeltaRecoil_FlatPrior.root",
    const TString& outFile     = "SystematicUncertainties.root",
    const TString& shiftedFile = "UnfoldedResults_DeltaRecoil_AltBinning.root")
{
    gStyle->SetOptStat(0);

    TFile* fDef     = TFile::Open(defaultFile, "READ");
    TFile* fSvd     = TFile::Open(svdFile,     "READ");
    TFile* fPrior   = TFile::Open(priorFile,   "READ");
    TFile* fShifted = TFile::Open(shiftedFile, "READ");

    if (!fDef || fDef->IsZombie()) {
        std::cerr << "Chyba: Nelze otevřít defaultní soubor " << defaultFile << std::endl;
        return;
    }

    TFile* fOut = TFile::Open(outFile, "RECREATE");
    if (!fOut || fOut->IsZombie()) {
        std::cerr << "Chyba: Nelze vytvořit výstupní soubor " << outFile << std::endl;
        return;
    }

    std::cout << "\n=======================================================" << std::endl;
    std::cout << "=== Calculating Systematic Uncertainties ===" << std::endl;
    std::cout << "=======================================================" << std::endl;

    for (size_t i = 0; i < cent.size(); ++i) {
        int c1 = cent[i].c1;
        int c2 = cent[i].c2;

        std::cout << "\n--- Processing Centrality " << c1 << "-" << c2 << "% ---" << std::endl;

        TH1D* hDefault = nullptr;
        fDef->GetObject(Form("hUnfoldedRaw_%d_%d_iter%d", c1, c2, bestBayesIter), hDefault);

        if (!hDefault) {
            std::cerr << "  Chyba: Defaultní spektrum pro " << c1 << "-" << c2 << "% nenalezeno!" << std::endl;
            continue;
        }

        // Variace pro ITERACE (iter + 1 a iter - 1)
        TH1D* hIterPlus  = nullptr;
        TH1D* hIterMinus = nullptr;
        fDef->GetObject(Form("hUnfoldedRaw_%d_%d_iter%d", c1, c2, bestBayesIter + 1), hIterPlus);
        fDef->GetObject(Form("hUnfoldedRaw_%d_%d_iter%d", c1, c2, bestBayesIter - 1), hIterMinus);

        // Variace pro METODU unfoldingu (SVD)
        TH1D* hSvd = nullptr;
        if (fSvd && !fSvd->IsZombie()) {
            fSvd->GetObject(Form("hUnfoldedSVD_%d_%d_k%d", c1, c2, kRegSvd), hSvd);
        }

        // Variace pro PRIOR
        TH1D* hPriorVar = nullptr;
        if (fPrior && !fPrior->IsZombie()) {
            fPrior->GetObject(Form("hUnfoldedRaw_%d_%d_iter%d", c1, c2, bestBayesIter), hPriorVar);
        }

        // Variace pro BINOVÁNÍ (načtení alternativního unfoldingu a převzorkování přes PDF do jetPtTrue)
        TH1D* hBinShift = nullptr;
        if (fShifted && !fShifted->IsZombie()) {
            TH1D* hAltUnfolded = nullptr;
            fShifted->GetObject(Form("hUnfoldedRaw_%d_%d_iter%d", c1, c2, bestBayesIter), hAltUnfolded);
            if (hAltUnfolded) {
                hBinShift = resampleHistogramAsPDF(
                    hAltUnfolded, 
                    jetPtTrue, 
                    Form("hUnfoldedAltBinning_resampled_%d_%d", c1, c2), 
                    5000000 // 5 milionů vzorků pro zanedbatelný MC šum
                );
            } else {
                std::cerr << "  Varování: Alternativní spektrum v " << shiftedFile << " nenalezeno!" << std::endl;
            }
        }

        // ==================== VÝPOČET JEDNOTLIVÝCH SLOŽEK ====================

        TH1D* hSysIter = getRelSysDouble(hDefault, hIterPlus, hIterMinus, 
                                         Form("hSysRel_Iter_%d_%d", c1, c2), 
                                         Form("Iteration Uncertainty (%d-%d%%)", c1, c2));

        TH1D* hSysMethod = getRelSysSingle(hDefault, hSvd, 
                                           Form("hSysRel_Method_%d_%d", c1, c2), 
                                           Form("Method Uncertainty (%d-%d%%)", c1, c2));

        TH1D* hSysPrior = getRelSysSingle(hDefault, hPriorVar, 
                                          Form("hSysRel_Prior_%d_%d", c1, c2), 
                                          Form("Prior Shape Uncertainty (%d-%d%%)", c1, c2));

        TH1D* hSysBinShift = getRelSysSingle(hDefault, hBinShift, 
                                             Form("hSysRel_BinShift_%d_%d", c1, c2), 
                                             Form("Bin Shift Uncertainty (%d-%d%%)", c1, c2));

        // ==================== SČÍTÁNÍ V KVADRÁTU ====================

        TH1D* hSysTotalRel = (TH1D*) hDefault->Clone(Form("hSysRel_Total_%d_%d", c1, c2));
        hSysTotalRel->Reset();
        hSysTotalRel->SetTitle(Form("Total Systematic Uncertainty (%d-%d%%);p_{T,part} (GeV/c);Relative uncertainty", c1, c2));

        TH1D* hDefaultWithSys = (TH1D*) hDefault->Clone(Form("hUnfoldedWithSys_%d_%d", c1, c2));
        hDefaultWithSys->SetTitle(Form("Unfolded Spectrum with Sys. Error (%d-%d%%);p_{T,part} (GeV/c);N_{jets}", c1, c2));

        int nBins = hDefault->GetNbinsX();
        for (int b = 1; b <= nBins; ++b) {
            double errIter     = hSysIter->GetBinContent(b);
            double errMethod   = hSysMethod->GetBinContent(b);
            double errPrior    = hSysPrior->GetBinContent(b);
            double errBinShift = hSysBinShift->GetBinContent(b);

            double totalRelErr = std::sqrt(errIter * errIter + errMethod * errMethod + errPrior * errPrior + errBinShift * errBinShift);

            hSysTotalRel->SetBinContent(b, totalRelErr);
            hSysTotalRel->SetBinError(b, 0.0);

            double valDef = hDefault->GetBinContent(b);
            hDefaultWithSys->SetBinError(b, valDef * totalRelErr);
        }

        /////////////////////////////// ULOŽIT A NAKRESLIT /////////////////////////////////////////

        fOut->cd();
        hSysIter->Write();
        hSysMethod->Write();
        hSysPrior->Write();
        hSysBinShift->Write();
        hSysTotalRel->Write();
        hDefaultWithSys->Write();
        if (hBinShift) {
            hBinShift->Write(); // Uložení převzorkovaného spektra pro kontrolu
            delete hBinShift;
        }

        TCanvas* cSys = new TCanvas(Form("canvas_sys_summary_%d_%d", c1, c2), 
                                    Form("Systematic Breakdown %d-%d%%", c1, c2), 800, 600);
        cSys->SetGridy();

        hSysTotalRel->SetLineColor(kBlack);
        hSysTotalRel->SetLineWidth(3);
        hSysTotalRel->SetMinimum(0.0);
        hSysTotalRel->SetMaximum(5.50);
        hSysTotalRel->Draw();

        hSysIter->SetLineColor(kRed+1);
        hSysIter->SetLineWidth(2);
        hSysIter->SetLineStyle(2);
        hSysIter->Draw("SAME");

        hSysMethod->SetLineColor(kBlue+1);
        hSysMethod->SetLineWidth(2);
        hSysMethod->SetLineStyle(3);
        hSysMethod->Draw("SAME");

        hSysPrior->SetLineColor(kGreen+2);
        hSysPrior->SetLineWidth(2);
        hSysPrior->SetLineStyle(4);
        hSysPrior->Draw("SAME");

        hSysBinShift->SetLineColor(kMagenta+2);
        hSysBinShift->SetLineWidth(2);
        hSysBinShift->SetLineStyle(5);
        hSysBinShift->Draw("SAME");

        TLegend* legSys = new TLegend(0.18, 0.65, 0.50, 0.88);
        legSys->SetBorderSize(0);
        legSys->SetFillStyle(0);
        legSys->AddEntry(hSysTotalRel, "Total sys. error", "l");
        legSys->AddEntry(hSysIter,     Form("Iteration (%d #pm 1)", bestBayesIter), "l");
        legSys->AddEntry(hSysMethod,   Form("Method (Bayes vs SVD k=%d)", kRegSvd), "l");
        legSys->AddEntry(hSysPrior,    "Prior shape", "l");
        legSys->AddEntry(hSysBinShift, "Binning variation", "l");
        legSys->Draw("SAME");

        fOut->cd();
        cSys->Write();
    }

    fOut->Close();
    fDef->Close();
    if (fSvd) fSvd->Close();
    if (fPrior) fPrior->Close();
    if (fShifted) fShifted->Close();

    std::cout << "\nSystematic uncertainties calculation finished. Saved to: " << outFile << std::endl;
}




void unfolding() {

    ///////FLAT PRIOR//////////////
    TH1D* hFlatPrior = new TH1D("hFlatPrior", "Flat Prior", jetPtTrue.size() - 1, jetPtTrue.data());
    hFlatPrior->SetDirectory(nullptr);
    for (int b = 1; b <= hFlatPrior->GetNbinsX(); ++b) {
        hFlatPrior->SetBinContent(b, 1.0);
        hFlatPrior->SetBinError(b, 0.0);
    }

    ///////////SVD RESULT PRIOR///////////////////////////////////
    int kReg = 7; // regularizační k-parametr SVD
    int c1 = 0, c2 = 10; // centralita

    TFile* fSvdFile = TFile::Open("SVD_vs_Bayes_Comparison.root", "READ");
    TH1D* hSvdPrior = nullptr;

    if (fSvdFile && !fSvdFile->IsZombie()) {
    TH1D* hTmp = nullptr;
    fSvdFile->GetObject(Form("hUnfoldedSVD_%d_%d_k%d", c1, c2, kReg), hTmp);
    if (hTmp) {
        hSvdPrior = (TH1D*) hTmp->Clone(Form("hSvdPrior_%d_%d", c1, c2));
        hSvdPrior->SetDirectory(nullptr);
    }
    fSvdFile->Close();
    }
    /////////////////////////////////////////////////////////////////////////////////////////////////////////




    
    processDataUnfolding("RawDeltaRecoil.root", 
                         "TotalResponseMatrices.root", 
                         "deltaRecoil", 
                         "UnfoldedResults_DeltaRecoil.root");

    processDataUnfolding("RawDeltaRecoil.root", 
                         "TotalResponseMatrices.root", 
                         "deltaRecoil", 
                         "UnfoldedResults_DeltaRecoil_AltBinning.root",
                         nullptr,
                         jetPtMeasAlt,
                         jetPtTrueAlt);



    processRefoldingTest("UnfoldedResults_DeltaRecoil.root", "RefoldingTestResults.root");
    //processClosureTest("UnfoldedResults_DeltaRecoil.root", "ClosureTestResults.root");
    processCentralityRatio(0, 10, 5,    // Centralita 0-10%, iterace 4
                           50, 100, 5); // Centralita 50-100%, iterace 5
                           
    processSvdUnfoldingAndCompare(7, 5,          // kRegSVD, bestBayesIter
                                 "RawDeltaRecoil.root", 
                                 "TotalResponseMatrices.root", 
                                 "UnfoldedResults_DeltaRecoil.root", 
                                 "deltaRecoil", 
                                 "SVD_vs_Bayes_Comparison.root"
    );

    processSystematicUncertainties(7, 5,
                                   "UnfoldedResults_DeltaRecoil.root",
                                   "SVD_vs_Bayes_Comparison.root",
                                   "UnfoldedResults_DeltaRecoil_SVDPrior.root",
                                   "SystematicUncertainties.root",
                                   "UnfoldedResults_DeltaRecoil_AltBinning.root");



    return;
}



// TODO: rebinovat spektra a matice podle Artema                                  
//       Pridat podil Folded/True                                                 
//       Vice iteraci vysledku do jedkoho obrazku
//       Nakreslit matici Pearsonovych koeficientu (vzbrat tu iteraci, kde bude bude diagonalni)
//       Closure test - rozdelim data na pul, unfolded/true
//       full RM * prior = neco jako measured(folded) -> unfold with fullRM should get back to prior -> porovnat s true


//       Nejdriv prepsat kod do funkci
//       Najit nejlepsi iteraci (asi 4), podil unfolded centralni/perifer. pro bestIter (I_AA) muze byt jina iterace por jinou centralitu
//       Najit zdroje sys. chyb - geant, iterace unfoldingu (+-1), metoda unfoldingu (zkusit SVD), prior (zkusit pouzit unfolded z SVD, nejak si s tim pohrat, flat prior...), 
//       Rebinovat RawSpektrum +-1GeV hranice binu
//       Chyba Efektivita RM, chyba c_ref (zkusit jiny odhad) fitovat ho z jinych bodu a zkusit treba linearni fit a vzit z nej konst.
//       Porovnat moje deltarecoil s Artemovym (podil spekter)
//       arxiv.org/pdf/2308.16128 precist si systematic uncertainties a porovnat
//       upravit deltaRho kod, aby misto posunuti osy samploval a posunout hodnoty



//        do jednoho obrazku cetral a periferal pred unfoldingem pro porovnani