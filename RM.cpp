#include <TFile.h>
#include <TH1.h>
#include <TF1.h>
#include <TH2.h>
#include <TH3.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TString.h>

#include <iostream>
#include <vector>
#include <algorithm>
#include <cmath>

#include <TList.h>
#include <TDirectoryFile.h>
#include <TKey.h>

struct centr
{
    centr(
        int C1,
        int C2,
        double F1,
        double F2
    )
    {
        c1 = C1;
        c2 = C2;
        f1 = F1;
        f2 = F2;
    }

    int c1;
    int c2;

    double f1;
    double f2;
};

/////////////////////////////////////////////////Instrumental Response Matrix /////////////////////////
TH2D* InstrumentalRM(TH2D*& hRMCounts) {
    hRMCounts = nullptr;

    TFile* file = TFile::Open("pp/AnalysisResults.root", "READ");
    if (!file || file->IsZombie()) {
        std::cout << "Chyba: nelze otevrit soubor pp/AnalysisResults.root" << std::endl;
        return nullptr;
    }

    TH2* PtCent = nullptr;
    file->GetObject("recoil-jets/hCentFT0M_PartLevelInclusiveJetsPtCorr", PtCent);
    if (!PtCent) {
        file->GetObject("recoil-jets/hScaledFT0M_PartLevelInclusiveJetsPtCorr", PtCent);
    }

    if (!PtCent) {
        std::cout << "Chyba: TH2 histogram PartLevelInclusiveJetsPtCorr nebyl nalezen!" << std::endl;
        file->Close();
        return nullptr;
    }

    TH1D* PtPart = PtCent->ProjectionY("PtPart");
    PtPart->SetDirectory(nullptr); 

    TH3* hist3D = nullptr;
    file->GetObject("recoil-jets/hCentFT0M_ResponseMatrixInclusiveJetsPtCorr", hist3D);
    if (!hist3D) {
        file->GetObject("recoil-jets/hScaledFT0M_ResponseMatrixInclusiveJetsPtCorr", hist3D);
    }

    if (!hist3D) {
        std::cout << "Chyba: TH3 histogram nebyl v souboru nalezen!" << std::endl;
        file->Close();
        return nullptr;
    }

    TH2D* RM_hist = dynamic_cast<TH2D*>(hist3D->Project3D("zy"));
    if (!RM_hist) {
        std::cout << "Chyba: Projekce 3D -> 2D selhala!" << std::endl;
        file->Close();
        return nullptr;
    }
    RM_hist->SetDirectory(nullptr); 

    TH2D* RM_prob = static_cast<TH2D*>(RM_hist->Clone("RM_prob"));
    RM_prob->SetDirectory(nullptr); 

    int nBinsX = RM_prob->GetNbinsX();
    int nBinsY = RM_prob->GetNbinsY();

    for (int y = 1; y <= nBinsY; ++y) {
        double normFactor = PtPart->GetBinContent(y);

        for (int x = 1; x <= nBinsX; ++x) {
            if (normFactor > 0.0) {
                double content = RM_prob->GetBinContent(x, y);
                double error   = RM_prob->GetBinError(x, y);

                RM_prob->SetBinContent(x, y, content / normFactor);
                RM_prob->SetBinError(x, y, error / normFactor);
            } else {
                RM_prob->SetBinContent(x, y, 0.0);
                RM_prob->SetBinError(x, y, 0.0);
            }
        }
    }

    file->Close();
    delete file;

    gStyle->SetOptStat(0);

    RM_hist->SetName("RM_counts");
    RM_hist->SetTitle("Count Response Matrix;p_{T,det} (GeV/c);p_{T,part} (GeV/c)");
    hRMCounts = RM_hist;

    TCanvas* c1 = new TCanvas("c1", "Count Response Matrix", 800, 600);
    c1->SetRightMargin(0.13);
    RM_hist->Draw("COLZ");
    c1->Update();

    PtPart->SetName("JetPtPartLevel");
    PtPart->SetTitle("Jet Pt Part-Level;p_{T,part} (GeV/c);N_{jets}");

    TCanvas* c2 = new TCanvas("c2", "Particle Level Spectrum", 800, 600);
    c2->SetRightMargin(0.05);
    c2->SetLogy();
    PtPart->Draw();
    c2->Update();

    RM_prob->SetName("RM_prob");
    RM_prob->SetTitle("Probability Response Matrix;p_{T,det} (GeV/c);p_{T,part} (GeV/c)");

    TCanvas* c3 = new TCanvas("c3", "Probability Response Matrix", 800, 600);
    c3->SetRightMargin(0.13);
    RM_prob->Draw("COLZ");
    c3->Update();

    
    TH1D* RM_projekce = RM_hist->ProjectionY("RM_projekce");
    RM_projekce->SetDirectory(nullptr);
    RM_projekce->Divide(PtPart);
    TCanvas* c4 = new TCanvas("c4", "Reconstruction efficiency", 800, 600);
    c4->SetRightMargin(0.13);
    RM_projekce->Draw();
    c4->Update();

    return RM_prob;
}

////////////////////////////////////////////////////Process Centrality-Dependent Fakes and Missed/////
void processFakesAndMissed(
    const std::vector<centr>& cent,
    std::vector<TH1D*>& hFake_vector,
    std::vector<TH1D*>& hMissed_vector
) {
    TFile* file = TFile::Open("pp/AnalysisResults.root", "READ");
    if (!file || file->IsZombie()) {
        std::cout << "Chyba: nelze otevrit soubor pp/AnalysisResults.root pro Fakes/Missed!" << std::endl;
        return;
    }

    auto findHist1D = [](TFile* f, const TString& histName) -> TH1* {
        TH1* h = nullptr;

        f->GetObject("recoil-jets/" + histName, h);
        if (h) return h;

        f->GetObject(histName, h);
        if (h) return h;

        TObject* dirObj = f->Get("recoil-jets");
        if (dirObj) {
            if (dirObj->InheritsFrom(TList::Class())) {
                TList* list = static_cast<TList*>(dirObj);
                h = dynamic_cast<TH1*>(list->FindObject(histName));
            } else if (dirObj->InheritsFrom(TDirectoryFile::Class())) {
                TDirectoryFile* dir = static_cast<TDirectoryFile*>(dirObj);
                dir->GetObject(histName, h);
            }
        }
        return h;
    };

    TH1* hFakeBase = findHist1D(file, "hFakeInclusiveJetsPt");
    TH1* hMissedBase = findHist1D(file, "hMissedInclusiveJetsPt");

    if (hFakeBase) {
        std::cout << "[Fakes] Uspesne nacten histogram hFakeInclusiveJetsPt | Integral = " 
                  << hFakeBase->Integral() << std::endl;
    } else {
        std::cout << "Chyba: Histogram hFakeInclusiveJetsPt nebyl v souboru nalezen!" << std::endl;
    }

    if (hMissedBase) {
        std::cout << "[Missed] Uspesne nacten histogram hMissedInclusiveJetsPt | Integral = " 
                  << hMissedBase->Integral() << std::endl;
    } else {
        std::cout << "Chyba: Histogram hMissedInclusiveJetsPt nebyl v souboru nalezen!" << std::endl;
    }

    for (unsigned int i = 0; i < cent.size(); ++i) {
        int c1 = cent[i].c1;
        int c2 = cent[i].c2;

        if (hFakeBase) {
            TH1D* hFake = new TH1D();
            hFakeBase->Copy(*hFake);
            hFake->SetName(Form("hFakeInclusive_%d_%d", c1, c2));
            hFake->SetDirectory(nullptr);
            hFake->SetTitle(Form("Fake Jets Spectrum (%d-%d%%);p_{T,det} (GeV/c);Counts", c1, c2));
            hFake_vector.push_back(hFake);
        } else {
            hFake_vector.push_back(nullptr);
        }

        if (hMissedBase) {
            TH1D* hMissed = new TH1D();
            hMissedBase->Copy(*hMissed);
            hMissed->SetName(Form("hMissedInclusive_%d_%d", c1, c2));
            hMissed->SetDirectory(nullptr);
            hMissed->SetTitle(Form("Missed Jets Spectrum (%d-%d%%);p_{T,part} (GeV/c);Counts", c1, c2));
            hMissed_vector.push_back(hMissed);
        } else {
            hMissed_vector.push_back(nullptr);
        }
    }

    file->Close();
    delete file;
}

////////////////////////////////////////////////////DeltaRecoil///////////////////////
std::vector<TH1D*> processDeltaRecoil(const std::vector<centr>& cent) {
    std::vector<TH1D*> hDeltaPt_vector;

    TFile* file1 = TFile::Open("DeltaPtOO/AnalysisResultsDeltaPtRawData.root", "READ");
    if (!file1 || file1->IsZombie()) {
        std::cout << "Chyba: nelze otevrit soubor DeltaPtOO/AnalysisResultsDeltaPtRawData.root" << std::endl;
        return hDeltaPt_vector;
    }
    
    TH2* DPtFT0M = nullptr;
    file1->GetObject("recoil-jets_id58018/hScaledFT0M_deltaPtRandomConeAvoidLeadAndSubleadJet", DPtFT0M);

    if (!DPtFT0M) {
        std::cout << "Chyba: TH2 histogram hScaledFT0M_deltaPtRandomConeAvoidLeadAndSubleadJet nebyl nalezen!" << std::endl;
        file1->Close();
        return hDeltaPt_vector;
    }
    
    for (unsigned int i = 0; i < cent.size(); i++) {
        double minFT0M = cent[i].f1;
        double maxFT0M = cent[i].f2;
        
        int minBinDPt = DPtFT0M->GetXaxis()->FindBin(minFT0M + 1e-5);
        int maxBinDPt = DPtFT0M->GetXaxis()->FindBin(maxFT0M - 1e-5);

        TH1D* hDPt = DPtFT0M->ProjectionY(
            Form("hDPt_%d_%d", cent[i].c1, cent[i].c2),
            minBinDPt,
            maxBinDPt
        );

        hDPt->SetDirectory(nullptr);
        hDPt->SetTitle(Form("#delta p_{T} Distribution (%d-%d%%);#delta p_{T} (GeV/c);Counts", cent[i].c1, cent[i].c2));
        
        hDeltaPt_vector.push_back(hDPt);

        TCanvas* cDRecoil = new TCanvas(
            Form("cDRecoil_%d_%d", cent[i].c1, cent[i].c2),
            Form("Delta Recoil %d-%d%%", cent[i].c1, cent[i].c2),
            800, 600
        );
        cDRecoil->SetRightMargin(0.05);
        cDRecoil->SetLogy();
        hDPt->Draw();
        cDRecoil->Update();
    }

    file1->Close();
    delete file1;
    return hDeltaPt_vector;
}

////////////////////////////////////////////////////Background Response Matrix///////////////////////
std::vector<TH2D*> buildBackgroundRM(const std::vector<centr>& cent, TH2D* hInstRM, const std::vector<TH1D*>& hDeltaPt_vector) {
    std::vector<TH2D*> hBackgroundRM_vector;

    for (unsigned int i = 0; i < cent.size(); ++i) {
        TH1D* hDPt = hDeltaPt_vector[i];
        if (!hDPt) continue;

        TH2D* hBkgRM = static_cast<TH2D*>(hInstRM->Clone(Form("hBkgRM_%d_%d", cent[i].c1, cent[i].c2)));
        hBkgRM->SetDirectory(nullptr);
        hBkgRM->Reset();
        hBkgRM->Sumw2();
        hBkgRM->SetTitle(Form("Background Matrix (%d-%d%%);p_{T,meas} (GeV/c);p_{T,det} (GeV/c)", cent[i].c1, cent[i].c2));

        const int nMeasuredBins = hInstRM->GetNbinsX();
        const int nDetectorBins = hInstRM->GetNbinsX();

        for (int iDet = 1; iDet <= nDetectorBins; ++iDet) {
            const double pTDet = hInstRM->GetXaxis()->GetBinCenter(iDet);

            for (int iMeas = 1; iMeas <= nMeasuredBins; ++iMeas) {
                const double measLow  = hInstRM->GetXaxis()->GetBinLowEdge(iMeas);
                const double measHigh = hInstRM->GetXaxis()->GetBinUpEdge(iMeas);

                const double deltaLow  = measLow - pTDet;
                const double deltaHigh = measHigh - pTDet;

                double rawCounts = 0.0;
                double error2    = 0.0;

                for (int bin = 1; bin <= hDPt->GetNbinsX(); ++bin) {
                    const double binLow  = hDPt->GetXaxis()->GetBinLowEdge(bin);
                    const double binHigh = hDPt->GetXaxis()->GetBinUpEdge(bin);
                    const double width   = binHigh - binLow;

                    const double overlapLow  = std::max(deltaLow, binLow);
                    const double overlapHigh = std::min(deltaHigh, binHigh);

                    if (overlapHigh > overlapLow) {
                        const double overlap = overlapHigh - overlapLow;
                        const double content = hDPt->GetBinContent(bin);
                        const double err     = hDPt->GetBinError(bin);
                        const double weight  = overlap / width;

                        rawCounts += content * weight;
                        error2    += (err * weight) * (err * weight);
                    }
                }

                hBkgRM->SetBinContent(iMeas, iDet, rawCounts);
                hBkgRM->SetBinError(iMeas, iDet, std::sqrt(error2));
            }
        }

        for (int iDet = 1; iDet <= nDetectorBins; ++iDet) {
            double rowSum = 0.0;
            for (int iMeas = 1; iMeas <= nMeasuredBins; ++iMeas) {
                rowSum += hBkgRM->GetBinContent(iMeas, iDet);
            }

            if (rowSum > 0.0) {
                for (int iMeas = 1; iMeas <= nMeasuredBins; ++iMeas) {
                    double content = hBkgRM->GetBinContent(iMeas, iDet);
                    double err     = hBkgRM->GetBinError(iMeas, iDet);

                    hBkgRM->SetBinContent(iMeas, iDet, content / rowSum);
                    hBkgRM->SetBinError(iMeas, iDet, err / rowSum);
                }
            }
        }

        hBackgroundRM_vector.push_back(hBkgRM);

        TCanvas* cBkg = new TCanvas(
            Form("cBkg_%d_%d", cent[i].c1, cent[i].c2),
            Form("Bkg RM %d-%d%%", cent[i].c1, cent[i].c2),
            800, 600
        );
        cBkg->SetRightMargin(0.13);
        hBkgRM->Draw("COLZ");
        cBkg->Update();
    }

    return hBackgroundRM_vector;
}

////////////////////////////////////////////////////Full Response Matrix///////////////////////
std::vector<TH2D*> buildFullRM(
    const std::vector<centr>& cent, 
    TH2D* hInstRM, 
    TH2D* hRMCounts,
    const std::vector<TH2D*>& hBkgRM_vector,
    std::vector<TH2D*>& hFullRM_counts_vector
) {
    std::vector<TH2D*> hFullRM_vector;

    if (!hInstRM || !hRMCounts) {
        std::cout << "Chyba: Instrumentalnii matice nebo hRMCounts je nullptr!" << std::endl;
        return hFullRM_vector;
    }

    for (unsigned int i = 0; i < cent.size(); ++i) {
        TH2D* hBkgRM = hBkgRM_vector[i];
        if (!hBkgRM) continue;

        int nBinsX_bkg = hBkgRM->GetNbinsX(); 
        int nBinsY_bkg = hBkgRM->GetNbinsY(); 

        int nBinsX_inst = hInstRM->GetNbinsX(); 
        int nBinsY_inst = hInstRM->GetNbinsY(); 

        TH2D* hFullRM = static_cast<TH2D*>(hBkgRM->Clone(Form("hFullRM_%d_%d", cent[i].c1, cent[i].c2)));
        hFullRM->SetDirectory(nullptr);
        hFullRM->Reset();
        hFullRM->SetTitle(Form("Full Response Matrix (%d-%d%%);p_{T,raw} (GeV/c);p_{T,part} (GeV/c)", cent[i].c1, cent[i].c2));

        TH2D* hFullRM_counts = static_cast<TH2D*>(hBkgRM->Clone(Form("hFullRM_counts_%d_%d", cent[i].c1, cent[i].c2)));
        hFullRM_counts->SetDirectory(nullptr);
        hFullRM_counts->Reset();
        hFullRM_counts->SetTitle(Form("Full Response Matrix Counts (%d-%d%%);p_{T,raw} (GeV/c);p_{T,part} (GeV/c)", cent[i].c1, cent[i].c2));

        for (int z = 1; z <= nBinsY_inst; ++z) { 
            for (int x = 1; x <= nBinsX_bkg; ++x) { 
                double sumProb = 0.0;
                double sumErr2 = 0.0;

                double sumCounts = 0.0;
                double sumCountsErr2 = 0.0;

                for (int y = 1; y <= nBinsY_bkg; ++y) { 
                    double ptDet = hBkgRM->GetYaxis()->GetBinCenter(y);
                    int instXBin = hInstRM->GetXaxis()->FindBin(ptDet);

                    if (instXBin < 1 || instXBin > nBinsX_inst) continue;

                    double p_bkg = hBkgRM->GetBinContent(x, y);
                    double err_bkg = hBkgRM->GetBinError(x, y);

                    double p_inst = hInstRM->GetBinContent(instXBin, z);
                    double err_inst = hInstRM->GetBinError(instXBin, z);

                    sumProb += p_bkg * p_inst;
                    sumErr2 += (p_bkg * err_inst) * (p_bkg * err_inst) + (p_inst * err_bkg) * (p_inst * err_bkg);

                    double c_inst = hRMCounts->GetBinContent(instXBin, z);
                    double err_c_inst = hRMCounts->GetBinError(instXBin, z);

                    sumCounts += p_bkg * c_inst;
                    sumCountsErr2 += (p_bkg * err_c_inst) * (p_bkg * err_c_inst) + (c_inst * err_bkg) * (c_inst * err_bkg);
                }

                hFullRM->SetBinContent(x, z, sumProb);
                hFullRM->SetBinError(x, z, std::sqrt(sumErr2));

                hFullRM_counts->SetBinContent(x, z, sumCounts);
                hFullRM_counts->SetBinError(x, z, std::sqrt(sumCountsErr2));
            }
        }

        hFullRM_vector.push_back(hFullRM);
        hFullRM_counts_vector.push_back(hFullRM_counts);

        TCanvas* cFull = new TCanvas(
            Form("cFull_%d_%d", cent[i].c1, cent[i].c2),
            Form("Full RM %d-%d%%", cent[i].c1, cent[i].c2),
            800, 600
        );
        cFull->SetRightMargin(0.13);
        cFull->SetLogz();
        hFullRM->Draw("COLZ");
        cFull->Update();
    }

    return hFullRM_vector;
}

void RM() {
    std::vector<centr> cent;

    cent.push_back(centr(0, 10, 2.31024, 25.0));
    cent.push_back(centr(20, 40, 0.996611, 1.74896));
    cent.push_back(centr(50, 100, 0.0, 0.734704));

    TH2D* hRMCounts = nullptr;
    TH2D* hInstRM = InstrumentalRM(hRMCounts);

    std::vector<TH1D*> hFake_vector;
    std::vector<TH1D*> hMissed_vector;
    processFakesAndMissed(cent, hFake_vector, hMissed_vector);

    std::vector<TH1D*> hDeltaPt_vector = processDeltaRecoil(cent);
    std::vector<TH2D*> hBackgroundRM_vector = buildBackgroundRM(cent, hInstRM, hDeltaPt_vector);

    std::vector<TH2D*> hFullRM_counts_vector;
    std::vector<TH2D*> hFullRM_vector = buildFullRM(cent, hInstRM, hRMCounts, hBackgroundRM_vector, hFullRM_counts_vector);

    TFile* outFile = new TFile("TotalResponseMatrices.root", "RECREATE");
    if (!outFile || outFile->IsZombie()) {
        std::cout << "Chyba: Nelze vytvorit vystupni soubor TotalResponseMatrices.root!" << std::endl;
        return;
    }
    outFile->cd();

    if (hInstRM) {
        hInstRM->Write("hInstRM");
    }
    if (hRMCounts) {
        hRMCounts->Write();
    }

    for (size_t i = 0; i < cent.size(); ++i) {
        if (i < hDeltaPt_vector.size() && hDeltaPt_vector[i]) {
            hDeltaPt_vector[i]->Write();
        }
        if (i < hFake_vector.size() && hFake_vector[i]) {
            hFake_vector[i]->Write();
        }
        if (i < hMissed_vector.size() && hMissed_vector[i]) {
            hMissed_vector[i]->Write();
        }
        if (i < hBackgroundRM_vector.size() && hBackgroundRM_vector[i]) {
            hBackgroundRM_vector[i]->Write();
        }
        if (i < hFullRM_vector.size() && hFullRM_vector[i]) {
            hFullRM_vector[i]->Write();
        }
        if (i < hFullRM_counts_vector.size() && hFullRM_counts_vector[i]) {
            hFullRM_counts_vector[i]->Write();
        }
    }

    outFile->Close();
    delete outFile;

    std::cout << "\nVsechny matice a histogramy (vcelku i s count verzemi FullRM) byly uspesne ulozeny do TotalResponseMatrices.root" << std::endl;
}